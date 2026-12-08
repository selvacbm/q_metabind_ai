#!/usr/bin/env python3
"""
build_qm_pocket_labels.py
=========================
Construction of semiempirical (GFN2-xTB) pocket-ligand interaction labels from
docked poses, with explicit treatment of hydrogens, formal charge and metal-site
chemistry.

This script implements the corrected protocol described in the accompanying
manuscript. It also reproduces, for comparison, the naive protocol in which a
pocket is cut from a hydrogen-free crystal structure and every xTB calculation
is run at the program default net charge of zero.

Protocol (corrected)
--------------------
1.  Receptor preparation
      * alternate locations resolved (blank or 'A' retained)
      * residues lacking N, CA or C removed (cannot be capped)
      * PDB2PQR/PROPKA3 protonation at pH 7.4, run with --nodebump --noopt so
        that no heavy atom is displaced from its crystallographic position
      * side-chain heavy atoms absent from the deposited model are NOT
        reconstructed; the side chain is truncated at the last observed atom and
        capped with hydrogen
      * zinc ions retained only where >= 2 protein donor atoms lie within 2.8 A
        (catalytic sites); surface/adventitious metals discarded
      * zinc-coordinating cysteine converted to thiolate (-1, SG hydrogen removed)
      * zinc-coordinating histidine tautomer set so the coordinating nitrogen is
        deprotonated
2.  Ligand preparation
      * docked heavy-atom geometry taken from the Vina output pose
      * hydrogens restored at pH-appropriate valence with Open Babel (-h)
      * restored hydrogen count verified against the count required by the
        ChEMBL SMILES; mismatches are flagged, not silently accepted
3.  Pocket definition
      * whole residues with any heavy atom within 6.0 A of any ligand heavy atom
      * backbone breaks capped with hydrogen along the severed bond vector
      * net charge computed as the sum of per-residue formal charges (summed from
        the PQR partial charges, which are integral per residue) plus +2 per
        retained zinc
4.  Energies
      * xtb --gfn2 --sp --chrg <Q>, run separately for complex, pocket and ligand
        on identical coordinates
      * E_int = E_complex - E_pocket - E_ligand
      * SCF convergence recorded for each of the three calculations
5.  Diagnostics written alongside every label
      * hydrogen census (pocket and ligand)
      * assigned net charge
      * minimum pocket-ligand heavy-atom distance (steric sanity)
      * convergence flags

Requirements
------------
xtb >= 6.7, Open Babel >= 3.1, pdb2pqr >= 3.6, RDKit, NumPy, pandas, SciPy

Usage
-----
    python build_qm_pocket_labels.py --project /path/to/q_metabind_ai \
                                     --out corrected_xtb_labels.csv
    python build_qm_pocket_labels.py --project ... --naive \
                                     --out naive_xtb_labels.csv
"""

import argparse
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

HARTREE_KCAL = 627.5094740631
POCKET_CUTOFF = 6.0
ZN_DONOR_CUTOFF = 2.8

AUTODOCK_TO_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O", "OA": "O",
    "OS": "O", "S": "S", "SA": "S", "P": "P", "F": "F", "CL": "Cl", "BR": "Br",
    "I": "I", "B": "B", "SI": "Si", "SE": "Se", "ZN": "Zn", "FE": "Fe",
    "MG": "Mg", "MN": "Mn", "CA": "Ca", "H": "H", "HD": "H", "HS": "H",
}


# --------------------------------------------------------------------------- #
# receptor preparation
# --------------------------------------------------------------------------- #

def _atom(line):
    element = "".join(c for c in (line[76:78].strip() or line[12:16].strip()[:1])
                      if c.isalpha())
    return {
        "name": line[12:16].strip(),
        "altloc": line[16],
        "res": line[17:20].strip().upper(),
        "chain": line[21],
        "seq": int(line[22:26]),
        "element": element.capitalize(),
        "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
        "raw": line,
    }


def protonate(crystal_pdb, workdir, tag, ph=7.4):
    """Add hydrogens at the given pH without moving any heavy atom."""
    os.makedirs(workdir, exist_ok=True)
    atoms = [_atom(l) for l in open(crystal_pdb, errors="ignore")
             if l.startswith(("ATOM", "HETATM"))]
    atoms = [a for a in atoms if a["altloc"] in (" ", "A")]

    protein = [a for a in atoms if a["res"] != "ZN"]
    metals = [a for a in atoms if a["res"] == "ZN"]

    by_seq = defaultdict(list)
    for a in protein:
        by_seq[a["seq"]].append(a)
    incomplete = [s for s, g in by_seq.items()
                  if not {"N", "CA", "C"} <= {x["name"] for x in g}]
    if incomplete:
        print(f"[{tag}] removing backbone-incomplete residues: {sorted(incomplete)}")
        protein = [a for a in protein if a["seq"] not in incomplete]

    stripped = os.path.join(workdir, f"{tag}_noalt.pdb")
    with open(stripped, "w") as fh:
        for a in protein:
            fh.write(a["raw"][:16] + " " + a["raw"][17:])
        fh.write("END\n")

    pdb_out = os.path.join(workdir, f"{tag}_H.pdb")
    pqr_out = os.path.join(workdir, f"{tag}.pqr")
    cmd = ["pdb2pqr", "--ff=AMBER", f"--with-ph={ph}",
           "--titration-state-method=propka", "--keep-chain",
           "--nodebump", "--noopt", f"--pdb-output={pdb_out}", stripped, pqr_out]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0 or not os.path.exists(pdb_out):
        raise RuntimeError(f"pdb2pqr failed for {tag}:\n{result.stderr[-2000:]}")

    donors = [a for a in protein
              if a["element"] in ("N", "O", "S") and a["res"] in ("HIS", "ASP", "CYS", "GLU")]
    catalytic = []
    for m in metals:
        n_donors = sum(1 for d in donors
                       if np.linalg.norm(m["xyz"] - d["xyz"]) <= ZN_DONOR_CUTOFF)
        if n_donors >= 2:
            catalytic.append(m)
        else:
            print(f"[{tag}] discarding non-catalytic Zn at residue {m['seq']} "
                  f"({n_donors} donor(s) within {ZN_DONOR_CUTOFF} A)")

    prepared = os.path.join(workdir, f"{tag}_prepared.pdb")
    with open(prepared, "w") as fh:
        for l in open(pdb_out, errors="ignore"):
            if l.startswith(("ATOM", "HETATM")):
                fh.write(l)
        for m in catalytic:
            fh.write(m["raw"])
        fh.write("END\n")
    return prepared, pqr_out, crystal_pdb


def residue_formal_charges(pqr_path):
    """Per-residue formal charge; AMBER partial charges sum to integers."""
    acc = defaultdict(float)
    for l in open(pqr_path, errors="ignore"):
        if l.startswith(("ATOM", "HETATM")):
            acc[int(l[22:26])] += float(l.split()[-2])
    charges = {}
    for seq, q in acc.items():
        if abs(q - round(q)) > 0.05:
            print(f"  warning: residue {seq} charge {q:.3f} is not integral", file=sys.stderr)
        charges[seq] = int(round(q))
    return charges


def crystallographic_atoms(crystal_pdb):
    keys = set()
    for l in open(crystal_pdb, errors="ignore"):
        if l.startswith(("ATOM", "HETATM")) and l[16] in (" ", "A"):
            keys.add((int(l[22:26]), l[12:16].strip()))
    return keys


def build_receptor_model(prepared_pdb, pqr_path, crystal_pdb, tag):
    """Protonated receptor with metal-site chemistry corrected and invented
    side-chain atoms truncated."""
    atoms = [_atom(l) for l in open(prepared_pdb, errors="ignore")
             if l.startswith(("ATOM", "HETATM"))]
    charges = residue_formal_charges(pqr_path)
    observed = crystallographic_atoms(crystal_pdb)

    metals = [a for a in atoms if a["res"] == "ZN"]
    protein = [a for a in atoms if a["res"] != "ZN"]
    by_seq = defaultdict(list)
    for a in protein:
        by_seq[a["seq"]].append(a)

    # --- metal-site chemistry ------------------------------------------------
    for m in metals:
        for seq, group in list(by_seq.items()):
            restype = group[0]["res"]
            if restype == "CYS":
                sg = [a for a in group if a["name"] == "SG"]
                if sg and np.linalg.norm(sg[0]["xyz"] - m["xyz"]) <= ZN_DONOR_CUTOFF:
                    for h in [a for a in group if a["name"] in ("HG", "HG1")]:
                        protein.remove(h)
                        group.remove(h)
                    charges[seq] = -1
                    print(f"[{tag}] CYS{seq}: zinc-bound thiolate (-1)")
            if restype == "HIS":
                for nname in ("ND1", "NE2"):
                    n = [a for a in group if a["name"] == nname]
                    if not n or np.linalg.norm(n[0]["xyz"] - m["xyz"]) > ZN_DONOR_CUTOFF:
                        continue
                    hname = {"ND1": "HD1", "NE2": "HE2"}[nname]
                    other = "NE2" if nname == "ND1" else "ND1"
                    other_h = {"ND1": "HD1", "NE2": "HE2"}[other]
                    h = [a for a in group if a["name"] == hname]
                    on = [a for a in group if a["name"] == other]
                    cg = [a for a in group if a["name"] == "CG"]
                    occupied = any(a["name"] == other_h for a in group)
                    if h and on and cg and charges.get(seq, 0) == 0 and not occupied:
                        v = on[0]["xyz"] - cg[0]["xyz"]
                        h[0]["xyz"] = on[0]["xyz"] + 1.01 * v / np.linalg.norm(v)
                        h[0]["name"] = other_h
                        print(f"[{tag}] HIS{seq}: tautomer set away from zinc")

    # --- truncate side chains that were not experimentally observed ----------
    invented = {(a["seq"], a["name"]) for a in protein
                if a["element"] != "H" and (a["seq"], a["name"]) not in observed}
    dropped = [a for a in protein
               if a["element"] != "H" and (a["seq"], a["name"]) in invented]
    kept = [a for a in protein if a not in dropped]
    if dropped:
        dxyz = np.array([d["xyz"] for d in dropped])
        kept = [a for a in kept
                if not (a["element"] == "H"
                        and np.min(np.linalg.norm(dxyz - a["xyz"], axis=1)) < 1.3)]
        print(f"[{tag}] truncated {len(dropped)} unobserved side-chain atoms in "
              f"residues {sorted({d['seq'] for d in dropped})}")

    by_kept = defaultdict(list)
    for a in kept:
        by_kept[a["seq"]].append(a)

    caps = []
    for d in dropped:
        heavy = [a for a in by_kept.get(d["seq"], []) if a["element"] != "H"]
        if not heavy:
            continue
        nearest = sorted(((np.linalg.norm(a["xyz"] - d["xyz"]), a) for a in heavy),
                         key=lambda t: t[0])
        if nearest[0][0] > 1.9:
            continue
        anchor = nearest[0][1]
        if any(np.linalg.norm(c["xyz"] - d["xyz"]) < 0.3 for c in caps):
            continue
        v = d["xyz"] - anchor["xyz"]
        caps.append({"element": "H", "seq": d["seq"], "name": "HCAP",
                     "res": anchor["res"],
                     "xyz": anchor["xyz"] + 1.09 * v / np.linalg.norm(v)})

    all_atoms = kept + caps
    by_final = defaultdict(list)
    for a in all_atoms:
        by_final[a["seq"]].append(a)
    return {"protein": all_atoms, "metals": metals, "charges": charges,
            "by_seq": by_final, "n_truncated": len(dropped), "n_caps": len(caps)}


def build_naive_receptor_model(crystal_pdb):
    """The naive protocol: heavy atoms only, straight from the crystal file."""
    atoms = [_atom(l) for l in open(crystal_pdb, errors="ignore")
             if l.startswith(("ATOM", "HETATM"))]
    atoms = [a for a in atoms if a["altloc"] in (" ", "A")
             and not a["element"].upper().startswith("H")]
    protein = [a for a in atoms if a["res"] != "ZN"]
    metals = [a for a in atoms if a["res"] == "ZN"]
    by_seq = defaultdict(list)
    for a in protein:
        by_seq[a["seq"]].append(a)
    return {"protein": protein, "metals": metals, "charges": {},
            "by_seq": by_seq, "n_truncated": 0, "n_caps": 0}


# --------------------------------------------------------------------------- #
# ligand preparation
# --------------------------------------------------------------------------- #

def ligand_with_hydrogens(pose_pdbqt):
    """Docked heavy-atom geometry with hydrogens restored by Open Babel."""
    result = subprocess.run(["obabel", "-ipdbqt", pose_pdbqt, "-oxyz", "-h"],
                            capture_output=True, text=True)
    lines = result.stdout.split("\n")
    if not lines or not lines[0].strip():
        raise RuntimeError(f"Open Babel produced no output for {pose_pdbqt}")
    n = int(lines[0].split()[0])
    atoms = []
    for l in lines[2:2 + n]:
        f = l.split()
        if len(f) >= 4:
            atoms.append((f[0].capitalize(),
                          np.array([float(f[1]), float(f[2]), float(f[3])])))
    return atoms


def ligand_heavy_only(pose_pdbqt):
    """The naive protocol: heavy atoms as written in the PDBQT pose."""
    atoms = []
    for l in open(pose_pdbqt, errors="ignore"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        adtype = l[76:79].strip().upper()
        element = AUTODOCK_TO_ELEMENT.get(adtype)
        if element is None:
            name = "".join(c for c in l[12:16].strip() if c.isalpha()).upper()
            element = AUTODOCK_TO_ELEMENT.get(name[:2]) or AUTODOCK_TO_ELEMENT.get(name[:1])
        if element is None or element == "H":
            continue
        atoms.append((element,
                      np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return atoms


# --------------------------------------------------------------------------- #
# pocket construction
# --------------------------------------------------------------------------- #

def build_pocket(model, ligand, keep_metal, cutoff=POCKET_CUTOFF, whole_residues=True):
    heavy = np.array([p for s, p in ligand if s != "H"])
    selected = set()
    for a in model["protein"]:
        if a["element"] == "H":
            continue
        if np.min(np.linalg.norm(heavy - a["xyz"], axis=1)) <= cutoff:
            selected.add(a["seq"] if whole_residues else id(a))

    if whole_residues:
        atoms = [a for a in model["protein"] if a["seq"] in selected]
    else:
        atoms = [a for a in model["protein"]
                 if np.min(np.linalg.norm(heavy - a["xyz"], axis=1)) <= cutoff]

    charge = sum(model["charges"].get(s, 0) for s in selected) if whole_residues else 0

    caps = []
    if whole_residues:
        for seq in sorted(selected):
            group = [a for a in atoms if a["seq"] == seq]
            for neighbour, anchor_name, partner_name, bond in (
                    (seq - 1, "N", "C", 1.01), (seq + 1, "C", "N", 1.09)):
                if neighbour in selected or neighbour not in model["by_seq"]:
                    continue
                anchor = [a for a in group if a["name"] == anchor_name]
                partner = [a for a in model["by_seq"][neighbour]
                           if a["name"] == partner_name]
                if not anchor or not partner:
                    continue
                v = partner[0]["xyz"] - anchor[0]["xyz"]
                norm = np.linalg.norm(v)
                if norm > 0.1:
                    caps.append(("H", anchor[0]["xyz"] + bond * v / norm))

    metals = []
    if keep_metal:
        metals = [m for m in model["metals"]
                  if np.min(np.linalg.norm(heavy - m["xyz"], axis=1)) <= cutoff]
        charge += 2 * len(metals)

    pocket = ([(a["element"], a["xyz"]) for a in atoms] + caps
              + [("Zn", m["xyz"]) for m in metals])
    return pocket, charge, len(selected), len(caps), len(metals)


# --------------------------------------------------------------------------- #
# xTB
# --------------------------------------------------------------------------- #

def run_xtb(atoms, charge, workdir):
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, "in.xyz"), "w") as fh:
        fh.write(f"{len(atoms)}\n\n")
        for sym, p in atoms:
            fh.write(f"{sym:2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")
    result = subprocess.run(
        ["xtb", "in.xyz", "--gfn2", "--sp", "--chrg", str(int(charge)),
         "--iterations", "500"],
        cwd=workdir, capture_output=True, text=True)
    energy = None
    for l in result.stdout.split("\n"):
        if "TOTAL ENERGY" in l:
            try:
                energy = float(l.split()[3])
            except (IndexError, ValueError):
                pass
    converged = "convergence criteria satisfied" in result.stdout
    return energy, converged


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #

RECEPTORS = {
    "NDM1": "docking/proteins/clean/NDM1_4HL2_chainA_clean.pdb",
    "VIM2": "docking/proteins/clean/VIM2_4BZ3_chainA_clean.pdb",
}
SCORE_TABLES = {
    "NDM1": "docking/results/NDM1_vina_scores.csv",
    "VIM2": "docking/results/VIM2_vina_scores.csv",
}


def load_pose_index(project):
    """ligandN.pdbqt <-> ChEMBL id, taken from line N of the docking SMILES file.

    Note: the ligand_index column of the score tables is a lexicographic
    enumeration (ligand1, ligand10, ligand100, ...) and does NOT correspond to
    the SMILES line number. The filename does.
    """
    path = os.path.join(project, "data/ligands_for_docking.smi")
    rows = [l.split("\t") for l in open(path).read().strip().split("\n")]
    index_to_id = {i + 1: r[0].strip() for i, r in enumerate(rows)}
    id_to_smiles = {r[0].strip(): r[1].strip() for r in rows}
    return index_to_id, id_to_smiles


def load_poses(project, index_to_id):
    poses = {}
    for tag, table in SCORE_TABLES.items():
        df = pd.read_csv(os.path.join(project, table))
        df["file_n"] = df.ligand_file.str.extract(r"ligand(\d+)").astype(int)
        df = df[df.status.astype(str).str.lower().eq("ok")]
        poses[tag] = {}
        for row in df.itertuples():
            path = os.path.join(project, f"docking/results/{tag}_all/"
                                         f"ligand{row.file_n}_out.pdbqt")
            if os.path.exists(path):
                poses[tag][index_to_id[row.file_n]] = path
    return poses


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", required=True, help="path to the project tree")
    ap.add_argument("--out", required=True, help="output CSV")
    ap.add_argument("--workdir", default="qm_pocket_work", help="scratch directory")
    ap.add_argument("--naive", action="store_true",
                    help="reproduce the naive protocol (no hydrogens, charge 0)")
    ap.add_argument("--molecules", default=None,
                    help="optional text file of ChEMBL ids, one per line")
    ap.add_argument("--receptor-map", default=None,
                    help="CSV with molecule_chembl_id,receptor giving the receptor "
                         "each ligand is to be scored against. Without it, the "
                         "receptor with the more favourable Vina score is used.")
    ap.add_argument("--cutoff", type=float, default=POCKET_CUTOFF)
    args = ap.parse_args()

    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")

    os.makedirs(args.workdir, exist_ok=True)
    if not os.path.isdir(args.project):
        sys.exit("ERROR: no such directory: %s\nPass the project ROOT, quoting the path if it contains a space." % args.project)
    _missing = [d for d in ("docking", "data") if not os.path.isdir(os.path.join(args.project, d))]
    if _missing:
        sys.exit("ERROR: %s is not the project root (missing: %s). It should contain docking/ and data/."
                 % (args.project, ", ".join(_missing)))
    index_to_id, id_to_smiles = load_pose_index(args.project)
    poses = load_poses(args.project, index_to_id)
    print(f"docked poses available: "
          f"{ {t: len(p) for t, p in poses.items()} }")

    receptor_of = {}
    if args.receptor_map:
        rm = pd.read_csv(args.receptor_map)
        receptor_of = dict(zip(rm.molecule_chembl_id, rm.receptor))
        print(f"receptor assignment read for {len(receptor_of)} molecules")
    else:
        scores = {}
        for tag, table in SCORE_TABLES.items():
            df = pd.read_csv(os.path.join(args.project, table))
            df["file_n"] = df.ligand_file.str.extract(r"ligand(\\d+)").astype(int)
            df = df[df.status.astype(str).str.lower().eq("ok")]
            scores[tag] = {index_to_id[r.file_n]: r.vina_score for r in df.itertuples()}
        for mol in set(scores["NDM1"]) | set(scores["VIM2"]):
            a, b = scores["NDM1"].get(mol), scores["VIM2"].get(mol)
            if a is None: receptor_of[mol] = "VIM2"
            elif b is None: receptor_of[mol] = "NDM1"
            else: receptor_of[mol] = "NDM1" if a <= b else "VIM2"
        print("receptor chosen by more favourable Vina score")

    models = {}
    for tag, rel in RECEPTORS.items():
        crystal = os.path.join(args.project, rel)
        if args.naive:
            models[tag] = build_naive_receptor_model(crystal)
            print(f"[{tag}] naive model: {len(models[tag]['protein'])} heavy atoms, "
                  f"{len(models[tag]['metals'])} Zn, no hydrogens")
        else:
            prepared, pqr, crystal_ref = protonate(
                crystal, os.path.join(args.workdir, "receptors"), tag)
            models[tag] = build_receptor_model(prepared, pqr, crystal_ref, tag)
            n_h = sum(1 for a in models[tag]["protein"] if a["element"] == "H")
            print(f"[{tag}] corrected model: {len(models[tag]['protein'])} atoms "
                  f"({n_h} H), {len(models[tag]['metals'])} catalytic Zn")

    available = set(poses["NDM1"]) | set(poses["VIM2"])
    if args.molecules:
        targets = [l.strip() for l in open(args.molecules) if l.strip()]
    elif receptor_of:
        # A receptor map names the molecules of the study, so restrict to those.
        # Without this the script scores every docked pose in the project, which
        # is a much larger set than the one the paper reports.
        targets = sorted(set(receptor_of) & available)
        absent = sorted(set(receptor_of) - available)
        if absent:
            print(f"warning: {len(absent)} molecule(s) in the receptor map have no docked pose")
        print(f"restricted to the {len(targets)} molecules named in the receptor map")
    else:
        targets = sorted(available)
        print(f"no receptor map or molecule list given: scoring all {len(targets)} docked molecules")

    rows = []
    for i, mol_id in enumerate(targets, 1):
        tag = receptor_of.get(mol_id)
        if tag is None or mol_id not in poses.get(tag, {}):
            tag = ("NDM1" if mol_id in poses["NDM1"]
                   else ("VIM2" if mol_id in poses["VIM2"] else None))
        record = {"molecule_chembl_id": mol_id, "receptor": tag,
                  "protocol": "naive" if args.naive else "corrected", "error": ""}
        if tag is None:
            record["error"] = "no docked pose"
            rows.append(record)
            continue
        try:
            pose = poses[tag][mol_id]
            reference = Chem.MolFromSmiles(id_to_smiles[mol_id])
            ligand_charge = 0 if args.naive else Chem.GetFormalCharge(reference)
            expected_h = Chem.AddHs(reference).GetNumAtoms() - reference.GetNumAtoms()

            ligand = (ligand_heavy_only(pose) if args.naive
                      else ligand_with_hydrogens(pose))
            observed_h = sum(1 for s, _ in ligand if s == "H")
            record.update(ligand_atoms=len(ligand), ligand_H=observed_h,
                          ligand_H_expected=expected_h, ligand_charge=ligand_charge,
                          hydrogens_complete=int(observed_h == expected_h))

            e_lig, conv_lig = run_xtb(
                ligand, ligand_charge, os.path.join(args.workdir, mol_id, "ligand"))

            for keep_metal, label in ((False, "no_metal"), (True, "with_metal")):
                pocket, q, n_res, n_caps, n_zn = build_pocket(
                    models[tag], ligand, keep_metal, cutoff=args.cutoff,
                    whole_residues=not args.naive)
                if args.naive:
                    q = 0
                e_pocket, conv_pocket = run_xtb(
                    pocket, q, os.path.join(args.workdir, mol_id, f"{label}_pocket"))
                e_complex, conv_complex = run_xtb(
                    pocket + ligand, q + ligand_charge,
                    os.path.join(args.workdir, mol_id, f"{label}_complex"))

                pocket_xyz = np.array([p for _, p in pocket])
                ligand_xyz = np.array([p for _, p in ligand])
                p_heavy = [k for k, (s, _) in enumerate(pocket) if s != "H"]
                l_heavy = [k for k, (s, _) in enumerate(ligand) if s != "H"]
                min_heavy = float(cdist(pocket_xyz[p_heavy],
                                        ligand_xyz[l_heavy]).min())

                e_int = (None if None in (e_complex, e_pocket, e_lig)
                         else (e_complex - e_pocket - e_lig) * HARTREE_KCAL)
                record.update({
                    f"{label}_pocket_atoms": len(pocket),
                    f"{label}_pocket_H": sum(1 for s, _ in pocket if s == "H"),
                    f"{label}_residues": n_res,
                    f"{label}_backbone_caps": n_caps,
                    f"{label}_n_Zn": n_zn,
                    f"{label}_pocket_charge": q,
                    f"{label}_min_heavy_distance": min_heavy,
                    f"{label}_converged": int(bool(conv_lig and conv_pocket
                                                   and conv_complex)),
                    f"{label}_Eint_kcal": e_int,
                })

            a = record.get("no_metal_Eint_kcal")
            b = record.get("with_metal_Eint_kcal")
            record["metal_contribution_kcal"] = (b - a) if (a is not None and b is not None) else None
        except Exception as exc:                                   # noqa: BLE001
            record["error"] = f"{type(exc).__name__}: {exc}"

        rows.append(record)
        pd.DataFrame(rows).to_csv(args.out, index=False)
        if i <= 3 or i % 10 == 0:
            print(f"[{i}/{len(targets)}] {mol_id} ({tag}) "
                  f"no-metal={record.get('no_metal_Eint_kcal')} "
                  f"Zn={record.get('with_metal_Eint_kcal')}", flush=True)

    frame = pd.DataFrame(rows)
    frame.to_csv(args.out, index=False)
    done = frame["with_metal_Eint_kcal"].notna().sum() if len(frame) else 0
    print(f"\nwrote {args.out}: {len(frame)} rows, {done} with both labels")


if __name__ == "__main__":
    main()
