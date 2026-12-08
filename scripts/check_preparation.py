#!/usr/bin/env python3
"""
check_preparation.py — the two preparation checks reported in Tables S1 and S2.

1. Heavy-atom displacement introduced by PDB2PQR, with defaults and with
   --nodebump --noopt. The reference is the exact single-conformer file
   submitted to PDB2PQR, NOT the deposited structure: in the deposited file
   alternate conformers share residue number and atom name, so comparing
   against it misattributes the A-versus-B difference to the protonation step.

2. Minimum pocket-ligand heavy-atom separation, with unobserved side chains
   reconstructed and with them truncated.

Usage:
  python scripts/check_preparation.py --project /path/to/q_metabind_ai \
                                      --workdir qm_pocket_work \
                                      --outdir diagnostics
"""
import argparse
import sys, os, subprocess, sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_qm_pocket_labels as B

CRYSTAL = {"NDM1": "docking/proteins/clean/NDM1_4HL2_chainA_clean.pdb",
           "VIM2": "docking/proteins/clean/VIM2_4BZ3_chainA_clean.pdb"}


def heavy_map(path):
    out = {}
    for l in open(path, errors="ignore"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        if l[17:20].strip().upper() == "ZN":
            continue
        el = "".join(c for c in (l[76:78].strip() or l[12:16].strip()[:1]) if c.isalpha()).upper()
        if el.startswith("H"):
            continue
        out[(int(l[22:26]), l[12:16].strip())] = np.array(
            [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--workdir", default="qm_pocket_work")
    ap.add_argument("--outdir", default="diagnostics")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if not os.path.isdir(args.project):
        sys.exit("ERROR: no such directory: %s\nPass the project ROOT, quoting the path if it contains a space." % args.project)
    _missing = [d for d in ("docking", "data") if not os.path.isdir(os.path.join(args.project, d))]
    if _missing:
        sys.exit("ERROR: %s is not the project root (missing: %s). It should contain docking/ and data/."
                 % (args.project, ", ".join(_missing)))
    recdir = os.path.join(args.workdir, "receptors")
    os.makedirs(recdir, exist_ok=True)

    # ---------- 1. displacement ----------
    print("=== heavy-atom displacement introduced by PDB2PQR ===")
    disp_rows = []
    for tag, rel in CRYSTAL.items():
        crystal = os.path.join(args.project, rel)
        prepared, pqr, _ = B.protonate(crystal, recdir, tag)      # --nodebump --noopt
        pinned = os.path.join(recdir, f"{tag}_H.pdb")
        stripped = os.path.join(recdir, f"{tag}_noalt.pdb")       # the actual input
        default = os.path.join(recdir, f"{tag}_H_defaults.pdb")
        subprocess.run(["pdb2pqr", "--ff=AMBER", "--with-ph=7.4",
                        "--titration-state-method=propka", "--keep-chain",
                        f"--pdb-output={default}", stripped,
                        os.path.join(recdir, f"{tag}_defaults.pqr")],
                       capture_output=True, text=True)
        ref = heavy_map(stripped)
        for label, path in (("defaults", default), ("nodebump/noopt", pinned)):
            if not os.path.exists(path):
                continue
            out = heavy_map(path)
            common = sorted(set(ref) & set(out))
            d = np.array([np.linalg.norm(ref[k] - out[k]) for k in common])
            disp_rows.append(dict(receptor=tag, setting=label, n_atoms=len(common),
                                  median=float(np.median(d)), maximum=float(d.max()),
                                  n_gt_0_5=int((d > 0.5).sum()), n_gt_2=int((d > 2.0).sum())))
            print(f"  {tag:5s} {label:15s} n={len(common):5d}  median={np.median(d):.3f}  "
                  f"max={d.max():7.3f} A  >0.5A={int((d > 0.5).sum()):3d}  >2A={int((d > 2.0).sum()):3d}")
    pd.DataFrame(disp_rows).to_csv(os.path.join(args.outdir, "displacement_audit.csv"), index=False)

    # ---------- 2. steric audit ----------
    print("\n=== pocket-ligand steric audit ===")
    index_to_id, id_to_smiles = B.load_pose_index(args.project)
    poses = B.load_poses(args.project, index_to_id)
    rmap_path = os.path.join(args.project, "quantum_interaction_hard100", "results",
                             "xtb_interaction_hard100_with_metal.csv")
    targets = pd.read_csv(rmap_path)[["molecule_chembl_id", "chosen_receptor"]]

    rows = []
    for truncate in (False, True):
        models = {}
        for tag, rel in CRYSTAL.items():
            crystal = os.path.join(args.project, rel)
            prepared, pqr, _ = B.protonate(crystal, recdir, tag)
            if truncate:
                models[tag] = B.build_receptor_model(prepared, pqr, crystal, tag)
            else:
                m = B.build_receptor_model(prepared, pqr, prepared, tag)  # nothing counts as invented
                models[tag] = m
        for r in targets.itertuples():
            mol, tag = r.molecule_chembl_id, r.chosen_receptor
            if mol not in poses.get(tag, {}):
                tag = "NDM1" if mol in poses["NDM1"] else ("VIM2" if mol in poses["VIM2"] else None)
            if tag is None:
                continue
            lig = B.ligand_with_hydrogens(poses[tag][mol])
            pocket, q, *_ = B.build_pocket(models[tag], lig, True)
            P = np.array([p for _, p in pocket]); L = np.array([p for _, p in lig])
            ph = [i for i, (s, _) in enumerate(pocket) if s != "H"]
            lh = [i for i, (s, _) in enumerate(lig) if s != "H"]
            rows.append(dict(molecule_chembl_id=mol, receptor=tag,
                             side_chains="truncated" if truncate else "reconstructed",
                             min_heavy=float(cdist(P[ph], L[lh]).min()),
                             min_any=float(cdist(P, L).min()), pocket_charge=q))
    clash = pd.DataFrame(rows)
    clash.to_csv(os.path.join(args.outdir, "clash_audit.csv"), index=False)
    for setting, g in clash.groupby("side_chains"):
        print(f"  unobserved side chains {setting:14s} n={len(g):3d}  median={g.min_heavy.median():.2f} A  "
              f"min={g.min_heavy.min():.2f} A  <2.0A: {int((g.min_heavy < 2.0).sum())}")


if __name__ == "__main__":
    main()
