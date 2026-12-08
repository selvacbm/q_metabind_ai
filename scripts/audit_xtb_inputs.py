#!/usr/bin/env python3
"""
audit_xtb_inputs.py — audit every structure file submitted to xTB in a project
archive, and every xTB log, for the three silent defects described in the paper.

Produces:
  diagnostics/xtb_input_audit.csv      one row per xyz input
  diagnostics/ligand_hydrogen_audit.csv  per-ligand observed vs required H

Usage:
  python scripts/audit_xtb_inputs.py --project /path/to/q_metabind_ai \
                                     --outdir diagnostics
"""
import argparse, glob, os, re, sys
from collections import Counter
import pandas as pd


def composition(path):
    try:
        lines = open(path, errors="ignore").read().split("\n")
        n = int(lines[0].split()[0])
    except (ValueError, IndexError):
        return None
    return Counter(l.split()[0] for l in lines[2:2 + n] if l.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--outdir", default="diagnostics")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if not os.path.isdir(args.project):
        sys.exit(f"ERROR: no such directory: {args.project}\n"
                 f"Pass the project ROOT, and quote the path if it contains a space.")
    missing = [d for d in ("docking", "data", "quantum_interaction_hard100")
               if not os.path.isdir(os.path.join(args.project, d))]
    if missing:
        here = "\n".join("         " + n for n in sorted(os.listdir(args.project))[:20])
        sys.exit(f"ERROR: {args.project} does not look like the project root.\n"
                 f"       missing subdirectories: {', '.join(missing)}\n"
                 f"       it should contain docking/, data/ and quantum_interaction_hard100/\n\n"
                 f"What is actually there:\n{here}\n\n"
                 f"If you pointed at a subfolder, go up one level.")

    # ---- 1. composition of every xyz input ----
    rows = []
    for path in glob.glob(os.path.join(args.project, "**", "*.xyz"), recursive=True):
        base = os.path.basename(path)
        if base not in ("pocket.xyz", "ligand.xyz", "complex.xyz"):
            continue
        c = composition(path)
        if not c:
            continue
        rows.append(dict(kind=base[:-4],
                         path=os.path.relpath(path, args.project),
                         n=sum(c.values()), H=c.get("H", 0), Zn=c.get("Zn", 0),
                         heavy=sum(v for k, v in c.items() if k != "H")))
    audit = pd.DataFrame(rows)
    if audit.empty:
        sys.exit(f"ERROR: found no pocket.xyz / ligand.xyz / complex.xyz under {args.project}.\n"
                 f"       The naive-protocol run directories are expected under\n"
                 f"       quantum_interaction_hard100/runs_no_metal/ and runs_with_metal/.\n"
                 f"       Check that you passed the project root and that those directories exist.")
    audit.to_csv(os.path.join(args.outdir, "xtb_input_audit.csv"), index=False)
    print(f"xyz inputs audited: {len(audit)}")
    for kind, g in audit.groupby("kind"):
        print(f"  {kind:8s} n={len(g):5d}  zero-H {int((g.H == 0).sum()):5d} "
              f"({100 * (g.H == 0).mean():5.1f}%)  median H/heavy "
              f"{(g.H / g.heavy).median():.3f}  median atoms {g.n.median():.0f}")

    # ---- 2. charge settings in every log ----
    logs = glob.glob(os.path.join(args.project, "**", "xtb.log"), recursive=True)
    charges, calls = Counter(), Counter()
    for p in logs:
        t = open(p, errors="ignore").read()
        m = re.search(r"net charge\s+(-?\d+)", t)
        charges[m.group(1) if m else "not reported"] += 1
        m2 = re.search(r"program call\s*:\s*(.+)", t)
        if m2:
            calls[re.sub(r"\S+\.xyz", "FILE.xyz", m2.group(1).strip())] += 1
    chrg_files = glob.glob(os.path.join(args.project, "**", ".CHRG"), recursive=True)
    print(f"\nxtb logs: {len(logs)}")
    print(f"  net charge reported: {dict(charges)}")
    print(f"  .CHRG files present: {len(chrg_files)}")
    for call, k in calls.most_common(5):
        print(f"  {k:5d} x  {call}")

    # ---- 3. ligand hydrogens vs the SMILES requirement ----
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        print("\nRDKit not available; skipping the hydrogen comparison")
        return
    cmp_path = os.path.join(args.project, "data", "chembl_hard_xtb_metal_comparison.csv")
    if not os.path.exists(cmp_path):
        print(f"\n{cmp_path} not found; skipping the hydrogen comparison")
        return
    ref = pd.read_csv(cmp_path)
    recs = []
    for r in ref.itertuples():
        lig = os.path.join(args.project, "quantum_interaction_hard100", "runs_with_metal",
                           r.molecule_chembl_id, "ligand", "ligand.xyz")
        if not os.path.exists(lig):
            continue
        c = composition(lig)
        m = Chem.MolFromSmiles(r.smiles)
        if c is None or m is None:
            continue
        recs.append(dict(molecule_chembl_id=r.molecule_chembl_id,
                         H_in_xtb=c.get("H", 0),
                         H_expected=Chem.AddHs(m).GetNumAtoms() - m.GetNumAtoms(),
                         heavy_in_xtb=sum(v for k, v in c.items() if k != "H"),
                         heavy_smiles=m.GetNumAtoms(),
                         formal_charge=Chem.GetFormalCharge(m)))
    t = pd.DataFrame(recs)
    t["H_missing"] = t.H_expected - t.H_in_xtb
    t.to_csv(os.path.join(args.outdir, "ligand_hydrogen_audit.csv"), index=False)
    print(f"\nligands compared: {len(t)}")
    print(f"  H present  median {t.H_in_xtb.median():.0f}  (range {t.H_in_xtb.min()}-{t.H_in_xtb.max()})")
    print(f"  H required median {t.H_expected.median():.0f}  (range {t.H_expected.min()}-{t.H_expected.max()})")
    print(f"  H missing: {t.H_missing.sum()} of {t.H_expected.sum()} "
          f"({100 * t.H_missing.sum() / t.H_expected.sum():.1f}%)")
    print(f"  heavy-atom counts matching the SMILES: "
          f"{int((t.heavy_in_xtb == t.heavy_smiles).sum())} of {len(t)}")


if __name__ == "__main__":
    main()
