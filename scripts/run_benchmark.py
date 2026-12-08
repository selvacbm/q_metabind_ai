#!/usr/bin/env python3
"""
run_benchmark.py — the random-forest benchmark of Table 1 / Table S8.

Compares the RDKit-plus-docking baseline against the same baseline augmented
with naive and corrected quantum labels, on identical molecule-grouped splits.

A control feature of pure random numbers is always included. It is not
decorative: it establishes the resolution of the design, below which no change
in performance can be interpreted. In the published run it produced a LARGER
apparent gain than any real feature.

Usage:
  python scripts/run_benchmark.py --project /path/to/q_metabind_ai \
                                  --corrected data/corrected_xtb_labels.csv \
                                  --out data/rebenchmark_molecule_grouped.csv
"""
import argparse, os, warnings
import numpy as np
import pandas as pd
warnings.filterwarnings("ignore")
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
RDLogger.DisableLog("rdApp.*")
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import mean_squared_error, roc_auc_score, average_precision_score
from scipy.stats import wilcoxon

HARTREE_KCAL = 627.5094740631
DESCRIPTORS = {
    "MolWt": Descriptors.MolWt, "LogP": Crippen.MolLogP,
    "TPSA": rdMolDescriptors.CalcTPSA, "HBD": rdMolDescriptors.CalcNumHBD,
    "HBA": rdMolDescriptors.CalcNumHBA, "RotB": rdMolDescriptors.CalcNumRotatableBonds,
    "Rings": rdMolDescriptors.CalcNumRings,
    "AromAtoms": lambda m: sum(a.GetIsAromatic() for a in m.GetAtoms()),
    "HeavyAtoms": lambda m: m.GetNumHeavyAtoms(), "FormalCharge": Chem.GetFormalCharge,
}


def build_table(project, corrected_csv):
    act = pd.read_csv(os.path.join(project, "data", "xtb_interaction_hard100_subset.csv"))
    cor = pd.read_csv(corrected_csv).rename(columns={
        "no_metal_Eint_kcal": "corr_no_metal",
        "with_metal_Eint_kcal": "corr_with_metal",
        "metal_contribution_kcal": "corr_metal_delta"})
    qdir = os.path.join(project, "quantum_interaction_hard100", "results")
    nm = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_no_metal.csv"))
    wm = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_with_metal.csv"))
    naive = (nm[["molecule_chembl_id", "xtb_interaction_energy"]]
             .rename(columns={"xtb_interaction_energy": "naive_no_metal"})
             .merge(wm[["molecule_chembl_id", "xtb_interaction_energy"]]
                    .rename(columns={"xtb_interaction_energy": "naive_with_metal"}),
                    on="molecule_chembl_id", how="outer"))
    naive["naive_no_metal"] *= HARTREE_KCAL
    naive["naive_with_metal"] *= HARTREE_KCAL
    naive["naive_metal_delta"] = naive.naive_with_metal - naive.naive_no_metal

    df = (act.merge(cor[["molecule_chembl_id", "corr_no_metal", "corr_with_metal",
                         "corr_metal_delta"]], on="molecule_chembl_id", how="inner")
             .merge(naive, on="molecule_chembl_id", how="left"))
    desc = pd.DataFrame([{k: (f(Chem.MolFromSmiles(s)) if Chem.MolFromSmiles(s) else np.nan)
                          for k, f in DESCRIPTORS.items()} for s in df.smiles])
    df = pd.concat([df.reset_index(drop=True), desc], axis=1)
    df["dock"] = df.docking_score.fillna(df.best_vina_score)
    return df, list(DESCRIPTORS) + ["dock"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--corrected", required=True)
    ap.add_argument("--out", default="data/rebenchmark_molecule_grouped.csv")
    ap.add_argument("--table-out", default="data/benchmark_table.csv")
    ap.add_argument("--splits", type=int, default=50)
    ap.add_argument("--test-size", type=float, default=0.30)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-controls", type=int, default=20,
                    help="independent random-number control features; their spread, "
                         "not a single draw, defines the resolution of the design")
    args = ap.parse_args()

    df, BASE = build_table(args.project, args.corrected)
    featsets = {
        "RDKit + docking": BASE,
        "+ no-metal (naive)": BASE + ["naive_no_metal"],
        "+ Zn-retained (naive)": BASE + ["naive_with_metal"],
        "+ metal delta (naive)": BASE + ["naive_metal_delta"],
        "all quantum (naive)": BASE + ["naive_no_metal", "naive_with_metal", "naive_metal_delta"],
        "+ no-metal (corrected)": BASE + ["corr_no_metal"],
        "+ Zn-retained (corrected)": BASE + ["corr_with_metal"],
        "+ metal delta (corrected)": BASE + ["corr_metal_delta"],
        "all quantum (corrected)": BASE + ["corr_no_metal", "corr_with_metal", "corr_metal_delta"],
    }
    needed = sorted(set().union(*featsets.values()))
    data = df.dropna(subset=["affinity_pki", "activity_label"]).copy()
    for c in needed:
        data[c] = pd.to_numeric(data[c], errors="coerce")
    data = data.dropna(subset=needed)
    rng = np.random.RandomState(args.seed)
    for i in range(args.n_controls):
        data[f"noise{i}"] = rng.normal(size=len(data))
    for i in range(args.n_controls):
        featsets[f"__control{i}"] = BASE + [f"noise{i}"]
    os.makedirs(os.path.dirname(args.table_out) or ".", exist_ok=True)
    data.to_csv(args.table_out, index=False)
    print(f"molecules in the benchmark: {len(data)}")

    groups = data.split_group.astype(str).values
    splits = list(GroupShuffleSplit(n_splits=args.splits, test_size=args.test_size,
                                    random_state=args.seed).split(data, groups=groups))
    y = data.affinity_pki.values
    ylab = pd.to_numeric(data.activity_label, errors="coerce").fillna(0).astype(int).values

    results = {}
    for name, cols in featsets.items():
        X = data[cols].values
        rec = []
        for k, (tr, te) in enumerate(splits):
            if len(np.unique(ylab[tr])) < 2 or len(np.unique(ylab[te])) < 2:
                continue
            reg = RandomForestRegressor(n_estimators=300, min_samples_leaf=2,
                                        random_state=k, n_jobs=-1).fit(X[tr], y[tr])
            clf = RandomForestClassifier(n_estimators=300, min_samples_leaf=2,
                                         class_weight="balanced", random_state=k,
                                         n_jobs=-1).fit(X[tr], ylab[tr])
            p = clf.predict_proba(X[te])[:, 1]
            rec.append(dict(rmse=np.sqrt(mean_squared_error(y[te], reg.predict(X[te]))),
                            roc=roc_auc_score(ylab[te], p),
                            pr=average_precision_score(ylab[te], p)))
        results[name] = pd.DataFrame(rec)

    base = results["RDKit + docking"]
    ctrl_deltas = np.array([(results[f"__control{i}"].roc - base.roc).mean()
                            for i in range(args.n_controls)])
    resolution = float(np.percentile(np.abs(ctrl_deltas), 95))
    summary = []
    print(f"\n{'feature set':28s} {'RMSE':>7s} {'ROC-AUC':>8s} {'dROC':>8s} {'p':>9s}")
    for name, r in results.items():
        if name.startswith("__control"):
            continue
        d = (r.roc - base.roc).mean()
        p = (np.nan if name == "RDKit + docking"
             else wilcoxon(r.roc, base.roc).pvalue)
        summary.append(dict(feature_set=name, rmse_mean=r.rmse.mean(), rmse_sd=r.rmse.std(),
                            roc_mean=r.roc.mean(), roc_sd=r.roc.std(), pr_mean=r.pr.mean(),
                            delta_roc=d, p_roc=p, n_splits=len(r)))
        print(f"{name:28s} {r.rmse.mean():7.4f} {r.roc.mean():8.4f} {d:+8.4f} "
              f"{'' if np.isnan(p) else format(p, '9.4f')}")
    summary.append(dict(feature_set=f"+ random numbers (mean of {args.n_controls} controls)",
                        rmse_mean=np.mean([results[f"__control{i}"].rmse.mean()
                                           for i in range(args.n_controls)]),
                        rmse_sd=np.nan,
                        roc_mean=np.mean([results[f"__control{i}"].roc.mean()
                                          for i in range(args.n_controls)]),
                        roc_sd=np.nan, pr_mean=np.nan,
                        delta_roc=float(ctrl_deltas.mean()), p_roc=np.nan,
                        n_splits=len(base)))
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    pd.DataFrame(summary).to_csv(args.out, index=False)
    np.savetxt(os.path.splitext(args.out)[0] + "_controls.csv", ctrl_deltas,
               delimiter=",", header="delta_roc", comments="")
    print(f"\n{args.n_controls} independent random-number controls:")
    print(f"  mean dROC {ctrl_deltas.mean():+.4f}   sd {ctrl_deltas.std():.4f}   "
          f"range {ctrl_deltas.min():+.4f} to {ctrl_deltas.max():+.4f}")
    print(f"  95th percentile of |dROC|: {resolution:.4f}")
    print("\nResolution of this design: a feature carrying no information moves ROC-AUC")
    print(f"by up to {resolution:.3f}. Changes smaller than this cannot be interpreted,")
    print("whatever their p value. A single control draw is itself noise and must not")
    print("be used as the threshold.")


if __name__ == "__main__":
    main()
