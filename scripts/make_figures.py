#!/usr/bin/env python3
"""
make_figures.py — Figures 1-3 and S1-S2.

Usage:
  python scripts/make_figures.py --project /path/to/q_metabind_ai \
                                 --corrected data/corrected_xtb_labels.csv \
                                 --benchmark data/rebenchmark_molecule_grouped.csv \
                                 --diagnostics diagnostics \
                                 --outdir figures
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

HARTREE_KCAL = 627.5094740631
FOCAL, COMP = "#1F6FB4", "#9AA6B2"


def style():
    plt.rcParams.update({
        "figure.dpi": 600, "savefig.dpi": 600, "savefig.bbox": "tight",
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "legend.frameon": False, "xtick.direction": "out", "ytick.direction": "out",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom", ha="left")


def pairlabel(ax, xl, xr, text):
    ax.text((xl + xr) / 2, -0.17, text, ha="center", va="top",
            transform=ax.get_xaxis_transform(), fontsize=7, color="#444444")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--corrected", default="data/corrected_xtb_labels.csv")
    ap.add_argument("--benchmark", default="data/rebenchmark_molecule_grouped.csv")
    ap.add_argument("--naive", default="data/naive_xtb_labels.csv")
    ap.add_argument("--diagnostics", default="diagnostics")
    ap.add_argument("--outdir", default="figures")
    args = ap.parse_args()
    style()
    os.makedirs(args.outdir, exist_ok=True)
    rng = np.random.RandomState(0)

    audit = pd.read_csv(os.path.join(args.diagnostics, "xtb_input_audit.csv"))
    cor = pd.read_csv(args.corrected)
    qdir = os.path.join(args.project, "quantum_interaction_hard100", "results")
    naive_nm = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_no_metal.csv")
                           ).xtb_interaction_energy.dropna() * HARTREE_KCAL
    naive_wm = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_with_metal.csv")
                           ).xtb_interaction_energy.dropna() * HARTREE_KCAL
    nai = pd.read_csv(args.naive).dropna(subset=["metal_contribution_kcal"])
    naive_md = nai.metal_contribution_kcal

    # ---------------- Figure 1 ----------------
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6))
    pock = audit[audit.kind == "pocket"]; lig = audit[audit.kind == "ligand"]
    vals = [(pock.H / pock.heavy).median(),
            (cor.with_metal_pocket_H / (cor.with_metal_pocket_atoms - cor.with_metal_pocket_H)).median(),
            (lig.H / lig.heavy).median(),
            (cor.ligand_H / (cor.ligand_atoms - cor.ligand_H)).median()]
    xs = [0, 1, 2.4, 3.4]
    ax[0].bar(xs, vals, color=[COMP, FOCAL, COMP, FOCAL], width=0.72)
    ax[0].set_xticks(xs); ax[0].set_xticklabels(["naive", "corr.", "naive", "corr."])
    ax[0].set_ylabel("H per heavy atom"); ax[0].set_title("Hydrogens are absent")
    ax[0].axhline(1.0, ls=":", lw=0.8, color="#444444")
    ax[0].text(0.0, 1.04, "chemically complete", fontsize=7, color="#444444")
    ax[0].set_ylim(0, 1.3)
    pairlabel(ax[0], 0, 1, "pocket"); pairlabel(ax[0], 2.4, 3.4, "ligand")
    panel_letter(ax[0], "a")

    ax[1].bar([0], [len(cor)], color=COMP, width=0.8, label="naive (all 0)")
    ax[1].hist(cor.with_metal_pocket_charge.dropna(), bins=np.arange(-0.5, 6.5, 1),
               color=FOCAL, label="corrected")
    ax[1].set_xlabel("pocket net charge (e)"); ax[1].set_ylabel("systems")
    ax[1].set_title("Charge is assumed zero"); ax[1].legend(loc="upper right")
    panel_letter(ax[1], "b")

    for p, d, c in zip([0, 1, 2.4, 3.4],
                       [naive_nm, cor.no_metal_Eint_kcal.dropna(),
                        naive_wm, cor.with_metal_Eint_kcal.dropna()],
                       [COMP, FOCAL, COMP, FOCAL]):
        ax[2].scatter(rng.normal(p, 0.07, len(d)), d, s=7, color=c, alpha=0.5, lw=0)
        ax[2].plot([p - 0.24, p + 0.24], [np.median(d)] * 2, color="#222222", lw=1.6)
    ax[2].set_xticks([0, 1, 2.4, 3.4]); ax[2].set_xticklabels(["naive", "corr.", "naive", "corr."])
    ax[2].set_ylabel(r"$E_\mathrm{int}$ (kcal mol$^{-1}$)")
    ax[2].set_title("Energies inflated ~2.5-fold")
    pairlabel(ax[2], 0, 1, "no metal"); pairlabel(ax[2], 2.4, 3.4, "Zn retained")
    ax[2].margins(y=0.08); panel_letter(ax[2], "c")
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir, "Figure1.png")); plt.close(fig)

    # ---------------- Figure 2 ----------------
    # Panel b shows BOTH protocols split by receptor. The naive metal term is large
    # in both enzymes and far larger in NDM-1; correcting the preparation removes it
    # in VIM-2 and reduces it 3.5-fold in NDM-1.
    sub = cor.dropna(subset=["metal_contribution_kcal"])
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0),
                           gridspec_kw=dict(width_ratios=[1, 1.55]))
    for p_, d, c in zip([0, 1], [naive_md, sub.metal_contribution_kcal], [COMP, FOCAL]):
        ax[0].scatter(rng.normal(p_, 0.07, len(d)), d, s=9, color=c, alpha=0.55, lw=0)
        ax[0].plot([p_ - 0.24, p_ + 0.24], [np.mean(d)] * 2, color="#222222", lw=1.8)
    ax[0].axhline(0, color="#444444", lw=0.8)
    ax[0].set_xticks([0, 1])
    ax[0].set_xticklabels([f"naive\n($n$ = {len(naive_md)})",
                           f"corrected\n($n$ = {len(sub)})"])
    ax[0].set_ylabel("metal contribution (kcal mol$^{-1}$)")
    ax[0].set_title("Correction removes most of the term")
    ax[0].margins(y=0.13); ax[0].set_xlim(-0.5, 1.5); panel_letter(ax[0], "a")

    groups = [("NDM-1", nai[nai.receptor == "NDM1"].metal_contribution_kcal, COMP),
              ("VIM-2", nai[nai.receptor == "VIM2"].metal_contribution_kcal, COMP),
              ("NDM-1", sub[sub.receptor == "NDM1"].metal_contribution_kcal, FOCAL),
              ("VIM-2", sub[sub.receptor == "VIM2"].metal_contribution_kcal, FOCAL)]
    pos, labs = [0, 0.85, 2.05, 2.90], []
    for p_, (nm, v, c) in zip(pos, groups):
        v = v.values
        pv = stats.ttest_1samp(v, 0).pvalue
        ax[1].scatter(rng.normal(p_, 0.07, len(v)), v, s=9, color=c, alpha=0.55, lw=0)
        ax[1].plot([p_ - 0.22, p_ + 0.22], [v.mean()] * 2, color="#222222", lw=1.8)
        ptxt = "$p$ < 10$^{-4}$" if pv < 1e-4 else f"$p$ = {pv:.2f}"
        labs.append(f"{nm}\n($n$ = {len(v)})\n{ptxt}")
    ax[1].axhline(0, color="#444444", lw=0.8)
    ax[1].set_xticks(pos); ax[1].set_xticklabels(labs)
    ax[1].set_ylabel("metal contribution (kcal mol$^{-1}$)")
    ax[1].set_title("Most of it is artefact in both enzymes")
    ax[1].margins(y=0.19); ax[1].set_xlim(-0.55, 3.45)
    yl = ax[1].get_ylim()
    for x0, x1, t in ((pos[0], pos[1], "naive"), (pos[2], pos[3], "corrected")):
        ax[1].annotate(t, xy=((x0 + x1) / 2, yl[1]), xytext=(0, -1),
                       textcoords="offset points", ha="center", va="top",
                       fontsize=7, color="#555555")
    panel_letter(ax[1], "b", dx=-0.12)
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir, "Figure2.png")); plt.close(fig)

    # ---------------- Figure 3 ----------------
    b = pd.read_csv(args.benchmark).set_index("feature_set")
    order = ["+ no-metal (naive)", "+ Zn-retained (naive)", "+ metal delta (naive)",
             "all quantum (naive)", "+ no-metal (corrected)", "+ Zn-retained (corrected)",
             "+ metal delta (corrected)", "all quantum (corrected)"]
    order = [o for o in order if o in b.index]
    ctrl_path = os.path.splitext(args.benchmark)[0] + "_controls.csv"
    if os.path.exists(ctrl_path):
        ctrl = np.loadtxt(ctrl_path, delimiter=",", skiprows=1)
        noise = float(np.percentile(np.abs(ctrl), 95))
        ctrl_label = f"95th pct of {len(ctrl)} random-number controls (±{noise:.3f})"
    else:
        row = [i for i in b.index if i.startswith("+ random numbers")][0]
        noise = abs(b.loc[row, "delta_roc"]); ctrl_label = f"random-number control (±{noise:.3f})"
    fig, ax = plt.subplots(figsize=(7.2, 3.1))
    y = np.arange(len(order))[::-1]
    ax.axvspan(-noise, noise, color="#E8E8E8", zorder=0)
    ax.barh(y, [b.loc[o, "delta_roc"] for o in order],
            color=[COMP if "naive" in o else FOCAL for o in order], height=0.62, zorder=2)
    ax.axvline(0, color="#444444", lw=0.8, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(order)
    ax.set_xlabel("change in ROC-AUC versus the RDKit + docking baseline")
    ax.set_title("Metal-delta labels degrade the model; none improves it beyond noise")
    ax.legend(handles=[Patch(facecolor="#E8E8E8",
                             label=ctrl_label),
                       Patch(facecolor=COMP, label="naive preparation"),
                       Patch(facecolor=FOCAL, label="corrected preparation")],
              loc="lower left", fontsize=7)
    ax.margins(x=0.10, y=0.06)
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir, "Figure3.png")); plt.close(fig)

    # ---------------- Figure S1 ----------------
    disp = os.path.join(args.diagnostics, "displacement_audit.csv")
    if os.path.exists(disp):
        d = pd.read_csv(disp)
        fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
        for k, tag in enumerate(["NDM1", "VIM2"]):
            g = d[d.receptor == tag]
            for j, setting in enumerate(["defaults", "nodebump/noopt"]):
                row = g[g.setting == setting]
                if row.empty:
                    continue
                ax[k].bar([j - 0.2, j + 0.2],
                          [row.n_gt_0_5.iloc[0], row.n_gt_2.iloc[0]],
                          width=0.38, color=[COMP, FOCAL][j],
                          label=["PDB2PQR defaults", "--nodebump --noopt"][j] if k == 0 else None)
            ax[k].set_xticks([0, 1]); ax[k].set_xticklabels(["> 0.5 Å", "> 2.0 Å"])
            ax[k].set_ylabel("atoms displaced")
            ax[k].set_title({"NDM1": "NDM-1", "VIM2": "VIM-2"}[tag])
            if k == 0:
                ax[k].legend(loc="upper right", fontsize=7)
            panel_letter(ax[k], "ab"[k])
        fig.tight_layout(); fig.savefig(os.path.join(args.outdir, "FigureS1.png")); plt.close(fig)

    # ---------------- Figure S2 ----------------
    nai = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_no_metal.csv")
                      )[["molecule_chembl_id", "xtb_interaction_energy"]].rename(
        columns={"xtb_interaction_energy": "nv_nm"})
    nai2 = pd.read_csv(os.path.join(qdir, "xtb_interaction_hard100_with_metal.csv")
                       )[["molecule_chembl_id", "xtb_interaction_energy"]].rename(
        columns={"xtb_interaction_energy": "nv_wm"})
    nai = nai.merge(nai2, on="molecule_chembl_id", how="outer")
    nai["nv_nm"] *= HARTREE_KCAL; nai["nv_wm"] *= HARTREE_KCAL
    m = cor.merge(nai, on="molecule_chembl_id", how="inner")
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for k, (xc, yc, lab) in enumerate([("nv_nm", "no_metal_Eint_kcal", "no metal"),
                                       ("nv_wm", "with_metal_Eint_kcal", "Zn retained")]):
        s = m.dropna(subset=[xc, yc])
        ax[k].scatter(s[xc], s[yc], s=14, color=FOCAL, alpha=0.6, lw=0)
        lo = min(s[xc].min(), s[yc].min()); hi = max(s[xc].max(), s[yc].max())
        ax[k].plot([lo, hi], [lo, hi], ls="--", lw=0.9, color="#666666")
        r, _ = stats.pearsonr(s[xc], s[yc])
        ax[k].set_xlabel(r"naive $E_\mathrm{int}$ (kcal mol$^{-1}$)")
        ax[k].set_ylabel(r"corrected $E_\mathrm{int}$ (kcal mol$^{-1}$)")
        ax[k].set_title(lab)
        ax[k].text(0.04, 0.95, f"$r$ = {r:.2f}  ($n$ = {len(s)})", transform=ax[k].transAxes,
                   va="top", fontsize=7, color="#444444")
        ax[k].margins(0.06); panel_letter(ax[k], "ab"[k])
    fig.tight_layout(); fig.savefig(os.path.join(args.outdir, "FigureS2.png")); plt.close(fig)
    print(f"figures written to {args.outdir}")


if __name__ == "__main__":
    main()
