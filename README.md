# Fabricated zinc affinity: preparation artefacts in semiempirical metal–ligand descriptors

Data and code for a study of how standard tool defaults corrupt GFN2-xTB
pocket–ligand interaction descriptors, demonstrated on the metallo-β-lactamases
NDM-1 (PDB 4HL2) and VIM-2 (PDB 4BZ3).

Every number reported in the paper can be regenerated from this repository with
`scripts/run_all.sh`. The manuscript itself is not included here.

Sengottiyan S, Rao GSVRK, Saxena J. *Submitted.*

---

## The result in one paragraph

A pocket–ligand interaction label, `E_int = E(complex) − E(pocket) − E(ligand)`,
is often assembled directly from docking output. Done that way it is computed on
species that do not exist: AutoDock Vina writes PDBQT without non-polar
hydrogens, a pocket cut from a crystal structure has no hydrogens at all, and
`xtb` assumes a net charge of zero unless told otherwise. None of these emits a
warning, the SCF converges, and the energy looks plausible. Across this project's
archive, **all 1,386 truncated pockets contained zero hydrogen atoms, 86% of
ligand hydrogens were absent, and all 1,764 calculations ran at charge zero**, so
catalytic Zn(II) carried a computed Mulliken charge near +0.25 instead of +1.0
to +1.4. Rebuilt correctly, interaction energies fall roughly 2.5-fold — but the
important change is in the metal term. The naive protocol returned a near-uniform
−20.6 kcal mol⁻¹, negative for 96% of compounds and identical between the two
enzymes. The corrected calculation gives a term that is **enzyme-specific**:
significantly attractive in NDM-1 (−8.6, p = 7 × 10⁻⁵) and statistically absent
in VIM-2 (−0.7, p = 0.77). A descriptor that is a constant plus noise cannot
discriminate, which is why adding such labels degraded model performance.

---

## Repository layout

```
scripts/
  run_all.sh                  reproduce every result, in order
  build_qm_pocket_labels.py   both protocols in one file; --naive selects the comparison arm
  audit_xtb_inputs.py         Tables S5, S6 -- the archive audit
  check_preparation.py        Tables S1, S2 -- displacement and steric checks
  run_benchmark.py            Table 1, S8 -- benchmark with 20 random-feature controls
  make_figures.py             Figures 1-3 and S1-S2
receptors/
  NDM1_prepared.pdb           protonated pH 7.4, heavy atoms pinned, catalytic Zn retained
  VIM2_prepared.pdb           as above; non-catalytic Zn at His153 discarded
  *.pqr                       PDB2PQR output; per-residue charges sum to integers
data/
  corrected_xtb_labels.csv    corrected labels + per-system diagnostics (90 systems)
  naive_xtb_labels.csv        naive labels, same molecules and poses
  rebenchmark_molecule_grouped.csv   benchmark summary incl. the random-feature control
  benchmark_table.csv         feature matrix used for the benchmark
  receptor_map.csv            receptor assignment per ligand
diagnostics/
  xtb_input_audit.csv         composition of all 4,152 xTB inputs in the archive
  ligand_hydrogen_audit.csv   per-ligand observed vs required hydrogen count
  clash_audit.csv             pocket–ligand steric audit
qm_runs_corrected/
  <CHEMBL_ID>/                the five geometries actually submitted to xTB per molecule
docs/
  protocol.md                 the corrected protocol, step by step, with rationale
manuscript/
  created by scripts/make_figures.py; Figure1-3.png and FigureS1-2.png
  are written here when the pipeline is run
```

## Reproduction

The pipeline was re-executed independently on macOS 26 (Apple Silicon) in
December 2026, from a clean conda environment built from `environment.yml`,
using xtb 6.8.0, Open Babel 3.2.1, PDB2PQR 3.8.0, RDKit 2026.09.3 and
scikit-learn 1.9.1 — a newer toolchain than the one that produced the deposited
labels.

Pocket–ligand interaction energies agreed with `data/corrected_xtb_labels.csv`
to within 0.00023 kcal/mol across all 90 systems and both metal treatments.
Every entry of Table 1 agreed to within 0.002 in ROC-AUC. The resolution floor
from the random-feature controls came out at 0.028 against the reported 0.030;
these are independent random draws and are expected to differ slightly.

If this bundle is merged into the original project tree, the earlier directories
(`docking/`, `quantum_interaction*/`, the original `data/` and `scripts/`) should
be **kept**. They are the naive comparison arm reported in the paper, not
superseded material.

---

## Reproducing

```bash
conda install -c conda-forge xtb openbabel pdb2pqr rdkit numpy pandas scipy
```

Everything, in order:

```bash
bash scripts/run_all.sh /path/to/q_metabind_ai
```

`/path/to/q_metabind_ai` must be the **project root** — the folder that contains
`docking/`, `data/` and `quantum_interaction_hard100/` — not one of those
subfolders. If the folder name contains a space, quote the whole path:

```bash
bash scripts/run_all.sh "/Users/you/q_metabind_ai 2"
```

Backslash-escaping a space works too, but only for the space: `q_metabind_ai\ 2`
is correct, while `q_metabind_ai\ 2\sub` silently drops the second backslash.

Or step by step:

```bash
python scripts/audit_xtb_inputs.py   --project PROJ --outdir diagnostics
python scripts/check_preparation.py  --project PROJ --outdir diagnostics
python scripts/build_qm_pocket_labels.py --project PROJ \
       --receptor-map data/receptor_map.csv --out data/corrected_xtb_labels.csv
python scripts/build_qm_pocket_labels.py --project PROJ --naive \
       --out data/naive_xtb_labels.csv
python scripts/run_benchmark.py --project PROJ \
       --corrected data/corrected_xtb_labels.csv \
       --out data/rebenchmark_molecule_grouped.csv
python scripts/make_figures.py --project PROJ \
       --corrected data/corrected_xtb_labels.csv \
       --benchmark data/rebenchmark_molecule_grouped.csv \
       --diagnostics diagnostics --outdir manuscript
```

Five GFN2-xTB single points per molecule; corrected pockets run to ~320 atoms, so
budget about a minute per molecule per core — two to three hours for the label
step, minutes for everything else. All 90 systems converged in both metal
treatments and all 90 passed the hydrogen-count test.

**A note on the benchmark.** `run_benchmark.py` runs twenty independent
random-number control features by default. Their spread, not a single draw,
sets the resolution of the design (±0.030 ROC-AUC here). Individual draws in our
run ranged from −0.035 to +0.011, so a single control is not a usable threshold.

---

## Three diagnostics for any comparable pipeline

They cost nothing and would have caught this at the outset.

| Diagnostic | Expected | Failure signature |
|---|---|---|
| Hydrogens in each species passed to the QM code | ≈ 1 per heavy atom; ligand count equals the SMILES requirement exactly | 0 in the pocket; ~10% in the ligand |
| Mulliken charge on the metal | +1.0 to +1.4 for Zn(II) | ≈ +0.25 |
| \|E_int\| | tens of kcal mol⁻¹ | > 100 kcal mol⁻¹ |

---

## Three traps in the source data

Documented because each one is silent and each one would corrupt a reanalysis.

**`ligand_index` does not index the SMILES file.** It is a lexicographic
enumeration (`ligand1`, `ligand10`, `ligand100` → 1, 2, 3). The **filename**
carries the correct index. The deposited `*_mapped.csv` tables were built from
the filename and are correct; joining on `ligand_index` scrambles every
molecule–score pair.

**Phe62 of VIM-2 has no side-chain density in 4BZ3.** The docking receptor was
prepared without it, so the modelled site is larger than the protein's. PDB2PQR
will rebuild the ring on request and places it where docked ligands sit —
producing heavy-atom overlaps down to 0.32 Å in 12 of 90 systems. Truncate the
residue at its last observed atom instead.

**PDB2PQR moves heavy atoms unless told not to.** Run it with `--nodebump
--noopt`, which gives exactly 0.000 Å displacement; with defaults, 10 atoms in
NDM-1 and 8 in VIM-2 move beyond 0.5 Å, up to 2.4 Å. When checking this, compare
against the exact single-conformer file you submitted, **not** the deposited
structure — alternate conformers share residue number and atom name, and a naive
comparison misattributes the A-versus-B difference (up to 5.95 Å) to the
protonation step.

---

## Citation

Sengottiyan S, Rao GSVRK, Saxena J. Fabricated zinc affinity: preparation
artefacts in semiempirical metal–ligand descriptors. Submitted to *Computational
and Theoretical Chemistry*, 2026.

## Licence

Code under MIT (see `LICENSE`). Bioactivity data derive from ChEMBL (CC BY-SA
3.0); receptor coordinates from the Protein Data Bank.
