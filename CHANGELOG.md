# Changelog

## 2026-12-08

- `build_qm_pocket_labels.py`: when a `--receptor-map` is supplied and no
  `--molecules` list is given, the run is now restricted to the molecules named
  in that map. Previously the map set only the receptor for each molecule while
  the molecule set was taken from every docked pose in the project, so
  `run_all.sh` scored 523 compounds instead of the 90 the study reports. Results
  already published are unaffected; this makes the pipeline regenerate them.
- Independent reproduction on macOS (Apple Silicon) with xtb 6.8.0, Open Babel
  3.2.1, PDB2PQR 3.8.0 and scikit-learn 1.9.1: interaction energies match the
  deposited labels to four decimal places, and every entry of Table 1 agrees to
  within 0.002 in ROC-AUC.
- `environment.yml` and `requirements.txt` now pin exact versions rather than
  minimum ones.

## Revision 2 — corrected preparation protocol

This revision adds a corrected label-generation protocol and the analysis built
on it. The earlier material is retained: it is the comparison arm of the study,
not superseded work.

### Added

- `scripts/build_qm_pocket_labels.py` — the label-generation code, which was
  absent from the previous deposit. Implements both the naive and the corrected
  protocol; `--naive` selects the comparison arm.
- `receptors/` — receptors protonated at pH 7.4 with heavy atoms pinned,
  catalytic zinc selected by donor count, thiolate and histidine tautomer
  assignments applied, unobserved side chains truncated rather than rebuilt.
- `data/corrected_xtb_labels.csv` — corrected labels for 90 systems with
  per-system diagnostics (hydrogen census, assigned charge, minimum heavy-atom
  distance, SCF convergence).
- `data/naive_xtb_labels.csv` — the naive labels in matching format.
- `data/rebenchmark_molecule_grouped.csv` — the re-benchmark, including a
  random-feature control.
- `diagnostics/` — the three audits reported in the paper.
- `qm_runs_corrected/` — the geometries actually submitted to xTB.
- `docs/protocol.md` — the corrected protocol with rationale for each step.
- `manuscript/` — manuscript, supplementary information and figures.

### What changed in the science

- Interaction energies fall ~2.5-fold once hydrogens and formal charges are
  present (no metal −46.2 → −22.5; Zn retained −69.5 → −27.9 kcal mol⁻¹).
- The metal contribution changes in kind, not only scale: from a near-uniform
  −20.6 kcal mol⁻¹ (negative for 96% of compounds, identical across enzymes) to
  an enzyme-specific term, −8.6 in NDM-1 (p = 7 × 10⁻⁵) and −1.2 in VIM-2
  (p = 0.63); difference p = 0.019.
- A random-feature control establishes the resolution of the benchmark design
  (±0.029 ROC-AUC). The naive labels degrade performance beyond that floor; the
  corrected labels move it by less, so no claim of improvement is made.

### Known limitations

- Ligand ionisation is taken from the deposited structure rather than enumerated
  at pH 7.4. Several inhibitors in this set are thiols and carboxylic acids that
  would be anionic at physiological pH; this is the next refinement.
- Pockets are single static truncated models in the gas phase. These are
  descriptors under a fixed protocol, not binding free energies.
