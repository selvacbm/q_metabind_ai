#!/usr/bin/env bash
# run_all.sh — reproduce every result in the paper from the project archive.
#
#   bash scripts/run_all.sh /path/to/q_metabind_ai
#
# Expect roughly 2-3 hours on one core, dominated by the 450 GFN2-xTB
# single-point calculations in step 3. Steps 1, 2, 4 and 5 take minutes.

set -euo pipefail
PROJECT="${1:?usage: bash scripts/run_all.sh /path/to/q_metabind_ai}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
cd "$ROOT"
mkdir -p data diagnostics manuscript qm_pocket_work

for tool in xtb obabel pdb2pqr; do
  command -v "$tool" >/dev/null || { echo "ERROR: $tool not on PATH"; exit 1; }
done

# --- the project path must be the ROOT of the original archive ---
if [ ! -d "$PROJECT" ]; then
  echo "ERROR: no such directory: $PROJECT"
  echo "Pass the project ROOT. If the folder name contains a space, quote it:"
  echo "    bash scripts/run_all.sh \"../q_metabind_ai 2\""
  exit 1
fi
missing=""
for d in docking data quantum_interaction_hard100; do
  [ -d "$PROJECT/$d" ] || missing="$missing $d"
done
if [ -n "$missing" ]; then
  echo "ERROR: $PROJECT does not look like the project root."
  echo "       missing subdirectories:$missing"
  echo "       it should contain docking/, data/ and quantum_interaction_hard100/"
  echo
  echo "What is actually there:"
  ls -1 "$PROJECT" 2>/dev/null | head -20 | sed 's/^/         /'
  echo
  echo "If you pointed at a subfolder, go up one level. Quote paths with spaces:"
  echo "    bash scripts/run_all.sh \"/Users/you/q_metabind_ai 2\""
  exit 1
fi
echo "project root: $PROJECT"
python -c "import rdkit, sklearn, scipy, pandas, numpy, matplotlib" \
  || { echo "ERROR: missing Python packages; see environment.yml"; exit 1; }

echo "=============================================================="
echo " 1/5  Audit the naive pipeline's xTB inputs   (Tables S5, S6)"
echo "=============================================================="
python scripts/audit_xtb_inputs.py --project "$PROJECT" --outdir diagnostics

echo
echo "=============================================================="
echo " 2/5  Preparation checks                      (Tables S1, S2)"
echo "=============================================================="
python scripts/check_preparation.py --project "$PROJECT" \
    --workdir qm_pocket_work --outdir diagnostics

echo
echo "=============================================================="
echo " 3/5  Corrected labels  -- the long step      (Table S7)"
echo "=============================================================="
python scripts/build_qm_pocket_labels.py \
    --project "$PROJECT" \
    --receptor-map data/receptor_map.csv \
    --workdir qm_pocket_work \
    --out data/corrected_xtb_labels.csv

echo
echo "=============================================================="
echo " 4/5  Benchmark with the random-feature control (Table 1, S8)"
echo "=============================================================="
python scripts/run_benchmark.py --project "$PROJECT" \
    --corrected data/corrected_xtb_labels.csv \
    --out data/rebenchmark_molecule_grouped.csv \
    --table-out data/benchmark_table.csv

echo
echo "=============================================================="
echo " 5/5  Figures                                 (Fig 1-3, S1-S2)"
echo "=============================================================="
python scripts/make_figures.py --project "$PROJECT" \
    --corrected data/corrected_xtb_labels.csv \
    --benchmark data/rebenchmark_molecule_grouped.csv \
    --diagnostics diagnostics --outdir manuscript

echo
echo "Done. Results in data/, diagnostics/ and manuscript/."
