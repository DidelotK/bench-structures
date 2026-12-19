#!/usr/bin/env bash
# Rejoue tout le benchmark depuis zero, sous WSL2 / Linux.
#
# Le depot reste la ou il est ; les donnees et le venv vivent dans le home Linux
# (voir SETUP.md section 3). Compter ~40 min a froid, dont l'essentiel en
# telechargement (ClinVar 460 Mo, ESM-2 3B ~11 Go).
set -euo pipefail

VENV="${VENV:-$HOME/bench-structures/.venv}"
PY="$VENV/bin/python"
export BENCH_DATA_DIR="${BENCH_DATA_DIR:-$HOME/bench-structures/data}"
export HF_HOME="$BENCH_DATA_DIR/hf_cache"
export HF_HUB_DISABLE_SYMLINKS_WARNING=1

cd "$(dirname "$(readlink -f "$0")")"
echo "depot   : $PWD"
echo "donnees : $BENCH_DATA_DIR"

echo -e "\n[0/5] Verification du GPU (sm_120)"
"$PY" -I scripts/00_check_gpu.py

echo -e "\n[1/6] Telechargement des donnees publiques"
"$PY" -I scripts/01_download.py

echo -e "\n[2/6] Construction du jeu d'evaluation"
"$PY" -I scripts/02_build_dataset.py

echo -e "\n[3/6] Scoring ESM-2 (650M puis 3B)"
"$PY" -I scripts/03_score_esm.py --model facebook/esm2_t33_650M_UR50D --batch-size 8
"$PY" -I scripts/03_score_esm.py --model facebook/esm2_t36_3B_UR50D  --batch-size 4

echo -e "\n[4/6] Lignes de base et null d'identite de gene"
"$PY" -I scripts/04_baselines.py

echo -e "\n[5/6] Evaluation, verdicts et figures"
"$PY" -I scripts/05_evaluate.py
"$PY" -I scripts/06_vus_descriptive.py

echo -e "\n[6/6] Corrections post-publication (section 8bis du rapport)"
"$PY" -I scripts/08_heterogeneite.py
"$PY" -I scripts/09_bootstrap_grappe.py
"$PY" -I scripts/10_tables_correction.py
"$PY" -I scripts/11_corrige_metadonnees.py

echo -e "\nTermine. Resultats dans results/, rapport dans rapport-01-benchmark.md"
