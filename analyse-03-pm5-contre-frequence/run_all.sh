#!/usr/bin/env bash
# Analyse 03 - PM5 contre frequence, phase 1.
# Aucun GPU, aucun modele. Environ une heure, dont 40 minutes de permutations.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-../.venv/bin/python}"
[ -x "$PY" ] || PY="../.venv/Scripts/python.exe"
export BENCH_DATA_DIR="${BENCH_DATA_DIR:-$(cd .. && pwd)/data}"
for s in 01_census03 02_composition 03_nulls03 04_h7_appariement 05_symetrie \
         06_pvaleurs 07_tables03 08_verifie_rapport03 09_figures03; do
  echo "=== $s ==="
  "$PY" -I "scripts/$s.py"
done
