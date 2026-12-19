#!/usr/bin/env bash
# Analyse 03 - PM5 contre frequence, phases 1 et 2.
# Aucun GPU, aucun modele. Environ une heure et demie, dont 40 minutes de
# permutations. La phase 2 (07) telecharge le VCF de ClinVar de la MEME version
# que le fichier tabulaire et s'arrete si le MD5 publie par le NCBI ne correspond pas.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-../.venv/bin/python}"
[ -x "$PY" ] || PY="../.venv/Scripts/python.exe"
export BENCH_DATA_DIR="${BENCH_DATA_DIR:-$(cd .. && pwd)/data}"
for s in 01_census03 02_composition 03_nulls03 04_h7_appariement 05_symetrie \
         06_pvaleurs 07_frequences 08_test_frequence 09_tables03 \
         10_verifie_rapport03 11_figures03; do
  echo "=== $s ==="
  "$PY" -I "scripts/$s.py"
done
