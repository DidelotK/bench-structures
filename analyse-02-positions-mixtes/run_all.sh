#!/usr/bin/env bash
# Analyse 02 — recensement des positions mixtes sur ClinVar entier.
# Aucun GPU, aucun modele. Duree totale : environ 20 minutes, dont 12 de permutations.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-../.venv/bin/python}"
[ -x "$PY" ] || PY="../.venv/Scripts/python.exe"
# Reutilise le ClinVar de l'analyse 01 : le script verifie son MD5 et s'arrete s'il differe.
export BENCH_DATA_DIR="${BENCH_DATA_DIR:-$(cd .. && pwd)/data}"
"$PY" -I scripts/01_download_proteome.py
"$PY" -I scripts/02_census.py
"$PY" -I scripts/03_nulls.py
"$PY" -I scripts/04_null_local.py
"$PY" -I scripts/05_figures.py
"$PY" -I scripts/06_tables.py
"$PY" -I scripts/07_verifie_rapport.py
