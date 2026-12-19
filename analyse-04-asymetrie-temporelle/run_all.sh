#!/usr/bin/env bash
# Analyse 04 - asymetrie temporelle. Aucun GPU, aucun modele.
# Environ deux heures, dont l'essentiel en bootstraps groupes.
# 01 telecharge 1,79 Go d'archives et s'arrete si la taille recue n'est pas celle annoncee.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-../.venv/bin/python}"
[ -x "$PY" ] || PY="../.venv/Scripts/python.exe"
export BENCH_DATA_DIR="${BENCH_DATA_DIR:-$(cd .. && pwd)/data}"
for s in 01_download04 02_census04 03_temporel 04_scission2024 07_contrainte \
         08_fenetre 09_agregats 10_tables04 11_verifie_rapport04 12_figures04; do
  echo "=== $s ==="
  "$PY" -I "scripts/$s.py"
done
