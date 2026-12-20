"""Chemins de l'analyse 05. Reutilise BENCH_DATA_DIR des analyses 01 a 04."""
import os
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("BENCH_DATA_DIR", RACINE.parent / "data")) / "analyse05"
ORTHO = DATA / "orthologues"          # cache par gene, point de reprise
PROCESSED = DATA / "processed"
RESULTS = RACINE / "results"
for d in (ORTHO, PROCESSED, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

# donnees des analyses precedentes, jamais retelechargees
DATA01 = Path(os.environ.get("BENCH_DATA_DIR", RACINE.parent / "data"))
PROCESSED01 = DATA01 / "processed"
PROTEOME = DATA01 / "analyse02" / "proteome"

BASE_ENSEMBL = "https://rest.ensembl.org"
UA = "bench-structures-research/0.1 (reproducible-benchmark; non-commercial)"

# QUESTION-05.md paragraphe 3
MIN_ORTHOLOGUES = 50
MIN_RESIDUS_COLONNE = 20
SENSIBILITES_COLONNE = (10, 20, 40)
