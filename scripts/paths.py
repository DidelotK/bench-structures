"""Chemins du projet, avec un repertoire de donnees deplacable.

Le depot (code, resultats, rapport) et les donnees de travail n'ont pas les memes
contraintes. Le depot doit rester la ou il est, lisible et editable ; les donnees
(ClinVar decompresse, poids ESM-2, scores intermediaires) sont volumineuses et
veulent un systeme de fichiers rapide.

Sous WSL2 c'est exactement la situation : le depot est sur `/mnt/c`, dont les I/O
passent par la couche d'interoperabilite Windows et sont lentes, alors que `~` est
un ext4 natif. On met donc le depot sur /mnt/c et les donnees dans le home Linux.

    export BENCH_DATA_DIR=~/bench-structures/data

Sans cette variable, le comportement est inchange : `<depot>/data`.
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"          # toujours dans le depot : versionne
DATA = Path(os.environ.get("BENCH_DATA_DIR", ROOT / "data")).expanduser().resolve()

RAW = DATA / "raw"
UNIPROT = DATA / "uniprot"
PROCESSED = DATA / "processed"
HF_CACHE = DATA / "hf_cache"


def describe() -> dict:
    return {
        "root": str(ROOT),
        "data": str(DATA),
        "data_depuis_env": "BENCH_DATA_DIR" in os.environ,
        "results": str(RESULTS),
    }
