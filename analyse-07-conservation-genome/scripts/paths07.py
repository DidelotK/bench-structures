"""Chemins de l'analyse 07, surchargeables par variables d'environnement.

Meme principe que paths06 : un test doit pouvoir faire tourner les vrais scripts sans
ecraser ni les donnees ni les resultats publies.
"""
import os
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
DEPOT = RACINE.parent

BASE = Path(os.environ.get("BENCH_DATA_DIR", DEPOT / "data"))
DATA = BASE / os.environ.get("BENCH_A07_SOUS_DOSSIER", "analyse07")
DUMPS = DATA / "dumps"
PROCESSED = DATA / "processed"
RESULTS = Path(os.environ.get("BENCH_A07_RESULTS", RACINE / "results"))

RELEASE = 116
BASE_FTP = f"https://ftp.ensembl.org/pub/release-{RELEASE}"
# Identifiant GENERIQUE. Aucune donnee personnelle, et il n'y en aura pas : ni nom, ni
# adresse, meme si l'API en reclame une pour les clients automatises.
AGENT = "bench-structures/1.0 (research benchmark; automated client)"

for d in (DUMPS, PROCESSED, RESULTS):
    d.mkdir(parents=True, exist_ok=True)
