"""Chemins de l'analyse 06. Reutilise BENCH_DATA_DIR des analyses 01 a 05."""
import os
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
BASE = Path(os.environ.get("BENCH_DATA_DIR", RACINE.parent / "data"))
# Le sous-dossier et les resultats sont surchargeables pour qu'un essai a echelle
# reduite (phase B) puisse rejouer les VRAIS scripts sans ecraser le cache ni les
# resultats du run complet.
DATA = BASE / os.environ.get("BENCH_A06_SOUS_DOSSIER", "analyse06")
PROCESSED = DATA / "processed"
SCORES = DATA / "scores"            # cache par lot, point de reprise
RESULTS = Path(os.environ.get("BENCH_A06_RESULTS", RACINE / "results"))
for d in (PROCESSED, SCORES, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

CENSUS03 = BASE / "analyse03" / "processed" / "variants03.npz"
PROTEOME = BASE / "analyse02" / "proteome"

AA = "ACDEFGHIKLMNPQRSTVWY"          # ordre de AA_IDX de l'analyse 03
CLASSE_P, CLASSE_B = 0, 1           # CLASSES = ["P", "B", "VUS_*"] de l'analyse 03
ETOILES_MIN = 2                     # QUESTION-06.md paragraphe 5
MAX_RESIDUES = 1022                 # fenetre ProteinGym, comme scripts/03_score_esm.py
MIN_PAR_CLASSE = (20, 10, 5)        # principal, puis sensibilites
