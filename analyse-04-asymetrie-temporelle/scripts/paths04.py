"""Chemins de l'analyse 04. Reutilise BENCH_DATA_DIR des analyses 01 a 03.

Le chemin est un parametre pour qu'un rejeu sous WSL2 puisse le pointer vers un disque
ext4 (QUESTION.md section 3).
"""
import os
from pathlib import Path

RACINE = Path(__file__).resolve().parent.parent
DATA = Path(os.environ.get("BENCH_DATA_DIR", RACINE.parent / "data")) / "analyse04"
BRUT = DATA / "raw"
PROCESSED = DATA / "processed"
RESULTS = RACINE / "results"
for d in (BRUT, PROCESSED, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

ANNEES = [str(a) for a in range(2016, 2027)]          # 2016-12 a 2026-12, pas annuel
BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive"


def url_archive(annee: str) -> str:
    """Les annees <= 2024 sont dans un sous-dossier, 2025 et 2026 a la racine."""
    nom = f"variant_summary_{annee}-12.txt.gz"
    return f"{BASE}/{annee}/{nom}" if annee <= "2024" else f"{BASE}/{nom}"


def fichier(annee: str) -> Path:
    return BRUT / f"variant_summary_{annee}-12.txt.gz"
