"""Chemins de l'analyse 03. Reutilise ClinVar et le proteome deja telecharges."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent          # analyse-03-pm5-contre-frequence/
REPO = HERE.parent                                      # bench-structures/
RESULTS = HERE / "results"

# Donnees des analyses precedentes, reutilisees telles quelles et jamais retelechargees.
DATA01 = Path(os.environ.get("BENCH_DATA_DIR", REPO / "data")).expanduser().resolve()
CLINVAR = DATA01 / "raw" / "variant_summary.txt.gz"
PROTEOME = DATA01 / "analyse02" / "proteome"            # produit par l'analyse 02

# Donnees propres a l'analyse 03
DATA = Path(os.environ.get("BENCH03_DATA_DIR", DATA01 / "analyse03")).expanduser().resolve()
PROCESSED = DATA / "processed"

CLINVAR_MD5_ATTENDU = "2695614285848a7e59f03cce90280fc3"
