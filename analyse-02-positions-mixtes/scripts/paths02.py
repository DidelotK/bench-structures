"""Chemins de l'analyse 02. Reutilise le ClinVar deja telecharge par l'analyse 01."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent          # analyse-02-positions-mixtes/
REPO = HERE.parent                                      # bench-structures/
RESULTS = HERE / "results"

# Les donnees de l'analyse 01 (ClinVar) sont reutilisees telles quelles.
DATA01 = Path(os.environ.get("BENCH_DATA_DIR", REPO / "data")).expanduser().resolve()
CLINVAR = DATA01 / "raw" / "variant_summary.txt.gz"

# Donnees propres a l'analyse 02
DATA = Path(os.environ.get("BENCH02_DATA_DIR", DATA01 / "analyse02")).expanduser().resolve()
PROTEOME = DATA / "proteome"
PROCESSED = DATA / "processed"

CLINVAR_MD5_ATTENDU = "2695614285848a7e59f03cce90280fc3"
