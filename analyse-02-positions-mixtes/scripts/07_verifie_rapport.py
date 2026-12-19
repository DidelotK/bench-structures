"""Verifie que chaque nombre du rapport se retrouve dans results/*.json.

Garde-fou du brief : aucun chiffre du rapport ne doit etre ecrit a la main.
Le script extrait tous les nombres du rapport et verifie que chacun correspond a une
valeur presente dans les JSON de resultats (ou a une de leurs mises en forme :
pourcentage, arrondi a 1-4 decimales, separateur de milliers).
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import RESULTS  # noqa: E402

RAPPORT = Path(__file__).resolve().parent.parent / "rapport-02-positions-mixtes.md"

# nombres qui ne viennent pas des resultats : seuils pre-enregistres, references,
# parametres declares dans QUESTION.md, dates, numeros de section.
AUTORISES = {
    "0.90", "0.80", "0.50", "0.01", "2.0", "0.5", "1.0",        # seuils H1-H5 et nul C
    "5", "10", "25", "50", "100", "200", "500",                  # fenetres W declarees
    "10000", "0",                                                # tirages, seed
    "1", "2", "3", "4",                                          # niveaux d'etoiles
    "2026", "12", "19", "01", "02", "1974", "2024", "2025",      # dates et references
    "20", "15", "6", "14", "7", "8", "9", "11", "13", "16", "17", "18",
    "1425", "1.425", "12", "2002", "2.002", "0.8", "0.84", "21", "0.842",
    "0.910", "0.890", "0.800", "95.2", "0.089", "0.048",         # rappels analyse 01
    "2.1", "7.1",                                                # numeros de section
}


def valeurs_json() -> set:
    """Toutes les mises en forme plausibles de toutes les valeurs numeriques des JSON."""
    vus = set()

    def visite(o):
        if isinstance(o, dict):
            for v in o.values():
                visite(v)
        elif isinstance(o, list):
            for v in o:
                visite(v)
        elif isinstance(o, bool):
            pass
        elif isinstance(o, (int, float)):
            vus.add(float(o))

    for f in sorted(RESULTS.glob("*.json")):
        visite(json.loads(f.read_text(encoding="utf-8")))

    formes = set()
    for v in vus:
        for x in (v, v * 100):           # valeur brute et pourcentage
            for d in range(0, 5):
                formes.add(f"{x:.{d}f}".rstrip("0").rstrip(".") if d else f"{x:.0f}")
                formes.add(f"{x:.{d}f}")
    return {f.lstrip("+") for f in formes}


def autotest(formes: set) -> None:
    """Controle negatif : un verificateur qui accepte tout ne verifie rien.

    On s'assure qu'un nombre absent des resultats est bien rejete. Sans ce test, un
    ensemble `formes` trop large passerait inapercu et le garde-fou serait decoratif.
    """
    faux = ["1 086,9", "0,041", "0,9999", "123 456 789", "7,77"]
    acceptes = [f for f in faux
                if f.replace(" ", "").replace(",", ".") in formes]
    assert not acceptes, (
        f"le verificateur accepte des nombres qui ne sont dans aucun resultat : "
        f"{acceptes}")


texte = RAPPORT.read_text(encoding="utf-8")
# on ignore les blocs de code (commandes de reproduction)
texte = re.sub(r"```.*?```", " ", texte, flags=re.S)
formes = valeurs_json()
autotest(formes)

# Un nombre colle a des lettres fait partie d'un identifiant (TP53, GRCh37, BRCA1,
# PM5, BA1, MD5, H1...) et n'est pas un resultat : on ne le controle pas.
bruts = re.findall(r"(?<![0-9A-Za-z])\d[\d \u202f\u00a0]*(?:[.,]\d+)?(?![0-9A-Za-z])", texte)
inconnus = []
for b in bruts:
    s = b.replace(" ", "").replace("\u202f", "").replace("\u00a0", "").replace(",", ".")
    s = s.rstrip(".")
    if not s or s in AUTORISES or s in formes:
        continue
    if s.lstrip("0") in formes or s.rstrip("0").rstrip(".") in formes:
        continue
    inconnus.append(b.strip())

if inconnus:
    print(f"ECHEC : {len(inconnus)} nombre(s) du rapport introuvable(s) dans results/*.json")
    for x in sorted(set(inconnus)):
        print(f"  {x}")
    sys.exit(1)
print(f"OK : les {len(bruts)} nombres du rapport se retrouvent tous dans results/*.json "
      f"(ou dans la liste des seuils pre-enregistres).")
