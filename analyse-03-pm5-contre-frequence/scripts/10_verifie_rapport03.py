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
from paths03 import RESULTS  # noqa: E402

SEUIL_AUTOTEST = 0.75   # part minimale de coquilles d'un chiffre que le controle doit rejeter
RAPPORT = Path(__file__).resolve().parent.parent / "rapport-03-pm5-contre-frequence.md"

# nombres qui ne viennent pas des resultats : seuils pre-enregistres, references,
# parametres declares dans QUESTION.md, dates, numeros de section.
AUTORISES = {
    "1.05", "1.50", "1.20", "0.85", "0.90",                      # seuils H1 a H7
    "25",                                                        # fenetre W du nul C
    "10000", "0",                                                # tirages, seed
    "1", "2", "3", "4",                                          # niveaux d'etoiles
    "2026", "12", "19", "01", "02", "03",                        # dates et renvois
    "5", "6", "7", "8", "9", "11", "13", "14",                   # numeros de section
    "0.092", "0.048", "0.167", "0.443", "52", "1425", "1.425",   # rappels analyses 01-02
    "187049", "187 049", "12", "20",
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
        elif isinstance(o, str) and o.isdigit():
            # une valeur numerique stockee comme chaine reste une valeur sortie d'un
            # script : la version de ClinVar, par exemple.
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


def autotest(formes: set, bruts: list) -> float:
    """Controle negatif : un verificateur qui accepte tout ne verifie rien.

    Plutot que de tester des valeurs inventees - qui peuvent se trouver etre de vrais
    resultats, et le controle devient alors un faux echec - on perturbe le dernier
    chiffre de chaque nombre reellement present dans le rapport et on verifie que la
    version fautive est rejetee. C'est exactement la faute qu'on cherche a attraper :
    une coquille d'un chiffre. Le taux n'atteint pas 100 % parce qu'un nombre perturbe
    peut coincider avec un autre resultat reel ; ces collisions sont comptees.
    """
    teste = rejete = 0
    for b in bruts:
        s = b.replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
        s = s.replace(",", ".").rstrip(".")
        if not s or not s[-1].isdigit() or s in AUTORISES:
            continue
        faux = s[:-1] + str((int(s[-1]) + 1) % 10)
        teste += 1
        if not (faux in AUTORISES or faux in formes
                or faux.lstrip("0") in formes
                or faux.rstrip("0").rstrip(".") in formes):
            rejete += 1
    taux = rejete / teste if teste else 0.0
    assert taux >= SEUIL_AUTOTEST, (
        f"controle negatif insuffisant : seules {taux:.1%} des coquilles d'un chiffre "
        f"sont rejetees (seuil {SEUIL_AUTOTEST:.0%}). L'ensemble des formes acceptees "
        f"est trop permissif, la verification ne vaut rien.")
    return taux


texte = RAPPORT.read_text(encoding="utf-8")
# on ignore les blocs de code (commandes de reproduction)
texte = re.sub(r"```.*?```", " ", texte, flags=re.S)
formes = valeurs_json()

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

taux = autotest(formes, bruts)

if inconnus:
    print(f"ECHEC : {len(inconnus)} nombre(s) du rapport introuvable(s) dans results/*.json")
    for x in sorted(set(inconnus)):
        print(f"  {x}")
    sys.exit(1)
print(f"OK : les {len(bruts)} nombres du rapport se retrouvent tous dans results/*.json "
      f"(ou dans la liste des seuils pre-enregistres).")
print(f"Controle negatif : {taux:.1%} des coquilles d'un chiffre sont rejetees.")
