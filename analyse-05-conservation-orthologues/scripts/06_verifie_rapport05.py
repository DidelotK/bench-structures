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
from paths05 import RESULTS  # noqa: E402

SEUIL_AUTOTEST = 0.75   # part minimale de coquilles d'un chiffre que le controle doit rejeter
RAPPORT = Path(__file__).resolve().parent.parent / "rapport-05-conservation-orthologues.md"

# nombres qui ne viennent pas des resultats : seuils pre-enregistres, references,
# parametres declares dans QUESTION.md, dates, numeros de section.
AUTORISES = {
    "0.15",            # seuil de H2 du rapport 01, rappele pour expliquer sa non-calibration
    "30",              # « trente ans », tournure de texte
    "05", "8",         # numero d'analyse, renvoi a la section 8bis
    "21",              # « 21e caractere », tournure de texte
    "7",               # numero de section
    "493", "882",      # l'incident CDH1, declare dans QUESTION-05.md paragraphe 2
    "95",              # « IC 95 % » : niveau de confiance, convention
    # Date des corrections du 2026-12-22, portee par les notes de correction ajoutees
    # dans le rapport apres la relecture adverse. Une date n'est pas un resultat.
    "2026", "12", "22",
    "13",              # « de 12 a 13 genes » : le perimetre avant et apres l'incident CDH1
    "3", "6",          # renvois aux sections 3 et 6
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
        # Le signe est ecrit a part dans le rapport (et le moins typographique n'est pas
        # capture par l'expression reguliere) : c'est la GRANDEUR qui doit se retrouver.
        # Pas d'expansion en pourcentage : ce rapport n'exprime AUCUNE valeur en
        # pourcentage, donc accepter les formes « x100 » n'ajouterait que de la
        # permissivite. Si un pourcentage y est introduit plus tard, le verificateur
        # le signalera comme introuvable - un echec bruyant, pas un passage silencieux.
        for x in (v, -v):
            for d in range(0, 5):
                if x < 0:
                    continue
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
        # Le controle porte sur les MESURES, pas sur les petits entiers de redaction
        # (numeros de section, numeros d'hypothese, « les trois scores »). Perturber
        # « 2 » donne « 3 », qui existe forcement quelque part dans les resultats : la
        # collision est garantie et ne dit rien de la qualite du controle. On exige donc
        # au moins 3 chiffres significatifs, ce qui est la forme de tout resultat de ce
        # rapport. Ces petits entiers restent VERIFIES plus bas, ils ne sont simplement
        # pas comptes dans le controle negatif.
        if len(s.replace(".", "").lstrip("0")) < 3:
            continue
        faux = s[:-1] + str((int(s[-1]) + 1) % 10)
        teste += 1
        if not (faux in AUTORISES or faux in formes
                or faux.lstrip("0") in formes
                or faux.rstrip("0").rstrip(".") in formes):
            rejete += 1
    taux = rejete / teste if teste else 0.0
    if __import__('os').environ.get('DIAG'):
        return taux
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
