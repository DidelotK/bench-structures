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
from paths07 import RESULTS  # noqa: E402

SEUIL_AUTOTEST = 0.75   # part minimale de coquilles d'un chiffre que le controle doit rejeter
RAPPORT = Path(__file__).resolve().parent.parent / "rapport-07-conservation-genome.md"

# nombres qui ne viennent pas des resultats : seuils pre-enregistres, references,
# parametres declares dans QUESTION.md, dates, numeros de section.
AUTORISES = {
    "0.0180",          # marge, reprise de l'analyse 05 et non rechoisie
    "95",              # « IC 95 % », niveau de confiance
    "90",              # seuil de tirages finis de l'amendement
    "07", "05", "06",  # numeros d'analyse
    "116",             # release Ensembl
    "2.5", "97.5",     # percentiles de l'IC
    "50",              # seuil « >= 50 orthologues » de la regle d'exclusion
    # Taille du modele primaire, « 650 millions de parametres » : une propriete declaree
    # du modele, pas une mesure de cette analyse. Elle etait acceptee jusqu'ici parce
    # qu'un gene du vidage `stats_par_gene` portait la valeur 650 ; sortir ce vidage de
    # results/*.json a rendu la coincidence visible, ce qui est exactement l'effet voulu.
    "650",
    "10.7", "1.2",     # tailles des dumps en Go, telles qu'annoncees par Ensembl
    "8", "9",          # numeros de section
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
    # Une part stockee en fraction est souvent ecrite en pourcentage dans le rapport :
    # 0,0653 -> 6,53 %. C'est une MISE EN FORME de la meme valeur, pas un autre nombre.
    # Le facteur est applique aux seules fractions, pour ne pas fabriquer des formes a
    # partir de comptes entiers (61 936 ne devient pas 6 193 600).
    vus |= {v * 100 for v in vus if 0 < abs(v) < 1}
    # Une taille de fichier est stockee en octets et ecrite en Gio dans le rapport :
    # 11 230 217 327 -> 10,46 Gio. Meme principe que le pourcentage, une mise en forme
    # de la meme valeur. Le seuil evite de fabriquer des formes a partir de petits
    # comptes, qui donneraient des valeurs proches de zero collisionnant avec tout.
    vus |= {v / 2**30 for v in vus if abs(v) > 2**30}
    for v in vus:
        # Le signe est ecrit a part dans le rapport : c'est la GRANDEUR qui compte.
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
        # Le controle porte sur les MESURES : perturber un numero de section donne un
        # autre petit entier, collision garantie qui ne dit rien. Ces entiers restent
        # verifies plus bas, ils ne comptent simplement pas dans le controle negatif.
        if len(s.replace(".", "").lstrip("0")) < 3:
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
# Le numero d'un titre « ### Tableau N — » n'est pas une mesure : il est emis par
# l'enumeration de 06_tables07.py, et le confronter a results/*.json n'a aucun sens. Les
# numeros 1 a 10 ne passaient que parce qu'un resultat valait par ailleurs 1, 2, 3 ... ;
# le onzieme tableau l'a rendu visible. Seul le NUMERO est retire, le corps du tableau
# reste integralement verifie.
texte = re.sub(r"(?m)^### Tableau \d+ — ", "### Tableau — ", texte)
# on ignore les blocs de code (commandes de reproduction)
texte = re.sub(r"```.*?```", " ", texte, flags=re.S)
# ... et les extraits en ligne entre accents graves : ce sont des noms de fichiers et des
# renvois a des lignes de code (`01_census03.py:142`, `QUESTION-06.md`), jamais des
# mesures. Les laisser passer obligerait a inscrire chaque numero de ligne dans la liste
# des valeurs autorisees, ce qui la rendrait assez permissive pour ne plus rien verifier.
texte = re.sub(r"`[^`]*`", " ", texte)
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
