"""Verifie que chaque nombre du rapport vient d'une CLE de results/*.json.

CE QUI A CHANGE, ET POURQUOI
============================
La premiere version demandait seulement qu'un nombre du rapport se retrouve quelque
part dans results/*.json, sous une de ses mises en forme plausibles. Elle fabriquait
pour cela toutes les formes arrondies de toutes les valeurs de tous les fichiers, a
zero jusqu'a quatre decimales, plus les pourcentages et les Gio. L'ensemble accepte
atteignait des dizaines de milliers de chaines, et le controle negatif a fini par
passer sous son seuil : perturber un chiffre d'un entier de trois chiffres tombait
une fois sur quatre sur un autre resultat reel. Mesure a l'epoque : 70 des 83
collisions portaient sur des entiers de trois chiffres significatifs.

Le defaut n'etait pas le seuil, c'etait le critere. « Ce nombre existe quelque part »
ne vaut rien quand les resultats sont denses ; ce qu'il faut exiger est « ce nombre
vient de cette cle-la ».

COMMENT CELA MARCHE MAINTENANT
==============================
06_tables07.py enregistre chaque nombre qu'il affiche dans
results/manifeste_nombres07.json, avec la valeur dont il est la mise en forme, le
chemin de la cle qui la porte et le format applique. Ce script :

  1. refuse de travailler si le manifeste manque ou ne correspond plus a tables07.md
     (empreinte), parce qu'un manifeste perime accepterait n'importe quoi ;
  2. NE FAIT PAS CONFIANCE au manifeste : pour chaque entree, il relit la valeur a la
     cle annoncee dans results/*.json, lui reapplique la transformation et le format
     declares, et exige de retomber exactement sur le rendu ;
  3. n'accepte un nombre du rapport que s'il est l'un de ces rendus verifies, une
     citation de prose declaree avec sa cle, ou une constante declaree ;
  4. refait son controle negatif contre ce seul ensemble.

CE QU'IL NE FAIT TOUJOURS PAS
=============================
Il controle qu'un nombre vient de la cle annoncee. Il ne controle pas que cette cle
est la BONNE pour la phrase qui l'entoure : un rendu du manifeste reste utilisable
ailleurs dans le rapport sans que rien ne s'en apercoive. Et il ne dit rien de la
grandeur designee. Ce n'est pas une garantie que le rapport dit vrai.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import provenance  # noqa: E402
from paths07 import RESULTS  # noqa: E402

SEUIL_AUTOTEST = 0.75   # part minimale de coquilles d'un chiffre que le controle doit rejeter
RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-07-conservation-genome.md"
MANIFESTE = RESULTS / "manifeste_nombres07.json"

# Constantes qui ne sont pas des mesures : seuils pre-enregistres, numeros de section
# ou d'analyse, proprietes declarees du modele, tailles annoncees par la source.
AUTORISES = {
    "0,018",           # marge d'equivalence, reprise de l'analyse 05 et non rechoisie
    "0,0180",
    "95",              # « IC 95 % », niveau de confiance
    "90",              # seuil de tirages finis de l'amendement
    "07", "05", "06", "01", "02", "03", "04", "08", "09", "10", "11", "12", "13",
    "116",             # release Ensembl
    "2026", "22",      # date des corrections du 2026-12-22, portee par les notes de
                       # correction ajoutees apres la relecture adverse : une date
                       # n'est pas un resultat
    "2,5", "97,5",     # percentiles de l'IC
    "50",              # seuil « >= 50 orthologues » de la regle d'exclusion
    "650",             # « 650 millions de parametres » : propriete declaree du modele
    "10,7", "1,2",     # tailles des dumps en Go, telles qu'annoncees par Ensembl
    # Seuils de profondeur de colonne, pre-enregistres dans QUESTION-07 et non
    # rechoisis : ce sont des parametres de la regle, pas des mesures. « 20 » sert
    # aussi de quantieme dans « 20 decembre ».
    "10", "20", "40",
    # Chiffres seuls : numeros de section, renvois de tableau et marqueurs
    # d'enumeration — « section 3 », « tableau 7 », « **(3)** ». Aucun resultat de ce
    # rapport ne s'ecrit sur un seul chiffre, et le controle negatif les ecarte deja
    # (moins de trois chiffres significatifs), donc les accepter n'affaiblit pas la
    # verification. Les lister ici les rend visibles au lieu de les laisser passer
    # parce qu'un resultat valait par ailleurs 3 ou 7, ce que faisait la version
    # precedente.
    "1", "2", "3", "4", "5", "6", "7", "8", "9",
}

# Nombres cites dans la PROSE et non par un tableau. Chacun est declare AVEC SA CLE et
# verifie comme les rendus du manifeste : c'est ce que « se retrouver avec sa cle »
# veut dire pour une phrase ecrite a la main. En ajouter un sans sa cle est impossible.
CITATIONS_PROSE = {
    "4 281": ("defaut_appariement07.json",
              ["profondeurs", "20", "n_positions_a_plusieurs_variants"], "mil"),
    "5 741": ("defaut_appariement07.json",
              ["profondeurs", "20", "n_variants_mal_apparies"], "mil"),
}


def _canon(s: str) -> str:
    """Forme canonique : sans separateur de milliers, et SANS SIGNE.

    Le motif d'extraction ne capture pas le moins qui precede un nombre, parce qu'un
    tiret dans le rapport est le plus souvent un tiret de ponctuation. La comparaison
    porte donc sur la GRANDEUR, des deux cotes. Consequence a declarer : une erreur de
    SIGNE dans le rapport n'est pas attrapee par ce garde-fou.
    """
    return (s.strip().replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
            .lstrip("+-").rstrip(".").rstrip(","))


def _formate(valeur, mise_en_forme: str) -> str:
    """Reproduit la mise en forme de 06_tables07.py, PUIS la confronte a une
    seconde implementation ecrite autrement.

    Ce fichier etait separe du generateur, mais son code en etait une COPIE :
    les memes f-strings, les memes remplacements. La forme de l'independance
    sans la substance — un defaut dans cette facon de formater aurait ete
    identique des deux cotes et se serait annule, et la comparaison serait
    passee. `audit-scoring` evitait ce piege depuis le depart en reecrivant la
    mise en forme autrement dans ses verificateurs ; ce depot ne le faisait pas.

    `provenance.applique_bis` est cette seconde implementation : arithmetique
    decimale exacte et decoupage manuel des milliers, au lieu du formatage
    flottant du C. Les deux doivent rendre la meme chaine. Utile de savoir que
    ce n'est pas theorique : la premiere version de cette seconde
    implementation etait fausse, et c'est la confrontation qui l'a montre, au
    premier essai, sur « n:1 » applique a 0,05.

    « gio » n'a pas de seconde implementation : le module ne connait pas cette
    mise en forme. Ce rendu-la reste donc verifie par un seul code, et c'est dit
    ici plutot que passe sous silence.
    """
    if mise_en_forme == "mil":
        rendu = f"{valeur:,.0f}".replace(",", " ")
        _confronte(rendu, "n:0", valeur, mise_en_forme)
        return rendu
    if mise_en_forme == "gio":
        return f"{valeur / 2**30:.2f}".replace(".", ",")   # une seule implementation
    if mise_en_forme.startswith("n:"):
        d = int(mise_en_forme.split(":")[1])
        rendu = f"{valeur:,.{d}f}".replace(",", " ").replace(".", ",")
        _confronte(rendu, mise_en_forme, valeur, mise_en_forme)
        return rendu
    raise ValueError(f"mise en forme inconnue : {mise_en_forme}")


def _confronte(rendu: str, spec: str, valeur, mise_en_forme: str) -> None:
    """ARRETE si la seconde implementation ne rend pas la meme chaine."""
    autre = provenance.applique_bis(spec, valeur)
    if autre != rendu:
        sys.exit(f"ARRET : les deux mises en forme de « {mise_en_forme} » divergent "
                 f"sur {valeur!r} : « {rendu} » contre « {autre} ». L'une des deux "
                 f"est fausse ; tant qu'on ne sait pas laquelle, aucun chiffre "
                 f"n'est verifiable.")


def _valeur_a_la_cle(fichier: str, chemin):
    """Relit une valeur a son chemin de cle, donne en LISTE de segments.

    Une chaine jointe par des points ne conviendrait pas : des cles de
    provenance07_dumps.json contiennent elles-memes des points.
    """
    f = RESULTS / fichier
    if not f.exists():
        return None
    o = json.loads(f.read_text(encoding="utf-8"))
    for part in (chemin or []):
        if isinstance(o, dict):
            if part not in o:
                return None
            o = o[part]
        elif isinstance(o, list):
            if not part.isdigit() or int(part) >= len(o):
                return None
            o = o[int(part)]
        else:
            return None
    if isinstance(o, bool) or not isinstance(o, (int, float, str)):
        return None
    if isinstance(o, str):
        return float(o) if o.isdigit() else None
    return o


def _applique(valeur, transformation: str):
    if transformation == "tel quel":
        return valeur
    if transformation == "pourcentage d'une fraction":
        return valeur * 100
    raise ValueError(f"transformation inconnue : {transformation}")


def rendus_verifies() -> dict:
    """Les rendus du manifeste, chacun RECONTROLE contre la cle qu'il annonce."""
    if not MANIFESTE.exists():
        sys.exit(f"ARRET : {MANIFESTE.name} absent. Relancer 06_tables07.py. Sans "
                 f"manifeste, ce script ne peut pas rattacher un nombre a une cle : "
                 f"il echoue, il ne se rabat pas sur un critere plus faible.")
    man = json.loads(MANIFESTE.read_text(encoding="utf-8"))
    empreinte = hashlib.sha256((RESULTS / "tables07.md").read_bytes()).hexdigest()
    if man.get("empreinte_tables07_md") != empreinte:
        sys.exit(f"ARRET : le manifeste ne correspond plus a tables07.md. Relancer "
                 f"06_tables07.py puis 08_assemble07.py. Un manifeste perime "
                 f"accepterait des nombres qui ne sont plus ceux des tableaux.")

    ok, faux = {}, []
    for rendu, e in man["rendus"].items():
        trouve = False
        for cle in e["cles"]:
            fichier, chemin = cle[0], cle[1]
            v = _valeur_a_la_cle(fichier, chemin)
            if v is None:
                continue
            try:
                attendu = _formate(_applique(v, e["transformation"]),
                                   e["mise_en_forme"])
            except (ValueError, TypeError):
                continue
            if _canon(attendu) == _canon(rendu):
                ok[_canon(rendu)] = f"{fichier}:{'/'.join(chemin)}"
                trouve = True
                break
        if not trouve:
            faux.append((rendu, e["cles"][:2]))
    if faux:
        print(f"ECHEC : {len(faux)} rendu(s) du manifeste ne se reproduisent pas "
              f"depuis la cle annoncee. Le manifeste n'est pas cru sur parole :")
        for rendu, cles in faux[:20]:
            print(f"  « {rendu} » annonce par "
                  f"{[c[0] + ':' + '/'.join(c[1]) for c in cles]}")
        sys.exit(1)
    return ok


def citations_verifiees() -> dict:
    """Les nombres de prose declares, controles contre leur cle de la meme facon."""
    ok, faux = {}, []
    for rendu, (fichier, chemin, mise_en_forme) in CITATIONS_PROSE.items():
        v = _valeur_a_la_cle(fichier, chemin)
        if v is None:
            faux.append((rendu, f"{fichier}:{'/'.join(chemin)}", "cle absente"))
            continue
        attendu = _formate(v, mise_en_forme)
        if _canon(attendu) != _canon(rendu):
            faux.append((rendu, f"{fichier}:{'/'.join(chemin)}",
                         f"la cle rend « {attendu} »"))
        else:
            ok[_canon(rendu)] = f"{fichier}:{'/'.join(chemin)}"
    if faux:
        print(f"ECHEC : {len(faux)} citation(s) de prose ne correspondent pas a leur "
              f"cle :")
        for rendu, cle, pourquoi in faux:
            print(f"  « {rendu} » declaree sur {cle} : {pourquoi}")
        sys.exit(1)
    return ok


def autotest(acceptes: set, bruts: list) -> float:
    """Controle negatif : un verificateur qui accepte tout ne verifie rien.

    On perturbe le dernier chiffre de chaque nombre reellement present dans le rapport
    et on exige que la version fautive soit rejetee. C'est exactement la faute
    cherchee : une coquille d'un chiffre. Les collisions restantes sont les cas ou le
    nombre perturbe est, lui aussi, un rendu verifie du manifeste.
    """
    teste = rejete = 0
    collisions = []
    for b in bruts:
        s = _canon(b)
        if not s or not s[-1].isdigit() or s in AUTORISES:
            continue
        # Perturber un numero de section donne un autre petit entier : collision
        # garantie qui ne dit rien. Ces entiers restent verifies par ailleurs.
        if len(s.replace(",", "").lstrip("0")) < 3:
            continue
        faux = s[:-1] + str((int(s[-1]) + 1) % 10)
        teste += 1
        if faux in acceptes or faux in AUTORISES:
            collisions.append((s, faux))
        else:
            rejete += 1
    taux = rejete / teste if teste else 0.0
    if taux < SEUIL_AUTOTEST:
        print(f"ECHEC : controle negatif insuffisant, seules {taux:.1%} des coquilles "
              f"d'un chiffre sont rejetees (seuil {SEUIL_AUTOTEST:.0%}). L'ensemble "
              f"des formes acceptees est trop permissif, la verification ne vaut rien.")
        for s, f in collisions[:20]:
            print(f"  {s} -> {f} accepte")
        sys.exit(1)
    return taux


texte = RAPPORT.read_text(encoding="utf-8")
# Le numero d'un titre « ### Tableau N — » n'est pas une mesure : il est emis par
# l'enumeration de 06_tables07.py. Seul le NUMERO est retire, le corps du tableau reste
# integralement verifie.
texte = re.sub(r"(?m)^### Tableau \d+ — ", "### Tableau — ", texte)
# on ignore les blocs de code (commandes de reproduction)
texte = re.sub(r"```.*?```", " ", texte, flags=re.S)
# ... et les extraits en ligne entre accents graves : noms de fichiers et renvois a des
# lignes de code, jamais des mesures.
texte = re.sub(r"`[^`]*`", " ", texte)

ACCEPTES = rendus_verifies()
ACCEPTES.update(citations_verifiees())

# Un nombre colle a des lettres fait partie d'un identifiant (TP53, GRCh37, B1...) et
# n'est pas un resultat : on ne le controle pas.
bruts = re.findall(r"(?<![0-9A-Za-z])\d[\d \u202f\u00a0]*(?:[.,]\d+)?(?![0-9A-Za-z])",
                   texte)
inconnus = [b.strip() for b in bruts
            if _canon(b) and _canon(b) not in ACCEPTES and _canon(b) not in AUTORISES]

taux = autotest(set(ACCEPTES), bruts)

if inconnus:
    print(f"ECHEC : {len(inconnus)} nombre(s) du rapport ne viennent d'aucune cle de "
          f"results/*.json")
    for x in sorted(set(inconnus)):
        print(f"  {x}")
    sys.exit(1)
print(f"OK : les {len(bruts)} nombres du rapport viennent tous d'une cle de "
      f"results/*.json ({len(ACCEPTES)} rendus distincts, chacun recontrole contre sa "
      f"cle) ou de la liste des constantes declarees.")
print(f"Controle negatif : {taux:.1%} des coquilles d'un chiffre sont rejetees.")
