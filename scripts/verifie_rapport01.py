"""Garde-fou du rapport 01 : chaque nombre vient-il de la cle annoncee ?

Il ne fait PAS confiance a `assemble01.py`. Pour chaque appel `{{cle|format}}`
de `rapport-01-source.md`, il reparcourt le chemin de la cle, relit la valeur,
refait la mise en forme avec une implementation **ecrite separement** --
arithmetique decimale exacte et decoupage des milliers a la main, la ou
l'assembleur emploie des f-strings -- puis **reassemble le rapport entier** et
exige l'egalite octet pour octet avec `rapport-01-benchmark.md`. Une mise en
forme partagee ferait s'annuler ses propres erreurs des deux cotes.

COUVERTURE PARTIELLE. Il lit les marqueurs `<!-- @couvert N : ... -->` de la
source et **ne controle que ces sections-la**. Il imprime, a chaque execution,
la liste de ce qu'il couvre ET la liste de ce qu'il ne couvre pas. Il ne dit
jamais que le rapport entier est verifie, parce qu'il ne l'est pas.

Ce qu'il fait, dans les sections couvertes :
 1. reassemblage independant, egalite octet pour octet avec le rapport publie ;
 2. aucun nombre affiche hors des rendus re-derives et des constantes declarees,
    chacune avec son motif ecrit ;
 3. controle negatif : chaque chiffre du rapport est perturbe tour a tour, et
    la perturbation doit etre refusee. Un controle qui ne refuse rien ne prouve
    rien ;
 4. les ecarts declares (`{{ECART:...}}`) -- un nombre publie qui ne se
    re-derive pas de sa cle -- sont nommes, et font sortir en erreur.

CE QU'IL N'ETABLIT PAS. Que la cle appelee soit la **bonne pour la phrase**
qui l'entoure. Deux cles portant la meme valeur sont interchangeables pour ce
controle : rien ici ne distingue « clef juste » de « clef juste, mauvaise
phrase ». Cela, seule une relecture le dit -- et c'est precisement pour cela
que la source porte la cle a cote du texte, au lieu de la faire chercher apres
coup par correspondance de valeur.

Rejouer :
    .venv/Scripts/python.exe -I scripts/verifie_rapport01.py
"""
from __future__ import annotations

import decimal
import json
import random
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
RES = R / "results"
SOURCE = R / "rapport-01-source.md"
RAPPORT = R / "rapport-01-benchmark.md"
ASSEMBLEUR = R / "scripts" / "assemble01.py"

FICHIERS = {
    "C": "dataset_composition", "F": "dataset_filtering", "G": "oncogene_gap",
    "M": "metrics_esm2_t33_650M_UR50D", "N": "metrics_esm2_t36_3B_UR50D",
    "V": "verdicts", "U": "vus_descriptive", "S": "substitution_signal",
    "H": "heterogeneite", "B": "bootstrap_grappe", "P": "data_provenance",
    "E": "environment",
}
D = {c: json.loads((RES / f"{n}.json").read_text(encoding="utf-8"))
     for c, n in FICHIERS.items()}

JETON = re.compile(r"(?<![0-9A-Za-z\u00c0-\u00ff])"
                   r"\d(?:[\d.,\u0020\u00a0\u202f]*\d)?"
                   r"(?![0-9A-Za-z\u00c0-\u00ff])")


# --------------------------------------------------------------------------
# Mise en forme : SECONDE implementation, volontairement construite autrement
# --------------------------------------------------------------------------

def _milliers(chiffres: str) -> str:
    """Groupe par trois a la main, sans f-string et sans `:,`."""
    bouts = []
    while len(chiffres) > 3:
        bouts.insert(0, chiffres[-3:])
        chiffres = chiffres[:-3]
    bouts.insert(0, chiffres)
    return " ".join(bouts)


def _decimal(x, d: int):
    """(negatif, partie entiere, decimales) par arrondi decimal exact."""
    negatif = float(x) < 0
    exact = decimal.Decimal(repr(abs(float(x))))
    arrondi = exact.quantize(decimal.Decimal(1).scaleb(-d),
                             rounding=decimal.ROUND_HALF_EVEN)
    brut = str(arrondi).replace(".", "").rjust(d + 1, "0")
    return negatif, (brut[:-d] if d else brut), (brut[-d:] if d else "")


def forme_bis(x, f: str) -> str:
    if f == "s":
        if not isinstance(x, str):
            raise ValueError(f"{x!r} n'est pas une chaine")
        return x
    if f == "c":
        if not isinstance(x, (list, dict)):
            raise ValueError(f"{x!r} n'a pas d'elements a compter")
        return _milliers(str(len(x)))
    if isinstance(x, (str, bool)):
        raise ValueError(f"{x!r} n'est pas un nombre (format {f!r})")
    if f == "n":
        if float(x) != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return ("\u2212" if int(x) < 0 else "") + _milliers(str(abs(int(x))))
    signe = f.startswith("+")
    if signe:
        f = f[1:]
    if f.startswith("%"):
        if signe:
            raise ValueError("pas de pourcentage signe")
        d = int(f[1:])
        neg, ent, dec = _decimal(float(x) * 100, d)
        return (("\u2212" if neg else "") + _milliers(ent)
                + ("," + dec if d else "") + " %")
    d = int(f)
    neg, ent, dec = _decimal(float(x), d)
    corps = _milliers(ent) + ("," + dec if d else "")
    if neg:
        return "\u2212" + corps
    return ("+" if signe else "") + corps


# --------------------------------------------------------------------------

def a_la_cle(cle: str):
    o = D[cle.split(".")[0]]
    for p in cle.split(".")[1:]:
        o = o[int(p)] if isinstance(o, list) else o[p]
    return o


def calcule(expr: str):
    """Evaluateur independant : reduction de gauche a droite, sans priorite.

    Ecrit autrement que celui de l'assembleur (reduction par accumulateur sur
    des paires (operateur, cle) plutot que boucle indexee), meme semantique
    declaree. Un litteral n'est pas une cle : il echoue, comme il doit.
    """
    bouts = re.split(r" ([-+*/]) ", expr)
    total = a_la_cle(bouts[0].strip())
    for i in range(1, len(bouts), 2):
        op, suivant = bouts[i], a_la_cle(bouts[i + 1].strip())
        if op == "+":
            total = total + suivant
        elif op == "-":
            total = total - suivant
        elif op == "*":
            total = total * suivant
        elif op == "/":
            total = total / suivant
        else:
            raise ValueError(f"operateur inconnu : {op!r}")
    return total


def canon(rendu: str) -> str:
    return (rendu.strip().rstrip("%").strip()
            .replace(" ", "").replace("\u202f", "").replace("\u00a0", "")
            .lstrip("+-\u2212").rstrip(".").rstrip(","))


# --------------------------------------------------------------------------
# Les constantes declarees sont LUES dans l'assembleur, jamais recopiees ici :
# deux listes qui derivent l'une de l'autre finiraient par mentir ensemble.
# --------------------------------------------------------------------------

def declarations():
    code = ASSEMBLEUR.read_text(encoding="utf-8")
    bloc = re.search(r"\nAUTORISES = \{\n(.*?)\n\}\n", code, re.S)
    if not bloc:
        sys.exit("ARRET : AUTORISES introuvable dans assemble01.py ; un "
                 "garde-fou qui ne trouve pas la liste des constantes "
                 "declarees ne passe pas en silence")
    entrees = re.findall(r'^    "([^"]*)":\s*(.*?)(?=\n    "|\Z)',
                         bloc[1], re.S | re.M)
    if not entrees:
        sys.exit("ARRET : aucune constante lisible dans AUTORISES")
    # Le motif est la concatenation des litteraux de chaine qui suivent le
    # deux-points. Un motif vide, ou reduit a un mot, n'est pas un motif : une
    # constante sans justification ecrite arrete le controle.
    sans_motif = [c for c, m in entrees
                  if len("".join(re.findall(r'"([^"]*)"', m)).strip()) < 10]
    if sans_motif:
        sys.exit(f"ARRET : constante(s) declaree(s) sans motif ecrit : "
                 f"{sans_motif}")
    bloc_m = re.search(r"\nMOTIFS = \{\n(.*?)\n\}\n", code, re.S)
    if not bloc_m:
        sys.exit("ARRET : MOTIFS introuvable dans assemble01.py")
    lignes_m = [l for l in bloc_m[1].split("\n") if l.strip()]
    motifs = re.findall(r'^    r"(.*?)": "(.*?)",?$', bloc_m[1], re.M)
    if not motifs or len(motifs) != len(lignes_m):
        sys.exit(f"ARRET : {len(lignes_m) - len(motifs)} ligne(s) de MOTIFS "
                 f"illisible(s) ; un motif qu'on ne sait pas relire ne doit "
                 f"pas etre applique en silence")
    vides = [p for p, m in motifs if len(m.strip()) < 10]
    if vides:
        sys.exit(f"ARRET : motif(s) declare(s) sans justification : {vides}")
    return {canon(c) for c, _ in entrees}, [p for p, _ in motifs]


# --------------------------------------------------------------------------
# Zones declarees couvertes : parsees ici, pas demandees a l'assembleur.
# --------------------------------------------------------------------------
DEBUT = re.compile(r"^<!-- @couvert (\S+) : (.+) -->$")
FIN = re.compile(r"^<!-- @fin (\S+) -->$")


def decoupe(src):
    couverts, ouvert, debut = [], None, None
    lignes = src.split("\n")
    for i, ligne in enumerate(lignes):
        d, f = DEBUT.match(ligne), FIN.match(ligne)
        if d:
            if ouvert:
                sys.exit(f"ARRET : zone {d[1]} ouverte dans {ouvert[0]}")
            ouvert, debut = (d[1], d[2]), i
        elif f:
            if not ouvert or f[1] != ouvert[0]:
                sys.exit(f"ARRET : fin de zone {f[1]} incoherente")
            couverts.append({"label": ouvert[0], "titre": ouvert[1],
                             "debut": debut, "fin": i})
            ouvert = None
    if ouvert:
        sys.exit(f"ARRET : zone {ouvert[0]} jamais fermee")
    if not couverts:
        sys.exit("ARRET : aucune section declaree couverte ; ce verificateur "
                 "n'a alors rien a affirmer")
    return couverts


def sections_du_rapport(texte):
    """(numero, titre) des sections `## ...` du rapport publie.

    Le numero sert a dire exactement ce qui n'est pas couvert. « 8 » et
    « 8bis » sont deux sections distinctes : les confondre ferait passer pour
    verifiee une section qui ne l'est pas.
    """
    out = []
    for l in texte.split("\n"):
        if l.startswith("## "):
            m = re.match(r"^## (\d+(?: ?bis|bis)?)\. ", l)
            out.append((m[1].replace(" ", "") if m else None, l.lstrip("# ")))
    return out


# --------------------------------------------------------------------------

def main() -> int:
    if not RAPPORT.exists():
        sys.exit(f"ARRET : {RAPPORT.name} absent ; lancer assemble01.py")
    src = SOURCE.read_text(encoding="utf-8")
    publie = RAPPORT.read_text(encoding="utf-8")
    autorises, motifs = declarations()
    couverts = decoupe(src)

    surs, detail, ecarts = set(), [], []
    # Le texte est re-derive deux fois (rapport entier, puis zone par zone) :
    # on n'enregistre les appels qu'une fois, sinon les comptes affiches
    # doubleraient et le compte rendu mentirait.
    note = [True]

    def remplace(m):
        appel = m[1]
        if appel.startswith("ECART:"):
            cible, texte = appel.split(":", 1)[1].rsplit(":", 1)
            cle, f = cible.rsplit("|", 1)
            attendu = forme_bis(calcule(cle), f)
            if attendu == texte:
                sys.exit(f"ARRET : ecart declare sur {cle} alors que la cle "
                         f"redonne {texte!r}")
            if note[0]:
                ecarts.append((cle, f, attendu, texte))
            surs.add(canon(texte))      # le texte publie, pas le rendu de la cle
            return texte
        cle, f = appel.rsplit("|", 1)
        try:
            valeur = calcule(cle)
        except (KeyError, IndexError, TypeError, ValueError) as e:
            sys.exit(f"ARRET : la cle « {cle} » appelee par la source n'est "
                     f"pas lisible dans les resultats ({e})")
        rendu = forme_bis(valeur, f)
        surs.add(canon(rendu))
        if note[0]:
            detail.append({"cle": cle, "format": f, "rendu": rendu})
        return rendu

    # 1. reassemblage independant
    reconstruit = re.sub(r"\{\{(.+?)\}\}", remplace, src)
    reconstruit = "\n".join(l for l in reconstruit.split("\n")
                            if not (DEBUT.match(l) or FIN.match(l)))
    if reconstruit != publie:
        for i, (a, b) in enumerate(zip(reconstruit.split("\n"),
                                       publie.split("\n")), 1):
            if a != b:
                print(f"  ligne {i} divergente\n    re-derive : {a}\n"
                      f"    publie    : {b}")
                break
        sys.exit("ARRET : le rapport re-derive depuis les cles, par une "
                 "seconde mise en forme, n'est pas identique au rapport "
                 "publie")

    # les zones couvertes, reperees dans le texte reconstruit
    note[0] = False
    lignes_src = src.split("\n")
    zones_texte = []
    for z in couverts:
        bloc = "\n".join(lignes_src[z["debut"] + 1:z["fin"]])
        bloc = re.sub(r"\{\{(.+?)\}\}", remplace, bloc)
        if bloc not in publie:
            sys.exit(f"ARRET : la section {z['label']} re-derivee ne se "
                     f"retrouve pas telle quelle dans le rapport publie")
        zones_texte.append((z, bloc))

    # 2. aucun nombre sans origine dans les zones couvertes
    def controle(texte):
        nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)", " ", texte, flags=re.S)
        nu = "\n".join(l for l in nu.split("\n")
                       if not re.match(r"^\|[\s\-:|]+\|$", l))
        for motif in motifs:
            nu = re.sub(motif, " ", nu)
        orphelins = []
        for m in JETON.finditer(nu):
            c = canon(m.group())
            if c and c not in surs and c not in autorises:
                orphelins.append(m.group().strip())
        return sorted(set(orphelins))

    total_jetons = 0
    for z, bloc in zones_texte:
        orphelins = controle(bloc)
        if orphelins:
            print(f"ECHEC : section {z['label']} ({z['titre']}) : "
                  f"{len(orphelins)} nombre(s) sans origine : {orphelins}")
            return 1
        total_jetons += len(JETON.findall(bloc))

    # 3. controle negatif : un chiffre perturbe doit etre refuse
    rng = random.Random(20261224)
    attrapes = jetons = 0
    for _z, bloc in zones_texte:
        for m in JETON.finditer(bloc):
            chiffres = [i for i, ch in enumerate(m.group()) if ch.isdigit()]
            if not chiffres:
                continue
            jetons += 1
            i = rng.choice(chiffres)
            autre = str((int(m.group()[i]) + 1 + rng.randrange(9)) % 10)
            faux = m.group()[:i] + autre + m.group()[i + 1:]
            if controle(bloc[:m.start()] + faux + bloc[m.end():]):
                attrapes += 1
    taux = attrapes / jetons if jetons else 0.0

    # 4. compte rendu, et ce qui n'est PAS couvert
    titres = sections_du_rapport(publie)
    labels = {z["label"] for z in couverts}
    inconnus = labels - {num for num, _ in titres if num}
    if inconnus:
        sys.exit(f"ARRET : la source declare couvrir des sections qui "
                 f"n'existent pas dans le rapport : {sorted(inconnus)}")
    non_couvertes = [t for num, t in titres if num not in labels]
    print(f"sections COUVERTES ({len(couverts)}) : "
          + ", ".join(f"{z['label']} - {z['titre']}" for z in couverts))
    print(f"sections NON couvertes ({len(non_couvertes)}), recopiees telles "
          f"quelles et dont AUCUN nombre n'est verifie ici :")
    for t in non_couvertes:
        print("   " + t)
    print(f"\nOK : dans les sections couvertes, les {jetons} nombres affiches "
          f"viennent tous d'une cle de results/*.json ({len(detail)} appels, "
          f"{len(surs)} rendus distincts, chacun re-derive par une seconde "
          f"implementation) ou d'une constante declaree avec son motif "
          f"({len(autorises)} constantes, {len(motifs)} motifs)")
    # Information, pas verdict : les constantes qui ne servent a aucune section
    # couverte restent declarees pour les sections qui ne le sont pas encore.
    besoin = set()
    for _z, bloc in zones_texte:
        nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)", " ", bloc, flags=re.S)
        for motif in motifs:
            nu = re.sub(motif, " ", nu)
        besoin |= {canon(m.group()) for m in JETON.finditer(nu)}
    inutiles = sorted(autorises - besoin)
    print(f"constantes declarees mais inutiles aux sections couvertes "
          f"({len(inutiles)}) : elles valent pour les sections non couvertes")
    print(f"controle negatif : {taux:.1%} des chiffres perturbes sont refuses "
          f"({attrapes} sur {jetons})")
    if taux < 0.50:
        print("ECHEC : moins de la moitie des perturbations sont attrapees ; "
              "le controle ne vaut rien")
        return 1
    if ecarts:
        print(f"\nECHEC : {len(ecarts)} nombre(s) publie(s) ne se re-derivent "
              f"PAS de leur cle :")
        for cle, f, attendu, texte in ecarts:
            print(f"  publie {texte!r} ; la cle {cle} (format {f}) donne "
                  f"{attendu!r}")
        print("  le texte publie est conserve tel quel : corriger un chiffre "
              "publie est une decision humaine, pas une reecriture automatique")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
