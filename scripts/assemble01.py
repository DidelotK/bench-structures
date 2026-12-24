"""Assemble rapport-01-benchmark.md depuis rapport-01-source.md.

Forme forte de la provenance : la source **recoit** le chemin de la cle
(`{{M.pooled.score_esm.auroc|3}}`) au lieu de le faire chercher apres coup. Le
mecanisme historique de ce depot, `scripts/provenance.py`, fait l'inverse : il
cherche les cles dont la valeur reproduit le nombre affiche, de sorte qu'une
cle sans rapport avec la phrase passe le controle des qu'elle reproduit les
chiffres. Ici, la cle est ecrite a cote de la phrase, et c'est la seule que le
generateur lit.

COUVERTURE PARTIELLE, ET ELLE EST DECLAREE. Seules les sections encadrees par
`<!-- @couvert N : titre -->` ... `<!-- @fin N -->` sont cablees. Dans une
section couverte, tout nombre affiche sans cle ARRETE le generateur, sauf s'il
figure dans AUTORISES avec son motif. Hors zone couverte, le texte est recopie
tel quel et n'est pas controle : le generateur le dit, et
`scripts/verifie_rapport01.py` le redit, en nommant les sections.

Fichiers lus : results/*.json (lecture seule). Le rapport publie ne doit pas
changer d'un octet.

Formats : n entier (milliers espaces), 0..6 decimales, +1..+6 decimale signee
          (plus explicite, moins typographique U+2212), %0..%2 pourcentage,
          s chaine declaree, c nombre d'elements a la cle.

Une poignee de nombres publies ne sont a AUCUNE cle : ce sont des differences
ou des rapports entre cles, que le pipeline n'a jamais ecrits. Plutot que de
les taper a la main, la source porte l'operation :
`{{F.08_faux_sens - F.09_ambigu - F.10_autre_classification|n}}`. Operateurs
`+ - * /`, evalues STRICTEMENT de gauche a droite, sans priorite et sans
parentheses : une expression qui en aurait besoin doit etre refusee plutot que
devinee. Le verificateur refait le calcul avec son propre evaluateur.

    .venv/Scripts/python.exe -I scripts/assemble01.py
    .venv/Scripts/python.exe -I scripts/assemble01.py --test
"""
import json
import re
import sys
from pathlib import Path

R = Path(__file__).resolve().parent.parent
RES = R / "results"

FICHIERS = {
    "C": "dataset_composition",
    "F": "dataset_filtering",
    "G": "oncogene_gap",
    "M": "metrics_esm2_t33_650M_UR50D",
    "N": "metrics_esm2_t36_3B_UR50D",
    "V": "verdicts",
    "U": "vus_descriptive",
    "S": "substitution_signal",
    "H": "heterogeneite",
    "B": "bootstrap_grappe",
    "P": "data_provenance",
    "E": "environment",
}
D = {c: json.loads((RES / f"{n}.json").read_text(encoding="utf-8"))
     for c, n in FICHIERS.items()}

# --------------------------------------------------------------------------
# Constantes declarees : chacune porte son motif ecrit. Pas de constante sans
# motif. Ce ne sont PAS des mesures de ce depot : ce sont des seuils
# pre-enregistres, des reperes de lecture, des numeros, ou des chiffres cites
# d'une source exterieure qui n'a jamais ete persistee dans results/.
# --------------------------------------------------------------------------
AUTORISES = {
    # -- seuils pre-enregistres (QUESTION.md, commite avant tout calcul) --
    "0,80": "seuil pre-enregistre de H1, et borne de lecture reprise en 8bis",
    "0,15": "seuil pre-enregistre de H2",
    "0,10": "seuil pre-enregistre de H3",
    "0,03": "seuil pre-enregistre de H4",
    "0,05": "seuil pre-enregistre de H5",
    "0,02": "seuil pre-enregistre de H6",
    "20": "seuil d'evaluabilite pre-enregistre : 20 variants par classe",
    "3": "seuil relache de 3 variants par classe, et « 3 benins » du couple "
         "oncogene (la valeur est aussi a la cle G.par_role.oncogene.n_benin)",
    # -- reperes de lecture, non mesures --
    "95": "niveau de confiance des intervalles",
    "0,5": "une AUROC de 0,5 ne discrimine rien : le plancher du hasard",
    "10": "validation croisee a 10 plis du null d'identite de gene",
    "2": "le filtre « >= 2 etoiles » de ClinVar, et « deux classes »",
    "1": "numero de section et « type 1 »",
    "4": "numero de section",
    "5": "numero de section",
    "6": "numero de section et de sous-section",
    "7": "numero de section",
    "8": "numero de section",
    "9": "numero de section",
    # -- citations exterieures, jamais persistees dans results/ --
    "0,921": "AUROC du null de gene rapportee par le preprint (a), citation",
    "0,036": "borne basse de la marge des supervises chez (a), citation",
    "0,044": "borne haute de la marge des supervises chez (a), citation",
    "0,892": "AUROC clinique d'ESM-1b dans la table A17 de ProteinGym, citation",
    "0,981": "AUROC de ClinPred dans la table A17 de ProteinGym, citation",
    "0,928": "AUROC de REVEL dans la table A17 de ProteinGym, citation",
    "0,414": "Spearman moyen d'ESM2 650M sur la table DMS de ProteinGym, "
             "citation ; ce n'est pas une AUROC",
    "0,884": "auROC rapportee par arXiv 2405.06729 sur son propre jeu, citation",
    "29": "nombre de modeles de la table A17 de ProteinGym, citation",
    "16": "rang d'ESM-1b dans la table A17 de ProteinGym, citation",
    "114 221": "taille du jeu ClinVar d'arXiv 2405.06729, citation",
    "11 298": "nombre de proteines du jeu d'arXiv 2405.06729, citation",
    "13 195": "nombre de genes de ClinVar entier chez (a), citation",
    "768": "genes du Cancer Gene Census chez Lee 2026b, citation",
    "49": "predicteurs evalues par Lee 2026b, citation ; aussi les 49 "
          "pathogenes de PIK3CA, qui sont a la cle G.par_gene.8.n_pathogene",
    "0,001": "seuil de frequence allelique gnomAD de la recette Lee 2026b",
    "0.001": "le meme seuil, dans la citation verbatim en anglais",
    "42": "predicteurs sur 49 moins performants sur oncogenes chez Lee 2026b, "
          "citation ; aussi les 42 benins d'APC, a la cle G.par_gene.0.n_benin",
    "86": "part en pourcent de ces 42 predicteurs, citation",
    "0,030": "ecart moyen d'AUROC oncogenes/suppresseurs chez Lee 2026b, citation",
    "0,026": "ecart entre 0,884 (citation jamais persistee) et l'AUROC de ce "
             "travail : un de ses deux termes n'etant a aucune cle, la "
             "difference ne peut pas etre derivee ; la phrase la declare "
             "ininterpretable",
    "0,88": "la valeur « ~0,88 » qu'une version anterieure attribuait a tort a "
            "ProteinGym ; citee ici pour etre refutee",
    "250": "ordre de grandeur du nombre d'essais DMS de ProteinGym, citation",
    "2024": "annee de publication du preprint arXiv 2405.06729, citation",
    "2405.06729": "identifiant arXiv du preprint cite",
    # -- le reste du rapport, hors zones couvertes, n'est pas controle --
}

# Motifs declares : des suites de chiffres qui ne sont pas des grandeurs, et
# qu'aucune cle ne peut porter. Chacun porte son motif, comme une constante.
MOTIFS = {
    r"\d{4}-\d{2}-\d{2}": "date ISO d'une correction ou de la redaction",
    r"(?m)^#+ +\d[\d.]*(?: ?bis)?\.?": "numerotation d'un titre de section",
    r"(?<=[A-Z])\d+(?:/\d+)+": "nom de gene abrege, comme BRCA1/2",
    r"ESM-?\d+[a-z]?": "nom de modele, comme ESM-2, ESM2 ou ESM-1b",
    r"(?:section|sections|§)\s+\d[\d.]*(?: ?bis)?": "renvoi a une section, par son numero",
    r"[a-z_]+\d+[a-z_]*\.py": "nom d'un fichier de script, qui porte son numero d'etape",
}

ENTETE_TABLE = re.compile(r"^\|[\s\-:|]+\|$")
MARQUE_DEBUT = re.compile(r"^<!-- @couvert (\S+) : (.+) -->$")
MARQUE_FIN = re.compile(r"^<!-- @fin (\S+) -->$")
NOMBRE = re.compile(r"(?<![\w\u00c0-\u00ff])\d(?:[\d., ]*\d)?(?![\w\u00c0-\u00ff])")


ECARTS = []


def fr(x, f):
    """Mise en forme francaise. Toute incoherence format/valeur est une erreur."""
    if f == "s":
        if not isinstance(x, str):
            raise ValueError(f"{x!r} n'est pas une chaine")
        return x
    if f == "c":
        if not isinstance(x, (list, dict)):
            raise ValueError(f"{x!r} n'a pas d'elements a compter")
        return f"{len(x):,}".replace(",", " ")
    if isinstance(x, str) or isinstance(x, bool):
        raise ValueError(f"{x!r} n'est pas un nombre (format {f!r})")
    if f == "n":
        if x != int(x):
            raise ValueError(f"{x} n'est pas entier")
        return f"{int(x):,}".replace(",", " ")
    signe = f.startswith("+")
    if signe:
        f = f[1:]
    if f.startswith("%"):
        if signe:
            raise ValueError("pas de pourcentage signe")
        return f"{100 * x:.{int(f[1:])}f}".replace(".", ",") + " %"
    rendu = f"{x:.{int(f)}f}".replace(".", ",").replace("-", "\u2212")
    if signe and not rendu.startswith("\u2212"):
        rendu = "+" + rendu
    return rendu


def a_la_cle(cle):
    bouts = cle.split(".")
    o = D[bouts[0]]
    for p in bouts[1:]:
        o = o[int(p)] if isinstance(o, list) else o[p]
    return o


OPS = {"+": lambda a, b: a + b, "-": lambda a, b: a - b,
       "*": lambda a, b: a * b, "/": lambda a, b: a / b}


def evalue(expr):
    """Une cle, ou des cles separees par + - * / , de gauche a droite.

    Pas de parentheses, pas de priorite, pas de litteral : un nombre ecrit dans
    l'expression serait un nombre tape a la main qui aurait contourne le
    controle, donc il est refuse.
    """
    # Les operateurs sont reconnus a leurs espaces : une cle peut contenir un
    # espace (« reparation MMR »), un operateur jamais.
    jetons = [j.strip() for j in re.split(r" ([-+*/]) ", expr)]
    if not jetons or len(jetons) % 2 == 0 or not all(jetons):
        raise ValueError(f"expression mal formee : {expr!r}")
    valeur = a_la_cle(jetons[0])
    for i in range(1, len(jetons), 2):
        op = jetons[i]
        if op not in OPS:
            raise ValueError(f"operateur inconnu : {op!r}")
        valeur = OPS[op](valeur, a_la_cle(jetons[i + 1]))
    return valeur


def zones(src):
    """Decoupe la source : [(label, titre, texte)] couverts, et le reste.

    Un marqueur orphelin, imbrique ou mal ferme arrete le generateur : un
    decoupage qu'on ne sait pas lire ne doit pas passer pour une couverture.
    """
    couverts, ouvert, debut, lignes = [], None, None, src.split("\n")
    for i, ligne in enumerate(lignes):
        d, f = MARQUE_DEBUT.match(ligne), MARQUE_FIN.match(ligne)
        if d:
            if ouvert:
                raise ValueError(f"zone {d[1]} ouverte dans la zone {ouvert[0]}")
            ouvert, debut = (d[1], d[2]), i + 1
        elif f:
            if not ouvert:
                raise ValueError(f"fin de zone {f[1]} sans ouverture")
            if f[1] != ouvert[0]:
                raise ValueError(f"zone {ouvert[0]} fermee par {f[1]}")
            couverts.append((ouvert[0], ouvert[1], "\n".join(lignes[debut:i])))
            ouvert = None
    if ouvert:
        raise ValueError(f"zone {ouvert[0]} jamais fermee")
    return couverts


def nombres_libres(texte):
    """Les nombres du texte hors code, hors liens, hors appels de cle.

    Les separateurs de colonnes markdown (`|---:|`) ne portent pas de chiffre,
    mais les en-tetes de table sont retires par prudence.
    """
    nu = re.sub(r"```.*?```|`[^`]*`|\]\([^)]*\)|\{\{.*?\}\}", " ", texte, flags=re.S)
    nu = "\n".join(l for l in nu.split("\n") if not ENTETE_TABLE.match(l))
    for motif in MOTIFS:
        nu = re.sub(motif, " ", nu)
    return [m.group().strip() for m in NOMBRE.finditer(nu)]


def rend(src, controle=True):
    couverts = zones(src)
    if controle:
        for label, _titre, texte in couverts:
            intrus = sorted({x for x in nombres_libres(texte)
                             if x not in AUTORISES})
            if intrus:
                raise ValueError(
                    f"section {label} declaree couverte : nombres tapes a la "
                    f"main, sans cle ni motif : {intrus}")
        # Un appel de cle hors zone couverte serait une provenance invisible au
        # verificateur : on refuse.
        dedans = sum(len(re.findall(r"\{\{", t)) for _, _, t in couverts)
        if dedans != len(re.findall(r"\{\{", src)):
            raise ValueError("appel de cle hors d'une zone declaree couverte")

    def val(m):
        appel = m[1]
        if appel.startswith("ECART:"):
            # Un nombre publie qui ne se re-derive PAS de sa cle. Le texte
            # publie est conserve tel quel -- on ne corrige pas en silence --
            # mais la divergence est nommee, et elle fait sortir en erreur le
            # generateur comme le verificateur. Taire l'ecart serait le
            # laundering qu'un garde-fou doit justement empecher.
            _, reste = appel.split(":", 1)
            cible, publie = reste.rsplit(":", 1)
            cle, f = cible.rsplit("|", 1)
            attendu = fr(evalue(cle), f)
            if attendu == publie:
                raise ValueError(
                    f"ecart declare sur {cle} alors que la cle redonne bien "
                    f"{publie!r} : un ECART qui n'en est pas un masquerait une "
                    f"vraie provenance derriere une exception")
            ECARTS.append((cle, f, attendu, publie))
            return publie
        if "|" not in appel:
            raise ValueError(f"appel sans format : {appel!r}")
        cle, f = appel.rsplit("|", 1)
        return fr(evalue(cle), f)

    ECARTS.clear()
    out = re.sub(r"\{\{(.+?)\}\}", val, src)
    return "\n".join(l for l in out.split("\n")
                     if not (MARQUE_DEBUT.match(l) or MARQUE_FIN.match(l)))


SRC = R / "rapport-01-source.md"
CIBLE = R / "rapport-01-benchmark.md"

src = SRC.read_text(encoding="utf-8")
out = rend(src)   # avant l'autotest : une source deja refusee ferait reussir a vide

if "--test" in sys.argv:
    # Chaque cas doit etre REFUSE. Un garde-fou qu'on n'a pas casse ne garantit
    # rien ; on le casse ici, a chaque execution.
    zone = zones(src)[0][0]
    cas = [
        ("nombre tape a la main dans une zone couverte",
         src.replace(f"<!-- @fin {zone} -->",
                     "Il reste 4 711 variants.\n" + f"<!-- @fin {zone} -->")),
        ("pourcentage tape a la main dans une zone couverte",
         src.replace(f"<!-- @fin {zone} -->",
                     "Soit 37,2 %.\n" + f"<!-- @fin {zone} -->")),
        ("appel de cle hors zone couverte",
         src + "\n{{C.n_variants_etiquetes|n}}"),
        ("cle absente",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.absente_totale|n}}\n" + f"<!-- @fin {zone} -->")),
        ("fichier absent",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{Z.quoi|n}}\n" + f"<!-- @fin {zone} -->")),
        ("format entier sur une valeur fractionnaire",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.prevalence_pathogene_globale|n}}\n"
                     + f"<!-- @fin {zone} -->")),
        ("format numerique sur une chaine",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.par_gene.APC.role|3}}\n" + f"<!-- @fin {zone} -->")),
        ("format chaine sur un nombre",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.n_variants_etiquetes|s}}\n" + f"<!-- @fin {zone} -->")),
        ("appel sans format",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.n_variants_etiquetes}}\n" + f"<!-- @fin {zone} -->")),
        ("zone jamais fermee", src.replace(f"<!-- @fin {zone} -->", "")),
        ("fin de zone sans ouverture",
         src.replace(f"<!-- @couvert {zone} :", "<!-- couvert-desactive")),
        ("ecart declare qui n'en est pas un",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{ECART:C.n_variants_etiquetes|n:2 002}}\n"
                     + f"<!-- @fin {zone} -->")),
        ("expression a litteral plutot qu'a cle",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.n_vus - 6|n}}\n" + f"<!-- @fin {zone} -->")),
        ("operateur inconnu dans une expression",
         src.replace(f"<!-- @fin {zone} -->",
                     "{{C.n_vus % C.n_genes|n}}\n" + f"<!-- @fin {zone} -->")),
    ]
    for nom, c in cas:
        try:
            rend(c)
        except (ValueError, KeyError, TypeError, IndexError):
            continue
        sys.exit(f"ECHEC : faute acceptee : {nom}")
    print(f"autotest : {len(cas)} fautes sur {len(cas)} refusees")

out = rend(src)   # les cas de test ci-dessus ont ecrase ECARTS : on le refait
CIBLE.write_text(out, encoding="utf-8", newline="\n")
couverts = zones(src)
print(f"ecrit : {len(re.findall(r'{{', src))} valeurs inserees depuis "
      f"results/*.json")
print(f"sections declarees couvertes ({len(couverts)}) : "
      + ", ".join(f"{l} ({t})" for l, t, _ in couverts))
print("le reste du rapport est recopie tel quel et N'EST PAS controle")
if ECARTS:
    print(f"\nECART(S) : {len(ECARTS)} nombre(s) publie(s) ne se re-derivent "
          f"PAS de leur cle. Le texte publie est conserve tel quel ; la "
          f"correction est une decision humaine, pas une reecriture "
          f"automatique.")
    for cle, f, attendu, publie in ECARTS:
        print(f"  publie {publie!r} ; la cle {cle} (format {f}) donne "
              f"{attendu!r}")
    raise SystemExit(2)
