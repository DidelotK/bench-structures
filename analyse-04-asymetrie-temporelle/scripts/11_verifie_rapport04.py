"""Verifie que chaque nombre du rapport 04 vient d'une CLE de results/*.json.

CE QUI A CHANGE LE 2026-12-23, ET POURQUOI
==========================================
La version precedente demandait seulement qu'un nombre du rapport se retrouve QUELQUE
PART dans results/*.json, sous une de ses mises en forme plausibles : elle fabriquait pour
cela toutes les formes arrondies de toutes les valeurs de tous les fichiers. C'est un test
d'APPARTENANCE, et il vaut bien moins qu'il n'en a l'air. Il ne dit rien de la cle, de
sorte qu'un nombre juste pour une grandeur, recopie a cote d'une autre, passe sans
broncher ; et un nombre calcule a la main passe des que ses chiffres figurent ailleurs par
coincidence. Sur cette analyse-ci le defaut etait visible a l'oeil nu : la liste des
constantes autorisees comptait une trentaine de valeurs a trois ou quatre decimales,
recopiees des rapports 01 a 03, sans qu'aucune ne porte de raison — et chacune elargissait
l'ensemble accepte d'autant.

Le defaut n'etait pas le seuil du controle negatif, c'etait le critere. Ce qu'il faut
exiger n'est pas « ce nombre existe quelque part » mais « ce nombre vient de cette
cle-la ». Le mecanisme est desormais celui de ../../scripts/provenance.py, dont le
docstring decrit les deux moities et, surtout, ce qu'elles ne garantissent pas.

Ce controle ne dit pas que le rapport dit vrai. Il dit que ses chiffres ne sont pas
inventes. Il ne voit ni les erreurs de signe, ni une phrase qui compte mal des chiffres
pourtant exacts, ni une cle juste citee au mauvais endroit.

ET CE QUI A CHANGE DEPUIS : LA CLE EST DECLAREE, PLUS CHERCHEE
=============================================================
La version du 2026-12-23 exigeait bien « ce nombre vient de cette cle », mais le manifeste
qu'elle lisait etait ecrit par `provenance.ecris_manifeste`, qui CHERCHE les cles apres
coup : chaque rendu y portait un ENSEMBLE DE CANDIDATS, et il suffisait qu'une coincidence
de chiffres tienne. `provenance.py` le declare lui-meme, et la relecture adverse aussi. Sur
cette analyse-ci la coincidence etait facile : onze instantanes annuels y portent chacun les
memes grandeurs, et des dizaines de comptes y partagent leurs ordres de grandeur.

Le generateur recoit desormais le chemin de la cle et lit la valeur a travers lui. Ce
controle exige donc en plus que le manifeste porte la marque de cette forme, et que CHACUNE
des cles qu'il annonce — et non une seule — reparcourue, relue et remise en forme, redonne
le rendu. Un manifeste de l'ancienne forme est refuse plutot qu'accepte : un garde-fou qui
ne peut pas verifier doit echouer.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths04 import RESULTS  # noqa: E402
import provenance  # noqa: E402
import provenance_declaree  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-04-asymetrie-temporelle.md"
TABLES = RESULTS / "tables04.md"
MANIFESTE = "manifeste_nombres04.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entree sans raison
# est une porte ouverte, et cette liste est le seul endroit ou ce controle accepte un
# nombre sans provenance. Les seuils pre-enregistres (1,50 / 1,00 / 1,25 / 0,02) n'y
# figurent plus : ils sont lus par le generateur dans les fichiers qui les ont figes, donc
# verifies comme tout le reste.
AUTORISES = {
    "23": "jour de la note de conversion : 2026-12-23",
    # Numeros de section du rapport, de 1 a 13. Ce ne sont pas des grandeurs.
    "1": "numero de section ; aussi « >= 1 etoile », « T-1 », « T+1 » et « sous 1 »",
    "4": "numero de section",
    "5": "numero de section ; aussi « environ 5 % de precision », prix de l'echantillonnage "
         "des temoins a 20 par cas, declare dans QUESTION.md avant tout calcul",
    "6": "numero de section",
    "7": "numero de section",
    "8": "numero de section",
    "9": "numero de section",
    "10": "numero de section et de tableau",
    "11": "numero de section et de tableau ; aussi scripts/11_verifie_rapport04.py",
    "12": "numero de section ; aussi le mois des instantanes (2016-12 a 2026-12) et la date "
          "des notes de correction du 2026-12-22",
    "15": "jour du fichier hebdomadaire de l'analyse 03 (2026-12-15), et mai 2015",
    # Renvois et noms de fichiers. Le motif d'extraction ecarte deja un chiffre colle a des
    # lettres, mais « analyse 03 » et « rapport-04-... » portent un chiffre isole.
    "03": "renvoi a l'analyse 03, dont le confondant de contrainte est repris ici",
    "04": "numero de l'analyse, et nom de scripts/..._04.py",
    # Les annees sont des etiquettes d'instantane, pas des grandeurs : le generateur les
    # laisse en texte, parce que la convention de milliers du depot en ferait « 2 016 ».
    "2014": "annee absente sous le nom attendu (section 12)",
    "2015": "annee exclue pour schema different, et mai 2015 (recommandations ACMG/AMP)",
    "2016": "etiquette d'instantane annuel, et borne basse de la plage primaire",
    "2017": "etiquette d'instantane annuel",
    "2018": "etiquette d'instantane annuel",
    "2019": "etiquette d'instantane annuel",
    "2020": "etiquette d'instantane annuel",
    "2021": "etiquette d'instantane annuel",
    "2022": "etiquette d'instantane annuel",
    "2023": "etiquette d'instantane annuel, et borne de la plage de repli",
    "2024": "etiquette d'instantane annuel, et annee de la scission germinal / somatique",
    "2025": "etiquette d'instantane annuel",
    "2026": "etiquette d'instantane annuel, et borne haute de la plage primaire",
    # Conventions.
    "95": "« IC 95 % » : niveau de confiance, convention",
    "75": "seuil du controle negatif de ce script, convention du depot",
    # Le seul nombre du rapport qui vienne d'une AUTRE analyse.
    "2277937": "comptage de l'analyse 03 (fichier hebdomadaire du 2026-12-15), cite au "
               "paragraphe « controle de coherence » de la section 2 ; il ne se trouve dans "
               "aucun results/ de l'analyse 04, et n'a pas a s'y trouver",
}

# Nombres de PROSE, hors tableau, dont la cle est declaree ici et verifiee comme une entree
# de manifeste. Les deux valeurs de la regle d'exclusion litterale / symetrique sont
# publiees par les notes de correction du 2026-12-22 et par le tableau 10 du rapport, que
# le generateur ne produit pas : le tableau genere n'a qu'une ligne par temoin.
CITATIONS_PROSE = {
    "216,316": ("contrainte.json", ["H1_regle_symetrique"], "n:3"),
    "0,318": ("contrainte.json", ["H6_regle_litterale_contaminee"], "n:3"),
}

# Le manifeste doit etre de la forme DECLAREE : marque presente, et chacune des cles
# annoncees reproduit son rendu. Un manifeste de l'ancienne forme, a cles cherchees, est
# REFUSE : ses cles sont des candidats, pas la source lue, et l'accepter reviendrait a ne
# rien verifier de plus qu'avant tout en affichant le contraire.
provenance_declaree.exige_provenance_declaree(RESULTS, MANIFESTE)

surs = provenance.rendus_recontroles(RESULTS, TABLES, MANIFESTE)
surs |= provenance.citations_recontrolees(RESULTS, CITATIONS_PROSE)
# Nombres qui vivent dans une CHAINE de results/ plutot que sous une cle numerique : ici la
# plage primaire, « 2016-2026 ». Le generateur declare la cle qu'il a lue ; elle est
# reparcourue, et la chaine doit contenir le nombre.
surs |= provenance.citations_texte_recontrolees(
    RESULTS, provenance_declaree.chaines_declarees(RESULTS, MANIFESTE))
surs |= provenance_declaree.exposants_recontroles(RESULTS, MANIFESTE)

sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
