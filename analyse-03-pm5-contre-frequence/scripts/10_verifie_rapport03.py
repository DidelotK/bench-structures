"""Verifie que chaque nombre du rapport 03 vient d'une CLE de results/*.json.

CE QUI A CHANGE LE 2026-12-23, ET POURQUOI
==========================================
La version precedente demandait seulement qu'un nombre du rapport se retrouve QUELQUE
PART dans results/*.json, sous une de ses mises en forme plausibles. Elle fabriquait pour
cela toutes les formes arrondies de toutes les valeurs de tous les fichiers, de zero a
quatre decimales, pourcentages compris. C'est un test d'APPARTENANCE, et il vaut bien
moins qu'il n'en a l'air : il ne dit rien de la cle, de sorte qu'un nombre juste pour une
grandeur, recopie a cote d'une autre, passe sans broncher ; et un nombre calcule a la main
passe des que ses chiffres figurent ailleurs par coincidence.

Ce n'est pas une crainte abstraite. Sur ce rapport meme, la conversion a trouve un nombre
que l'ancien controle acceptait a tort : la section 11 ecrivait « 23,20 % » la ou la cle
test_frequence.json:ex_aequo[0].part_a_la_valeur_la_plus_frequente vaut 23,22 %. L'ancien
controle le laissait passer parce qu'il acceptait aussi les formes a une decimale, et que
« 23,2 » existait. Le nombre est corrige dans le rapport, avec sa cle declaree plus bas.

Le defaut n'etait donc pas le seuil, c'etait le critere. « Ce nombre existe quelque part »
ne vaut rien quand les resultats sont denses ; ce qu'il faut exiger est « ce nombre vient
de cette cle-la ». Le mecanisme est maintenant celui de ../../scripts/provenance.py, dont
le docstring decrit les deux moities et, surtout, ce qu'elles ne garantissent pas.

Ce controle ne dit pas que le rapport dit vrai. Il dit que ses chiffres ne sont pas
inventes : il ne juge ni la grandeur designee par une phrase, ni les nombres ecrits en
toutes lettres, ni le signe (voir provenance.sans_signe).

ET CE QUI A CHANGE DEPUIS : LA CLE EST DECLAREE, PLUS CHERCHEE
=============================================================
La version du 2026-12-23 exigeait bien « ce nombre vient de cette cle », mais le manifeste
qu'elle lisait etait ecrit par `provenance.ecris_manifeste`, qui CHERCHE les cles apres
coup : chaque rendu y portait un ENSEMBLE DE CANDIDATS, et il suffisait qu'une coincidence
de chiffres tienne.

Le generateur recoit desormais le chemin de la cle et lit la valeur a travers lui. Ce
controle exige donc en plus que le manifeste porte la marque de cette forme, et que CHACUNE
des cles qu'il annonce — et non une seule — reparcourue, relue et remise en forme, redonne
le rendu. Un manifeste de l'ancienne forme est refuse plutot qu'accepte : un garde-fou qui
ne peut pas verifier doit echouer.

CE QUI N'EST PLUS HORS DE PORTEE
================================
Le tableau 11 affiche les medianes de frequence en notation scientifique (« 2e-05 »). Le
module partage n'a pas de mise en forme exponentielle, et ces valeurs etaient donc les
seules du fichier de tableaux a ne pas passer par le registre du tout. Elles passent
maintenant par la mise en forme `exp:0` de `provenance_declaree`, qui les declare a part
dans le manifeste ; `exposants_recontroles` reparcourt leur cle, relit la valeur et refait
la mise en forme avec une SECONDE implementation — exposant par logarithme decimal et
mantisse arrondie a la main, au lieu d'une f-string — exactement comme
`provenance.applique_les_deux` le fait pour les quatre autres mises en forme.

De meme, les libelles de strate (« 2 », « 5-6 », « 7+ ») etaient recopies A LA MAIN dans
CITATIONS_TEXTE ci-dessous. Le generateur declare desormais la cle de chaque chaine qu'il
reproduit, et cette liste en est deduite : le controle porte sur la cle reellement lue, et
non sur celle qu'un auteur a recopiee.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths03 import RESULTS  # noqa: E402
import provenance  # noqa: E402
import provenance_declaree  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-03-pm5-contre-frequence.md"
TABLES = RESULTS / "tables03.md"
MANIFESTE = "manifeste_nombres03.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entree sans raison
# est une porte ouverte, et cette liste est le seul endroit ou ce controle accepte un
# nombre sans provenance. Aucune n'y designe une grandeur mesuree ; les seuils qui sont
# persistes dans results/ (ceux de la phase 2) n'y figurent pas, ils sont cites par leur
# cle plus bas.
AUTORISES = {
    "09": "nom de script `09_tables03.py`, cite dans la phrase ajoutee le 2026-12-23",
    "23": "jour de la note de conversion : 2026-12-23",
    # Seuils pre-enregistres de la phase 1, fixes dans QUESTION.md avant tout calcul et
    # non persistes dans results/ : ce sont des parametres de la regle, pas des mesures.
    "1,05": "seuil pre-enregistre de H1 et H6, QUESTION.md section 9",
    "1,50": "seuil pre-enregistre de H2 et H7, QUESTION.md section 9",
    "1,20": "seuil pre-enregistre de H3, QUESTION.md section 9",
    "0,85": "seuil pre-enregistre de H4, QUESTION.md section 9",
    "0,90": "seuil pre-enregistre de H5, QUESTION.md section 9",
    "95": "« IC 95 % » : niveau de confiance, convention",
    # Numeros de section et de tableau, et renvois d'analyse. Ce ne sont pas des grandeurs.
    "1": "numero de section et de tableau",
    "2": "numero de section et de tableau",
    "3": "numero de section et de tableau",
    "4": "numero de section et de tableau",
    "5": "numero de section et de tableau",
    "6": "numero de section et de tableau",
    "7": "numero de section et de tableau",
    "8": "numero de section et de tableau",
    "9": "numero de section, et renvoi a QUESTION.md section 9",
    "10": "numero de section et de tableau, et seuil plancher de H10 (« 10 % »)",
    "11": "numero de section et de tableau",
    "12": "numero de section et de tableau",
    "13": "numero de section",
    "14": "numero de section",
    "01": "renvoi a l'analyse 01, dont le ClinVar est reutilise",
    "02": "renvoi a l'analyse 02, dont le nul B est generalise ici",
    "03": "numero de l'analyse",
    "05": "exposant de « 2e-05 » au tableau 11, et renvoi a l'analyse 05",
    # Noms de fichiers et d'etapes. Le motif d'extraction ecarte un chiffre colle a des
    # lettres, mais pas un chiffre suivi d'un souligne ou d'un point.
    "15": "nom d'etape du journal de filtrage : 15_sans_variation_id",
    "2.0": "nom de repertoire du FTP NCBI : vcf_GRCh38/archive_2.0/",
    "20261215": "version de ClinVar dans le nom de fichier clinvar_20261215.vcf.gz",
    "1000": "nom de cohorte : 1000 Genomes",
    # Dates. Une date n'est pas un resultat.
    "2026": "dates du rapport : 2026-12-19 et correction du 2026-12-22",
    "19": "date du rapport : 2026-12-19",
    "22": "date de la correction du 2026-12-22",
    # Valeur citee d'une AUTRE analyse, absente de ce results/. Declaree ici faute de cle
    # a reparcourir : le perimetre de ce controle s'arrete a results/ de l'analyse 03.
    "187049": "effectif de l'analyse 02, rappele comme ordre de grandeur (section 3)",
}

# Nombres cites par la PROSE et par aucun tableau. Chacun est declare AVEC SA CLE et
# verifie comme une entree du manifeste : on reparcourt le chemin, on relit la valeur, on
# reapplique la mise en forme et on exige de retomber sur le rendu. Declarer une cle
# fausse ne passe donc pas — c'est une declaration verifiee, pas une dispense.
CITATIONS_PROSE = {
    "58,25 %": ("test_frequence.json", ["H8_proba_A_plus_rare"], "pc:2"),
    "81,60 %": ("test_frequence.json", ["part_sans_frequence_donc_non_testee"], "pc:2"),
    "23,22 %": ("test_frequence.json",
                ["ex_aequo", "0", "part_a_la_valeur_la_plus_frequente"], "pc:2"),
    "242": ("test_frequence.json", ["ex_aequo", "0", "n_valeurs_distinctes"], "mil:0"),
    "91 301": ("test_frequence.json", ["ex_aequo", "0", "n"], "mil:0"),
    "10 000": ("nulls03.json", ["n_permutations"], "mil:0"),
    "25": ("nulls03.json", ["W_local"], "mil:0"),
    # Les seuils de la phase 2, eux, SONT persistes : ils sont cites par leur cle et non
    # declares en constantes. Le rapport les ecrit sous deux formes, en fraction dans les
    # tableaux de verdict et en pourcentage dans la prose de la section 11.
    "0,10": ("test_frequence.json", ["seuils", "H10"], "n:2"),
    "0,50": ("test_frequence.json", ["seuils", "H9"], "n:2"),
    "0,60": ("test_frequence.json", ["seuils", "H8"], "n:2"),
    "50 %": ("test_frequence.json", ["seuils", "H9"], "pc:0"),
    "60 %": ("test_frequence.json", ["seuils", "H8"], "pc:0"),
    # « 2,3 millions de variants » : un ordre de grandeur arrondi a la main, donc derive
    # d'un effectif persiste sans l'etre lui-meme. 09_tables03.py le persiste desormais,
    # pour qu'il soit recalcule depuis le recensement plutot qu'accepte sur parole.
    "2,3": ("derives_rapport03.json", ["n_variants_tier1_en_millions"], "n:1"),
}

# Le manifeste doit etre de la forme DECLAREE : marque presente, et chacune des cles
# annoncees reproduit son rendu. Un manifeste de l'ancienne forme, a cles cherchees, est
# REFUSE : ses cles sont des candidats, pas la source lue, et l'accepter reviendrait a ne
# rien verifier de plus qu'avant tout en affichant le contraire.
provenance_declaree.exige_provenance_declaree(RESULTS, MANIFESTE)

# Nombres qui vivent dans une CHAINE de results/ et sous aucune cle numerique : les
# libelles de strate de profondeur, qui sont des bornes (« 5-6 », « 7+ ») et non des
# nombres, et le motif d'exclusion de la strate ecartee. Verifies par inclusion dans la
# chaine a la cle declaree. La liste n'est plus tenue a la main : elle vient du manifeste,
# donc des cles que le generateur a reellement lues.
CITATIONS_TEXTE = provenance_declaree.chaines_declarees(RESULTS, MANIFESTE)

surs = provenance.rendus_recontroles(RESULTS, TABLES, MANIFESTE)
surs |= provenance.citations_recontrolees(RESULTS, CITATIONS_PROSE)
surs |= provenance.citations_texte_recontrolees(RESULTS, CITATIONS_TEXTE)
# Les medianes de frequence en notation scientifique, recontrolees par une seconde
# implementation de la mise en forme exponentielle.
surs |= provenance_declaree.exposants_recontroles(RESULTS, MANIFESTE)

# ICI SE TROUVAIT UN GARDE-FOU QUI NE GARDAIT RIEN, et il faut le dire plutot que de
# l'effacer en silence. La ligne etait :
#
#     surs |= {provenance.sans_signe(r[:-1]) for r in surs if r.endswith("%")}
#
# Son commentaire expliquait qu'un pourcentage porte son unite dans son rendu (« 42,89 % »)
# alors que l'extracteur de nombres du rapport ne lit que « 42,89 », et qu'il fallait donc
# ajouter la forme sans unite. C'est exact comme constat, mais la ligne etait SANS EFFET :
# les trois fonctions qui alimentent `surs` y mettent toutes `provenance.sans_signe(rendu)`,
# et `sans_signe` retire deja le signe pour cent. Aucun element de `surs` ne se termine donc
# jamais par « % », et l'ensemble construit etait toujours vide.
#
# Le besoin, lui, est reel et il est bien couvert — par `sans_signe` en amont, dans
# provenance.py, dont la docstring le documente. La ligne etait une seconde couche inerte
# par-dessus une premiere qui marche. Elle est retiree : une ligne qui a l'air d'un controle
# sans en etre un coute plus cher qu'elle ne rapporte, parce qu'on croit le controle fait.

sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
