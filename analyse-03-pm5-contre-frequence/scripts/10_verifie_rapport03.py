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

CE QUI RESTE HORS DE PORTEE, PROPRE A CETTE ANALYSE
===================================================
Le tableau 11 affiche les medianes de frequence en notation scientifique (« 2e-05 »). Le
module partage n'a pas de mise en forme exponentielle, et ces quatre valeurs sont donc les
seules du fichier de tableaux a ne pas passer par le registre. L'extracteur de nombres n'en
lit de toute facon que l'exposant (« 05 »), declare plus bas ; la grandeur elle-meme n'est
ni publiee ailleurs dans le rapport ni verifiee ici.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths03 import RESULTS  # noqa: E402
import provenance  # noqa: E402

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

# Nombres qui vivent dans une CHAINE de results/ et sous aucune cle numerique : les
# libelles de strate de profondeur, qui sont des bornes (« 5-6 », « 7+ ») et non des
# nombres. Verifies par inclusion dans la chaine a la cle declaree.
CITATIONS_TEXTE = {
    "5": ("test_frequence.json", ["par_strate", "3", "profondeur"]),
    "6": ("test_frequence.json", ["par_strate", "3", "profondeur"]),
    "7": ("test_frequence.json", ["strates_exclues", "0", "profondeur"]),
}

surs = provenance.rendus_recontroles(RESULTS, TABLES, MANIFESTE)
surs |= provenance.citations_recontrolees(RESULTS, CITATIONS_PROSE)
surs |= provenance.citations_texte_recontrolees(RESULTS, CITATIONS_TEXTE)

# Un pourcentage porte son unite dans son rendu (« 42,89 % »), alors que l'extracteur de
# nombres du rapport, lui, ne lit que « 42,89 » : le signe pour cent est separe par une
# espace et tombe hors du jeton. Sans cette ligne, aucun des quatre-vingts pourcentages de
# ce rapport ne pourrait se rattacher a sa cle, et il faudrait tous les declarer en
# constantes — c'est-a-dire renoncer a les verifier. On ajoute donc la forme sans unite de
# chaque rendu deja RECONTROLE : ce sont les memes chiffres, deja reproduits depuis leur
# cle, et non un elargissement de l'ensemble accepte a des valeurs non verifiees.
surs |= {provenance.sans_signe(r[:-1]) for r in surs if r.endswith("%")}

sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
