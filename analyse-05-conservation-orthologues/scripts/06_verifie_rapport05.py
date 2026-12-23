"""Verifie que chaque nombre du rapport 05 vient d'une CLE de results/*.json.

CE QUI A CHANGE LE 2026-12-23, ET POURQUOI
==========================================
La version precedente demandait seulement qu'un nombre du rapport se retrouve QUELQUE
PART dans results/*.json, sous une de ses mises en forme plausibles. Elle fabriquait pour
cela toutes les formes arrondies de toutes les valeurs de tous les fichiers. C'est un test
d'appartenance, et il vaut bien moins qu'il n'en a l'air : il ne dit rien de la cle, de
sorte qu'un nombre juste pour une grandeur, recopie a cote d'une autre, passe sans
broncher ; et un nombre calcule a la main passe des que ses chiffres figurent ailleurs par
coincidence. Verifie sur un cas reel le 2026-12-22 : d'une note de correction contenant
quatre facteurs calcules a la main, ce controle n'en avait refuse qu'UN.

Le defaut n'etait pas le seuil, c'etait le critere. « Ce nombre existe quelque part » ne
vaut rien quand les resultats sont denses ; ce qu'il faut exiger est « ce nombre vient de
cette cle-la ». Le mecanisme est maintenant celui de ../../scripts/provenance.py, dont le
docstring decrit les deux moities et, surtout, ce qu'elles ne garantissent pas.

Ce controle ne dit pas que le rapport dit vrai. Il dit que ses chiffres ne sont pas
inventes. Les defauts trouves par la relecture adverse du 2026-12-22 — une phrase qui
compte mal des chiffres pourtant exacts, un sous-ensemble de tableau sans regle ecrite —
restent hors de sa portee, et c'est pourquoi le depot porte aussi un fichier de constats.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths05 import RESULTS  # noqa: E402
import provenance  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-05-conservation-orthologues.md"
TABLES = RESULTS / "tables05.md"
MANIFESTE = "manifeste_nombres05.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entree sans raison
# est une porte ouverte, et la liste est le seul endroit ou ce controle accepte un nombre
# sans provenance. Elle est volontairement courte — dix-sept entrees pour un rapport de
# plus de deux cents nombres — et aucune ne designe une grandeur mesuree.
AUTORISES = {
    "0,15": "seuil de H2 du rapport 01, rappele pour expliquer sa non-calibration",
    "30": "« trente ans », tournure de texte",
    "21": "« 21e caractere », tournure de texte",
    "95": "« IC 95 % » : niveau de confiance, convention",
    "493": "l'incident CDH1, declare dans QUESTION-05.md paragraphe 2",
    "882": "l'incident CDH1, declare dans QUESTION-05.md paragraphe 2",
    "13": "« de 12 a 13 genes » : le perimetre avant et apres l'incident CDH1",
    # Numeros de section, de tableau et d'analyse. Ce ne sont pas des grandeurs.
    "1": "numero de section et de tableau",
    "2": "numero de section et de tableau",
    "3": "numero de section, et renvoi a l'analyse 03",
    "4": "numero de section et de tableau",
    "5": "numero de section et de tableau",
    "6": "numero de section",
    "7": "numero de section",
    "8": "renvoi a la section 8bis",
    "01": "renvoi au rapport 01",
    "03": "renvoi a l'analyse 03, dont la discipline sur H8 et H9 est reprise ici",
    "05": "numero de l'analyse",
    # Noms de fichiers du bloc « Reproduire ». Le motif d'extraction ecarte deja un
    # chiffre colle a des lettres, mais « scripts/00_marge.py » porte un chiffre suivi
    # d'un souligne, qui n'est pas une lettre.
    "00": "nom de fichier : scripts/00_marge.py",
    "02": "nom de fichier : scripts/02_conservation.py",
    "04": "nom de fichier : scripts/04_redondance.py",
    "06": "nom de fichier : scripts/06_verifie_rapport05.py",
    # Date des notes de correction ajoutees apres la relecture adverse.
    "2026": "date des notes de correction du 2026-12-22",
    "12": "date des notes de correction du 2026-12-22",
    "22": "date des notes de correction du 2026-12-22",
}

# Nombres qui vivent dans une CHAINE de results/, et non sous une cle numerique : ici le
# motif d'exclusion de KRAS, qui est une phrase. Verifies par inclusion dans la chaine a
# la cle declaree. « 188 » passait jusqu'ici par coincidence, en tombant sur une mediane
# d'especes sans aucun rapport — c'est precisement ce que le test d'appartenance laissait
# passer, et c'est corrige.
CITATIONS_TEXTE = {
    "188": ("construction_conservation.json", ["genes_exclus", "KRAS"]),
    "189": ("construction_conservation.json", ["genes_exclus", "KRAS"]),
}

surs = provenance.rendus_recontroles(RESULTS, TABLES, MANIFESTE)
surs |= provenance.citations_texte_recontrolees(RESULTS, CITATIONS_TEXTE)
sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
