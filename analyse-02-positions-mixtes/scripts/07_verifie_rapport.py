"""Verifie que chaque nombre du rapport 02 vient d'une CLE de results/*.json.

CE QUI A CHANGE LE 2026-12-23, ET POURQUOI
==========================================
La version precedente demandait seulement qu'un nombre du rapport se retrouve QUELQUE
PART dans results/*.json, sous une de ses mises en forme plausibles : elle fabriquait pour
cela toutes les formes arrondies de toutes les valeurs de tous les fichiers. C'est un test
d'APPARTENANCE, et il vaut bien moins qu'il n'en a l'air. Il ne dit rien de la cle, de
sorte qu'un nombre juste pour une grandeur, recopie a cote d'une autre, passe sans
broncher ; et un nombre calcule a la main passe des que ses chiffres figurent ailleurs par
coincidence. Sur cette analyse-ci le risque etait particulierement eleve : les resultats
comptent des centaines de milliers de valeurs, et les rapports obs/att des trois niveaux
de preuve a sept echelles de fenetre couvrent densement l'intervalle entre zero et un.

Le defaut n'etait pas le seuil du controle negatif, c'etait le critere. Ce qu'il faut
exiger est « ce nombre vient de cette cle-la ». Le mecanisme est maintenant celui de
../../scripts/provenance.py, dont le docstring decrit les deux moities et, surtout, ce
qu'elles ne garantissent pas.

Ce controle ne dit pas que le rapport dit vrai. Il dit que ses chiffres ne sont pas
inventes. Il ne verifie pas que la cle rattachee est la BONNE pour la phrase qui
l'entoure : un rendu du manifeste reste utilisable ailleurs dans le rapport sans que rien
ne s'en apercoive.

ET CE QUI A CHANGE DEPUIS : LA CLE EST DECLAREE, PLUS CHERCHEE
=============================================================
La version du 2026-12-23 exigeait bien « ce nombre vient de cette cle », mais le manifeste
qu'elle lisait etait ecrit par `provenance.ecris_manifeste`, qui CHERCHE les cles apres
coup : chaque rendu y portait un ENSEMBLE DE CANDIDATS, et il suffisait qu'une coincidence
de chiffres tienne. `provenance.py` le declare lui-meme, et la relecture adverse aussi.
C'est sur cette analyse que la faiblesse comptait le plus : sept echelles de fenetre fois
trois niveaux de preuve produisent des dizaines de rapports obs/att a trois decimales, qui
couvrent densement l'intervalle entre zero et un ; trouver une cle qui reproduit un rendu
quelconque n'y demandait presque rien.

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
from paths02 import RESULTS  # noqa: E402
import provenance  # noqa: E402
import provenance_declaree  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-02-positions-mixtes.md"
TABLES = RESULTS / "tables.md"
MANIFESTE = "manifeste_nombres02.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entree sans raison
# est une porte ouverte, et cette liste est le seul endroit ou ce controle accepte un
# nombre sans provenance. Aucune n'y designe une grandeur mesuree.
AUTORISES = {
    "06": "nom de script `06_tables.py`, cite dans la phrase ajoutee le 2026-12-23",
    "23": "jour de la note de conversion : 2026-12-23",
    # Seuils pre-enregistres de H1 a H5 et criteres de l'amendement du nul C. Ils sont
    # ecrits dans QUESTION.md, commite avant le premier comptage : ce sont des
    # engagements de texte, pas des resultats, et aucun fichier de results/ ne les porte.
    "0,90": "seuil pre-enregistre de H1 (ratio obs/att), QUESTION.md",
    "0,80": "seuil pre-enregistre de H2, et critere « segregation regionale » de la "
            "section 8 de QUESTION.md",
    "0,01": "seuil pre-enregistre de H3 (p), QUESTION.md",
    "0,50": "seuil pre-enregistre de H4 (Spearman), et critere « deficit local au "
            "residu » de la section 8 de QUESTION.md",
    "2,0": "borne haute du seuil pre-enregistre de H5, QUESTION.md",
    "0,5": "borne basse du seuil pre-enregistre de H5, QUESTION.md",
    # Numeros de section du rapport. Ce ne sont pas des grandeurs.
    "4": "numero de section, et « de 0 a 4 etoiles » : l'echelle de ClinVar",
    "7": "numero de section",
    "9": "numero de section",
    "11": "numero de section",
    "2.1": "numero de sous-section",
    # Renvois et noms de fichiers. Le motif d'extraction ecarte deja un chiffre colle a
    # des lettres, mais « scripts/07_verifie_rapport.py » porte un chiffre suivi d'un
    # souligne, qui n'est pas une lettre.
    "01": "renvoi a l'analyse 01 et au rapport 01",
    "02": "numero de l'analyse, et nom du rapport",
    "07": "nom de fichier : scripts/07_verifie_rapport.py",
    # Date du rapport.
    "2026": "date du rapport : 2026-12-19",
    "19": "date du rapport : 2026-12-19, et « 19 substitutions » possibles a une "
          "position : 20 acides amines moins le sauvage, arithmetique du code genetique",
    # Duree d'execution annoncee dans « Reproduire ». Mesuree a la montre, pas par le
    # pipeline ; aucun fichier de results/ ne la porte.
    "20": "« environ 20 minutes » d'execution, ordre de grandeur du bloc « Reproduire »",
}

# Nombres que la PROSE cite hors tableau. Ils ne sont pas enregistres par le generateur,
# donc leur cle est declaree ici — et VERIFIEE : citations_recontrolees reparcourt le
# chemin, relit la valeur, reapplique la mise en forme et exige de retomber sur le rendu.
# Declarer une cle fausse echoue donc ; c'est une declaration verifiee, pas une dispense.
CITATIONS_PROSE = {
    # Section 3, nul A.
    "0,06 %": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_A",
                              "ecart_relatif_formule_vs_simulation"], "pc:2"),
    "60 724,6": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_A",
                                "attendu_positions_etiquetees"], "n:1"),
    # Section 4, nul B : perimetre, dispersion, etendue des permutations.
    "797": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_B",
                           "n_genes_pouvant_produire_une_mixte"], "n:0"),
    "22,5": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_B",
                            "ecart_type"], "n:1"),
    "1 042": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_B",
                             "intervalle_95_simulation", "0"], "n:0"),
    "1 132": ("nulls.json", ["tiers", "tier2_au_moins_2_etoiles", "nul_B",
                             "intervalle_95_simulation", "1"], "n:0"),
    "10 000": ("nulls.json", ["n_tirages"], "n:0"),
    # Section 1 : BRCA2 pris en exemple de proteine longue faiblement echantillonnee.
    "315": ("panel_analyse01.json", ["par_gene", "BRCA2", "n_variants"], "n:0"),
    # Section 2 : part des lignes ecartees des la premiere etape du filtrage.
    "50,4 %": ("derives_tables.json",
               ["fraction_lignes_assemblage_non_GRCh38"], "pc:1"),
    # Section 9 : fraction de positions mixtes du panel de l'analyse 01.
    "0,842 %": ("panel_analyse01.json", ["fraction_positions_mixtes"], "pc:3"),
    # Section 10 : isoformes.
    "58": ("provenance.json", ["proteome",
                               "n_symboles_avec_plusieurs_accessions"], "n:0"),
}

# Le manifeste doit etre de la forme DECLAREE : marque presente, et chacune des cles
# annoncees reproduit son rendu. Un manifeste de l'ancienne forme, a cles cherchees, est
# REFUSE : ses cles sont des candidats, pas la source lue, et l'accepter reviendrait a ne
# rien verifier de plus qu'avant tout en affichant le contraire.
provenance_declaree.exige_provenance_declaree(RESULTS, MANIFESTE)

surs = provenance.rendus_recontroles(RESULTS, TABLES, MANIFESTE)
surs |= provenance.citations_recontrolees(RESULTS, CITATIONS_PROSE)
surs |= provenance.citations_texte_recontrolees(
    RESULTS, provenance_declaree.chaines_declarees(RESULTS, MANIFESTE))
surs |= provenance_declaree.exposants_recontroles(RESULTS, MANIFESTE)

sys.exit(provenance.controle(RAPPORT, surs, AUTORISES))
