"""Verifie que chaque nombre du rapport 06 vient d'une CLE de results/*.json.

CE QUI A CHANGE LE 2026-12-23, ET POURQUOI
==========================================
La version precedente demandait seulement qu'un nombre du rapport se retrouve QUELQUE PART
dans results/*.json, sous une de ses mises en forme plausibles : elle fabriquait pour cela
toutes les formes arrondies de toutes les valeurs de tous les fichiers. C'est un test
d'APPARTENANCE, et il vaut bien moins qu'il n'en a l'air. Il ne dit rien de la cle, de
sorte qu'un nombre juste pour une grandeur, recopie a cote d'une autre, passe sans
broncher ; et un nombre calcule a la main dans une f-string passe des que ses chiffres
figurent ailleurs par coincidence. Sur ce rapport-ci le defaut etait visible dans le
generateur lui-meme : les chiffres du diagnostic d'isoforme y avaient ete ecrits EN DUR, et
ce controle n'y voyait rien, puisque les memes valeurs existaient bien dans
diagnostic_isoforme.json.

Le defaut n'etait pas le seuil, c'etait le critere. Ce qu'il faut exiger est « ce nombre
vient de cette cle-la ». Le mecanisme est maintenant celui de ../../scripts/provenance.py,
dont le docstring decrit les deux moities et, surtout, ce qu'elles ne garantissent pas.

Ce controle ne dit pas que le rapport dit vrai. Il dit que ses chiffres ne sont pas
inventes. Les defauts que ce rapport nomme lui-meme — un libelle de predicteur qui designe
la mauvaise grandeur, un plancher de variance non declare, des variances par gene non
persistees — restent hors de sa portee, et aucune de ses sorties ne doit etre lue comme un
quitus sur ces points.

CE QUE CE CONTROLE N'EXAMINE PLUS, ET IL FAUT LE SAVOIR
=======================================================
L'ancienne version retirait du rapport les blocs de code et les extraits entre accents
graves avant d'extraire les nombres. provenance.nombres_du_rapport() ne le fait pas : les
numeros de ligne et les noms de scripts arrivent donc jusqu'ici, et sont declares plus bas
avec leur raison. C'est plus bavard, mais chaque entree est visible et motivee, au lieu
d'etre effacee en silence par une expression reguliere.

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

CE QUI PASSAIT PAR COINCIDENCE, ET CE QU'IL EN RESTE
====================================================
Le module rattache un nombre a une cle, jamais a la phrase qui l'entoure. Trois petits
entiers du rapport etaient acceptes parce qu'une cle sans rapport portait la meme valeur.
La conversion en a regle deux, non pas en les verifiant, mais en les faisant DECLARER par
le generateur comme constantes motivees — ce qu'ils sont :

  - « le rapport 01 ne disposait que de **6** genes evaluables » passait parce que le panel
    retrouve ici en compte 6. Les deux comptes coincident, mais le second ne demontre pas
    le premier. Le « 6 » est desormais une constante declaree du generateur, avec ce motif ;
  - les libelles « α = 1 » et « α = 10 » du tableau 3 passaient par le numero de section 1
    et par la profondeur >= 10. Le seul alpha persiste est celui qui a ete retenu
    (`null_variantes.alpha`), et le generateur le lit maintenant a cette cle ; les deux
    autres sont declares comme la grille essayee, que 03_evaluate06.py n'ecrit nulle part.

Le troisieme reste entier et ne peut pas etre regle ici : « l'analyse 05 ne porte que sur
13 genes » passe parce que 13 est aussi le nombre de genes ecartes de Q a la profondeur
>= 10. Ce n'est pas la meme grandeur, et le nombre est dans la PROSE du rapport, pas dans un
tableau : rien dans ce results/ ne porte le perimetre de l'analyse 05. Il est declare en
constante plus bas, ce qui ne le verifie pas mais evite qu'on le prenne pour verifie.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths06 import RESULTS  # noqa: E402
import provenance  # noqa: E402
import provenance_declaree  # noqa: E402

RACINE = Path(__file__).resolve().parent.parent
RAPPORT = RACINE / "rapport-06-clinvar-complet.md"
TABLES = RESULTS / "tables06.md"
MANIFESTE = "manifeste_nombres06.json"

# Constantes qui ne sont PAS des mesures. Chacune porte sa raison : une entree sans raison
# est une porte ouverte, et cette liste est le seul endroit ou ce controle accepte un
# nombre sans provenance. Aucune n'y designe une grandeur mesuree par cette analyse.
AUTORISES = {
    # Seuils et parametres poses AVANT le calcul, dans le pre-enregistrement ou repris
    # d'un rapport anterieur. Ce sont des regles de decision, pas des resultats.
    "0,01": "seuil de la p-valeur de H2, QUESTION-06.md",
    "0,15": "seuil d'etendue du rapport 01, rappele pour dire que rien ne le calibrait",
    "95": "« IC 95 % » : niveau de confiance, convention",
    "1,0": "« AUROC 1,0 » : la separation parfaite, valeur de reference du critere qui "
           "ecarte un gene de Q, et non une AUROC mesuree",
    "300": "l'essai a echelle reduite sur 300 genes, declare dans QUESTION-06.md",
    "6": "nombre de genes evaluables du rapport 01, perimetre exterieur a cette analyse ; "
         "le generateur le declare avec le meme motif. Passait avant par coincidence, le "
         "panel retrouve ici en comptant 6 aussi",
    "13": "perimetre de l'analyse 05 (13 genes), cite en prose. Aucun fichier de ce "
          "results/ ne le porte ; il passait avant par coincidence, 13 etant aussi le "
          "nombre de genes ecartes de Q a la profondeur >= 10 — deux grandeurs sans "
          "rapport. Declare, donc, et non verifie",
    "14": "les 14 genes du panel du rapport 01, perimetre de reference exterieur a cette "
          "analyse",
    # Numeros de section et renvois d'une analyse a l'autre. Ce ne sont pas des grandeurs.
    "1": "numero de section, et enumerateur « (1) » des listes du rapport",
    "3": "numero de section, et enumerateur « (3) »",
    "4": "numero de section",
    "7": "numero de section, et renvoi a l'analyse 07",
    "8": "numero de section, et renvoi a la section 8bis du rapport 01",
    "9": "numero de section",
    "01": "renvoi au rapport 01, et renvoi de ligne `01_census03.py:142`",
    "06": "numero de l'analyse, QUESTION-06.md, et nom de fichier scripts/06_ic_h3.py",
    # Noms de scripts et renvois a des lignes de code. Le motif d'extraction ecarte un
    # chiffre colle a une lettre, mais « 00_diagnostic_isoforme.py » porte un chiffre
    # suivi d'un souligne, qui n'en est pas une.
    "00": "nom de fichier : scripts/00_diagnostic_isoforme.py",
    "02": "nom de fichier : scripts/02_score06.py",
    "03": "nom de fichier : scripts/03_evaluate06.py, et renvoi a l'analyse 03",
    "04": "nom de fichier : scripts/04_tables06.py",
    "05": "nom de fichier : scripts/05_verifie_rapport06.py, et renvoi a l'analyse 05",
    "07": "renvoi a l'analyse 07, dont les hypotheses comptent dans la note de "
          "multiplicite",
    "142": "renvoi a une ligne de code : `01_census03.py:142`",
    # Date du passage au controle de provenance, citee par la section 10 du rapport.
    "2026": "date du 2026-12-23, section 10",
    "12": "date du 2026-12-23, section 10",
    "23": "date du 2026-12-23, section 10",
}

# Nombres que la PROSE cite hors tableau. Ils ne passent pas par le registre du
# generateur, donc ils nomment leur cle ici, et citations_recontrolees la reparcourt,
# relit la valeur et reapplique la mise en forme : c'est une declaration verifiee, pas une
# dispense. Declarer une cle fausse echoue.
CITATIONS_PROSE = {
    # Section 4 : « de 0,6914 a 0,9996 chez les 49 genes les mieux pourvus ».
    "0,6914": ("evaluation06_esm2_t33_650M_UR50D.json", ["H2", "20", "min"], "n:4"),
    "0,9996": ("evaluation06_esm2_t33_650M_UR50D.json", ["H2", "20", "max"], "n:4"),
    # Section 3 : « groupe par gene, 10 000 tirages ».
    "10 000": ("evaluation06_esm2_t33_650M_UR50D.json", ["n_bootstrap"], "mil:0"),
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
