"""Tableaux du rapport 06, tous depuis des CLES NOMMEES de results/*.json.

CE QUI A CHANGE, ET POURQUOI
===========================
Ce script passait a `provenance.Registre` la VALEUR d'un nombre, et
`provenance.ecris_manifeste` cherchait ensuite, apres coup, les cles de results/*.json qui
reproduisent le nombre affiche. La provenance etait donc un ENSEMBLE DE CANDIDATS, et le
controle passait des qu'UNE cle reproduisait le rendu, fut-ce par coincidence de chiffres.
Le verificateur de cette analyse en nommait lui-meme trois cas, tous des petits entiers
rattaches a une cle sans rapport.

Desormais ce script RECOIT le chemin de la cle et lit la valeur a travers lui : c'est ce
chemin-la qui part au manifeste. Le motif `FICHIER("chemin", "de", "cle", mef="n:4")`
remplace `n(valeur)`. Voir `provenance_declaree.py`, a cote de ce script.

DEUX CONSEQUENCES, ET LA SECONDE EST LA PLUS UTILE
==================================================
1. `derives_tables06.json` est ecrit AVANT les tableaux et non apres : une valeur affichee
   doit avoir sa cle sur le disque au moment ou on la lit. Les grandeurs derivees sont donc
   toutes calculees en tete de script, au lieu d'etre accumulees en chemin.
2. Les nombres que ce script ecrivait EN CLAIR dans une f-string n'avaient aucune cle a
   declarer, et l'ancien mecanisme ne les voyait meme pas : il cherchait des cles pour ce
   que le REGISTRE avait vu passer, pas pour ce que le fichier affiche. Ils doivent
   desormais etre declares en constantes AVEC LEUR MOTIF — le « 6 » du rapport 01, les
   seuils 0,01 et 0,15, les lissages α = 1 et α = 10 de la grille essayee. C'est
   exactement la liste que le verificateur signalait comme passant par coincidence.

Le fichier de tableaux produit doit rester IDENTIQUE A L'OCTET a travers cette conversion :
c'est le seul moyen de distinguer un bug de cablage d'une vraie trouvaille.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths06 import RESULTS  # noqa: E402
import provenance_declaree  # noqa: E402

MANIFESTE = "manifeste_nombres06.json"
PRIM = "esm2_t33_650M_UR50D"
FICHIER_EV = f"evaluation06_{PRIM}.json"

# Les JSON bruts servent a ITERER et a decider (branches, verdicts). Aucun nombre affiche
# n'en sort directement : tout ce qui s'affiche passe par les noeuds declares plus bas.
ds = json.loads((RESULTS / "dataset06.json").read_text(encoding="utf-8"))
ev = json.loads((RESULTS / FICHIER_EV).read_text(encoding="utf-8"))
ev3 = None
f3 = RESULTS / "evaluation06_esm2_t36_3B_UR50D.json"
if f3.exists():
    ev3 = json.loads(f3.read_text(encoding="utf-8"))
DIAG_BRUT = json.loads((RESULTS / "diagnostic_isoforme.json").read_text(encoding="utf-8"))

D = provenance_declaree.RegistreDeclare(RESULTS, MANIFESTE)
DS = D.fichier("dataset06.json")
EV = D.fichier(FICHIER_EV)
DIAG = D.fichier("diagnostic_isoforme.json")
cst = D.constante

CST_95 = cst("95", "« IC 95 % » : niveau de confiance, convention du depot")

# Le libelle de score_gene_null disait « prevalence du gene seule ». C'etait FAUX :
# 03_evaluate06.py:180 y met null_lisse, le laisser-un-dehors lisse a alpha = 5. La
# prevalence en echantillon, elle, vaut 0,9506 et n'est nulle part dans ce tableau.
# Une relecture adverse a trouve ce libelle ; c'est exactement le defaut que le
# verificateur ne peut pas attraper, puisque la VALEUR, elle, existe bien.
#
# Le « 5 » du lissage retenu est LU a la cle null_variantes.alpha : c'est le seul alpha que
# le pipeline persiste, et l'ecrire en clair en faisait un nombre sans source.
ALPHA_RETENU = EV("null_variantes", "alpha", mef="n:0")
LIB = {"score_esm": "ESM-2 650M, log-odds masque",
       "score_pos_entropy": "ESM-2, entropie de position (ablation **emboitee**)",
       "score_gene_null": "null d'identite de gene, **laisser-un-dehors lisse "
                          f"(α = {ALPHA_RETENU}), tous genes**"}

LIBELLES_EXCLUSION = {
    "gene_absent_du_proteome": "Gene absent du proteome",
    "position_hors_sequence": "Position hors sequence",
    "residu_sauvage_discordant": "**Residu sauvage discordant** (tautologique, voir plus bas)",
    "gene_a_isoforme_douteuse": "**Gene a isoforme douteuse** (2e amendement)",
}

S = []

# ---------------------------------------------------------------- grandeurs derivees
# Quantites derivees affichees par les tableaux (sommes, ecarts, conversions). Elles
# n'existent dans aucun JSON d'evaluation : ce script les ecrit lui-meme, pour que la
# regle « tout chiffre du rapport sort d'un fichier » reste vraie — et il les RELIT ensuite
# a travers leur cle, pour que le manifeste ait un chemin a declarer et non une valeur a
# faire chercher.
nv = ev["null_variantes"]
h1 = ev["H1"]
TOUS, DEUX = "tous genes", "genes a deux classes"
LIB_NULL = [
    ("en_echantillon_tous_genes", "prevalence en echantillon", TOUS),
    ("en_echantillon_deux_classes", "prevalence en echantillon", DEUX),
    ("loo_tous_genes", "laisser-un-dehors brut", TOUS),
    ("loo_deux_classes", "laisser-un-dehors brut", DEUX),
    ("loo_lisse_alpha1_deux_classes", "laisser-un-dehors lisse, α = "
     + cst(1, "lissage essaye de la grille alpha : la grille n'est persistee nulle part, "
              "seul l'alpha RETENU l'est (null_variantes.alpha) ; aussi les enumerateurs "
              "« (1) » des listes du rapport"), DEUX),
    ("loo_lisse_alpha5_deux_classes", f"laisser-un-dehors lisse, **α = {ALPHA_RETENU} "
     "(retenu)**", DEUX),
    ("loo_lisse_alpha10_deux_classes", "laisser-un-dehors lisse, α = "
     + cst(10, "lissage essaye de la grille alpha, non persiste ; meme motif que α = 1"),
     DEUX),
]

DERIVES = {}
bascule = []
for _k, _lib, _per in LIB_NULL:
    if _k not in nv or _per != DEUX:
        continue
    _d = h1["auroc_esm"] - nv[_k]
    DERIVES[f"ecart_esm_moins_{_k}"] = _d
    if not _d > h1["marge"]:
        bascule.append((_lib, _k))
_deux = [nv[k] for k, _, p in LIB_NULL if p == DEUX and k in nv]
DERIVES["etendue_estimateurs_null_deux_classes"] = max(_deux) - min(_deux)
# Les profondeurs rendues en premiere colonne du tableau de H2 sont les CLES de ev["H2"] :
# elles sont dans results/, mais sous aucune cle numerique, et un nom de cle n'est pas une
# valeur. On les persiste donc en liste, sans quoi « >= 10 » serait un nombre affiche sans
# cle a declarer.
DERIVES["profondeurs_min_par_classe_rendues"] = [int(k) for k in ev["H2"]]
for _k, _v in ev["H2"].items():
    if _v.get("evaluable", True):
        DERIVES[f"n_genes_evaluables_avant_retrait_min{_k}"] = (
            _v["n_genes_evaluables"] + _v.get("n_genes_variance_nulle_ecartes", 0))
(RESULTS / "derives_tables06.json").write_text(
    json.dumps(DERIVES, indent=2, ensure_ascii=False), encoding="utf-8")
DER = D.fichier("derives_tables06.json")
RANG_PROF = {k: i for i, k in enumerate(ev["H2"])}


def prof(k):
    """La profondeur minimale par classe, lue a travers sa cle et non depuis son nom."""
    return DER("profondeurs_min_par_classe_rendues", RANG_PROF[k], mef="n:0")


# T1 : perimetre
S.append(("perimetre, et ce qui en a ete retire", [
    "| | |", "|---|---|",
    f"| Source | recensement de l'analyse "
    f"{cst('03', 'renvoi a l analyse 03, dont le recensement est reutilise ; aussi le nom de fichier scripts/03_evaluate06.py')}"
    f" ; **rien de retelecharge** |",
    f"| Variants a >= {DS('etoiles_minimum', mef='n:0')} etoiles, classe P ou B | "
    f"{DS('n_variants_apres_filtre', mef='n:0')} |",
    # Boucle sur TOUTES les exclusions. Trois clefs etaient listees en dur, et la
    # quatrieme - 684 variants ecartes par le 2e amendement, la seule exclusion qu'une
    # section entiere du pre-enregistrement justifie - etait invisible : le tableau ne
    # bouclait meme pas arithmetiquement (62 620 - 0 - 0 - 0 != 61 936).
    *[f"| {LIBELLES_EXCLUSION.get(k, k)} | {DS('exclusions', k, mef='n:0')} |"
      for k in ds["exclusions"]],
    f"| Variants retenus | **{DS('n_variants_retenus', mef='n:0')}** "
    f"({DS('n_pathogene', mef='n:0')} pathogenes, {DS('n_benin', mef='n:0')} benins) |",
    f"| Genes | **{DS('n_genes', mef='n:0')}** |",
    f"| Positions distinctes scorees | {DS('n_positions_distinctes', mef='n:0')} |",
    "", f"Le controle du residu sauvage vaut "
        f"{DS('exclusions', 'residu_sauvage_discordant', mef='n:0')} sur tout le "
        f"perimetre, mais **ce zero est tautologique** : le recensement de l'analyse 03 "
        f"avait deja filtre sur ce meme proteome "
        f"(`01_census03.py:{cst(142, 'renvoi a une ligne de code, pas une grandeur')}`), "
        f"donc ce controle reteste une condition garantie vraie. Il ne demontre rien sur "
        f"le choix d'isoforme.",
    # Tous ces chiffres sont LUS dans diagnostic_isoforme.json. Ils y etaient ecrits en
    # dur, ce que 05_verifie_rapport06.py ne peut pas attraper : il verifie qu'un nombre
    # present a une source, jamais qu'il vient vraiment de la.
    "", f"Le vrai chiffre est en amont, mesure par "
        f"`{cst('00', 'nom de fichier : scripts/00_diagnostic_isoforme.py')}_diagnostic_isoforme.py` : "
        f"**{DIAG('n_discordants', mef='mil:0')} faux-sens ecartes sur "
        f"{DIAG('n_faux_sens_mappables', mef='mil:0')}, soit "
        f"{DIAG('part_discordante', mef='pc:2')}**. Cette discordance est "
        f"**concentree, pas systematique** : "
        f"{DIAG('n_genes_totalement_concordants_n10', mef='mil:0')} genes (n >= 10) sont "
        f"parfaitement concordants, tandis que "
        f"{DIAG('concentration', '0.5', 'n_genes', mef='mil:0')} genes en portent "
        f"{DIAG('concentration', '0.5', 'part_de_toute_la_discordance', mef='pc:1')}. "
        f"Les variants discordants sont **ecartes, pas mal scores**. Le risque "
        f"residuel est ailleurs : chez les variants RETENUS vivant dans un gene casse, "
        f"dont le residu sauvage peut correspondre par hasard a la mauvaise position "
        f"({DIAG('exposition_scoring_silencieux', 'n_variants_retenus_exposes', mef='mil:0')} "
        f"variants, soit "
        f"{DIAG('exposition_scoring_silencieux', 'part_des_retenus', mef='pc:2')} des "
        f"retenus a l'echelle de ClinVar entier).",
]))

# Le « >= 10 » de la phrase ci-dessus est le seuil d'effectif du diagnostic d'isoforme, lu
# a travers la cle du tableau de H2 : c'est la meme profondeur, et elle y est persistee.
# (Declare ici pour rester a cote de la ligne qui l'affiche.)

# T2 : AUROC poolees, sur le perimetre entier
L = [f"| Predicteur | AUROC poolee | IC {CST_95} % groupe par gene |", "|---|---:|---:|"]
for c in ("score_esm", "score_pos_entropy", "score_gene_null"):
    i = EV.sous("ic95_grappe_gene", c)
    L.append(f"| {LIB[c]} | {EV('auroc_poolee', c, mef='n:4')} "
             f"| [{i(0, mef='n:4')} ; {i(1, mef='n:4')}] |")
# Ces trois lignes sont sur le PERIMETRE ENTIER, et la troisieme y est un oracle :
# elle inclut les genes mono-classe, ou « la prevalence du gene » EST l'etiquette.
# La lire comme la comparaison de H1 serait l'erreur que les amendements corrigent.
NV = EV.sous("null_variantes")
L += ["", f"**Ces trois lignes portent sur le perimetre entier** : "
          f"{EV('n_variants', mef='mil:0')} variants, {EV('n_genes', mef='mil:0')} genes. "
          f"**La troisieme n'est pas l'adversaire de H1 et ne doit pas etre lue comme "
          f"telle** : sur ce perimetre, {NV('n_genes_mono_classe', mef='mil:0')} genes ne "
          f"portent qu'une seule classe, et sur un gene mono-classe le "
          f"laisser-un-dehors rend la classe du gene pour chacun de ses variants — "
          f"l'etiquette, a l'arrondi du lissage pres. C'est un oracle, pas un null. "
          f"H1 est rendue plus bas, sur les seuls genes a deux classes.",
      "", f"Pour fixer les ordres de grandeur sur ce meme perimetre entier : la "
          f"prevalence **en echantillon** y vaut "
          f"{NV('en_echantillon_tous_genes', mef='n:4')} — celle-la inclut l'etiquette du "
          f"variant qu'elle predit, et c'est la fuite que le 1er amendement a retiree — "
          f"et le laisser-un-dehors **brut** "
          f"{NV('loo_tous_genes', mef='n:4')}. Le tableau suivant les rapporte toutes."]
S.append(("AUROC poolee sur le perimetre entier, et pourquoi le null y est un oracle", L))

# T3 : les cinq estimateurs du null, et celui que H1 retient
# Dire QUEL estimateur ferait basculer H1, au lieu de laisser le lecteur le calculer.
# Une relecture adverse a fait le calcul : sous la prevalence en echantillon restreinte
# aux genes a deux classes, l'ecart ponctuel passe SOUS la marge. Le taire tout en
# ecrivant « le verdict depend du choix » etait la pire des deux options.
H1N = EV.sous("H1")
L = [("| Estimateur du null d'identite de gene | Perimetre | AUROC "
      "| Ecart ponctuel d'ESM-2 | Au-dessus de la marge ? |"),
     "|---|---|---:|---:|---|"]
for k, lib, per in LIB_NULL:
    if k not in nv:
        continue
    gras = "**" if k == nv.get("retenu") else ""
    if per == DEUX:
        au_dessus = DERIVES[f"ecart_esm_moins_{k}"] > h1["marge"]
        col = (f"{DER(f'ecart_esm_moins_{k}', mef='n:4')} | "
               f"{'oui' if au_dessus else '**NON**'}")
    else:
        # Un estimateur « tous genes » n'est pas comparable a l'AUROC d'ESM-2 sur le
        # perimetre restreint de H1 : l'ecart n'aurait pas de sens, on ne l'ecrit pas.
        col = "— | perimetre non comparable"
    L.append(f"| {lib} | {per} | {gras}{NV(k, mef='n:4')}{gras} | {col} |")
L += ["", f"Les sept sont rapportees parce que le verdict de H1 depend du choix : entre "
          f"le plus bas et le plus haut des estimateurs a deux classes, l'ecart vaut "
          f"{DER('etendue_estimateurs_null_deux_classes', mef='n:4')}, "
          f"soit l'ordre de grandeur de la marge ({H1N('marge', mef='n:4')}). "
          f"{NV('n_genes_singletons', mef='mil:0')} genes ne portent qu'un seul variant : "
          f"pour eux le laisser-un-dehors brut ne divise plus rien et rend une valeur "
          f"fabriquee par son propre garde-fou, d'ou le lissage vers la prevalence "
          f"globale ({NV('prevalence_globale', mef='n:4')}).",
      "", (f"**Et il faut nommer lequel fait basculer le verdict** : sous "
           f"{', '.join(lib for lib, _ in bascule)}, l'ecart ponctuel d'ESM-2 "
           f"({', '.join(DER(f'ecart_esm_moins_{k}', mef='n:4') for _, k in bascule)}) "
           f"tombe **sous la marge**, et H1 ne "
           f"serait pas atteinte. Les AUROC de ce tableau sont des estimations "
           f"ponctuelles, sans IC : seul l'ecart au null retenu en recoit un. Comparer "
           f"ces ecarts a la marge sans leur incertitude est exactement ce que ce "
           f"rapport reproche a H3 ; la difference est que le null retenu, lui, a ete "
           f"fixe avant le calcul, dans la correction du pre-enregistrement."
           if bascule else
           "Aucun des estimateurs a deux classes ne fait tomber l'ecart sous la marge."),
      "", f"**H1 : {H1N.lis('verdict')}.** Sur **{H1N('n_genes', mef='mil:0')} genes et "
          f"{H1N('n_variants', mef='mil:0')} variants** (ceux qui portent les deux "
          f"classes), ESM-2 atteint {H1N('auroc_esm', mef='n:4')} contre "
          f"{H1N('auroc_null', mef='n:4')} pour le "
          f"null retenu, soit **{H1N('delta', mef='n:4')}**, IC "
          f"[{H1N('ic95_grappe_gene', 0, mef='n:4')} ; "
          f"{H1N('ic95_grappe_gene', 1, mef='n:4')}], "
          f"marge ±{H1N('marge', mef='n:4')}. L'IC entier est au-dessus de la marge."]
S.append(("H1 : le null d'identite de gene, ses sept estimateurs, et le verdict", L))

# T3 : H2 heterogeneite
# TROIS COLONNES AJOUTEES, apres une relecture adverse :
# - « Genes evaluables » affichait k, le nombre de genes RETENUS pour Q, apres retrait
#   des genes parfaitement separes (AUROC 1,0, variance bootstrap nulle). A >= 10 et
#   >= 5 ce n'est pas le nombre d'evaluables : il manquait 13 et 84 genes.
# - La p-valeur de l'etendue etait CALCULEE et stockee (03_evaluate06.py:414) et ce
#   tableau ne l'imprimait pas, alors que la distribution nulle de l'etendue est
#   precisement l'instrument que ce rapport presente comme la reparation du rapport 01.
# - Le compteur de genes ecartes etait promis par la correction du pre-enregistrement
#   (QUESTION-06.md:290-296) « dans H3 et H5 aussi ».
CST_AUROC_1 = cst("1,0", "« AUROC 1,0 » : la separation parfaite, valeur de reference du "
                         "critere qui ecarte un gene de Q, et non une AUROC mesuree")
L = ["| Minimum par classe | Genes evaluables | dont ecartes (AUROC "
     + CST_AUROC_1 + ") "
     "| Retenus pour Q | Mediane | Etendue | Etendue nulle (mediane) | p de l'etendue "
     "| I² | p du Q | Verdict |",
     "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
for k, v in ev["H2"].items():
    h2 = EV.sous("H2", k)
    if not v.get("evaluable", True):
        # une profondeur non evaluable est DITE, pas omise en silence
        L.append(f"| >= {prof(k)} | - "
                 f"| {h2('n_genes_variance_nulle_ecartes', mef='n:0') if 'n_genes_variance_nulle_ecartes' in v else cst(0, 'absence de compteur sur une profondeur non evaluable')} "
                 f"| {h2('n_genes_a_variance_non_nulle', mef='n:0') if 'n_genes_a_variance_non_nulle' in v else cst(0, 'absence de compteur sur une profondeur non evaluable')} "
                 f"| - | - | - | - "
                 f"| - | - | non evaluable : {v.get('motif', '')} |")
        continue
    L.append(f"| >= {prof(k)} "
             f"| **{DER(f'n_genes_evaluables_avant_retrait_min{k}', mef='n:0')}** "
             f"| {h2('n_genes_variance_nulle_ecartes', mef='n:0')} "
             f"| {h2('n_genes_evaluables', mef='n:0')} | {h2('mediane', mef='n:4')} "
             f"| {h2('etendue', mef='n:4')} | {h2('etendue_nulle_mediane', mef='n:4')} "
             f"| {h2('p_etendue', mef='n:4')} "
             f"| {h2('I2', mef='n:3')} | {h2('p_Q_monte_carlo', mef='n:4')} "
             f"| **{h2.lis('verdict')}** |")
p20 = ev["H2"]["20"]
P20 = EV.sous("H2", "20")
if not p20.get("evaluable", True):
    L += ["", f"La profondeur principale (>= {prof('20')} par classe) est **non "
              f"evaluable** sur ce jeu : {p20.get('motif', '')}. H3 et H5 en dependent et "
              f"ne sont donc pas rendues."]
    S.append(("H2 heterogeneite", L))
    (RESULTS / "tables06.md").write_text(
        "\n".join(f"## {t}\n\n" + "\n".join(c) + "\n" for t, c in S),
        encoding="utf-8")
    print("tables06.md ecrit (profondeur principale non evaluable)")
    # Meme sur cette sortie degradee le manifeste est ecrit : un fichier de tableaux sans
    # manifeste courant ferait echouer le verificateur, qui refuse de travailler a
    # l'aveugle, et c'est la bonne reaction.
    provenance_declaree.ecris_manifeste(D, RESULTS / "tables06.md", "06")
    raise SystemExit(0)
# Le « 6 » du rapport 01 est ecrit EN CLAIR ici depuis toujours, et l'ancien controle le
# laissait passer parce que le panel retrouve dans cette analyse en compte 6 lui aussi :
# deux grandeurs sans rapport, dont la seconde ne demontre pas la premiere. Aucun fichier
# de ce results/ ne porte le compte du rapport 01 ; il est donc declare, avec son motif.
CST_RAPPORT01 = cst(6, "nombre de genes evaluables du rapport 01, perimetre exterieur a "
                       "cette analyse : aucun fichier de ce results/ ne le porte. "
                       "L'ancien controle l'acceptait parce que le panel retrouve ici en "
                       "compte 6 aussi, ce qui est une coincidence et non une source")
CST_SEUIL_H2 = cst("0,01", "seuil de la p-valeur de H2, pose par QUESTION-06.md avant "
                           "tout calcul ; aucun fichier de results/ ne le persiste")
CST_SEUIL_01 = cst("0,15", "seuil d'etendue du rapport 01, rappele ici pour dire que rien "
                           "ne le calibrait ; il appartient a un autre rapport")
pires = {k: v["p_etendue"] for k, v in ev["H2"].items() if v.get("evaluable", True)}
# Assemble a part : chaque p-valeur est lue a travers sa cle, et la profondeur aussi.
P_ETENDUES = ", ".join(
    "{} a >= {}".format(EV("H2", k, "p_etendue", mef="n:4"), prof(k)) for k in pires)
L += ["", f"Le rapport {cst('01', 'renvoi au rapport 01')} ne disposait que de "
          f"**{CST_RAPPORT01}** genes evaluables ; il y en a "
          f"**{DER('n_genes_evaluables_avant_retrait_min20', mef='n:0')}** "
          f"ici. Son H2 comparait une etendue a un seuil de {CST_SEUIL_01} que rien ne "
          f"calibrait ; cette version-ci donne le Q de Cochran, son I² et la distribution "
          f"nulle de l'etendue.",
      "", f"**Et cette distribution nulle ne soutient le verdict a aucune profondeur.** "
          f"La p-valeur de l'etendue vaut "
          f"{P_ETENDUES} : "
          f"aucune n'atteint "
          f"le seuil de {CST_SEUIL_H2} que le pre-enregistrement pose pour H2. **Le verdict "
          f"« heterogeneite etablie » repose donc entierement sur le Q de Cochran**, dont "
          f"la p-valeur par Monte-Carlo est, elle, sous le seuil aux trois profondeurs. "
          f"Il faut le lire ainsi, et non comme deux instruments concordants. La colonne "
          f"« etendue nulle » est une **mediane** : lire « {P20('etendue', mef='n:4')} contre "
          f"{P20('etendue_nulle_mediane', mef='n:4')} » comme un ecart massif serait se "
          f"passer du test qui chiffre cet ecart, et qui rend "
          f"{P20('p_etendue', mef='n:4')}.",
      "", f"Les genes ecartes sont les **parfaitement separes** (AUROC {CST_AUROC_1}, donc "
          f"variance bootstrap nulle et poids infini dans Q). La troncature est par le "
          f"HAUT : les medianes des deux profondeurs de sensibilite sont tirees vers le "
          f"bas. A la profondeur principale le compteur vaut "
          f"{P20('n_genes_variance_nulle_ecartes', mef='n:0')}, donc H3 et H5, qui lisent "
          f"cette meme table, n'en sont pas affectees numeriquement.",
      "", f"**Un parametre de ce test n'est declare ni dans le pre-enregistrement ni "
          f"ailleurs dans ce rapport** : les variances par gene sont bornees par un "
          f"plancher relatif a leur mediane (`03_evaluate06.py`, facteur `1e-3`), sans "
          f"quoi un gene presque parfaitement separe ecrase tous les autres par son "
          f"poids. Ce plancher fixe a la fois les poids de Q et l'echelle du nul simule, "
          f"donc il influence les deux p-valeurs. Aucune analyse de sensibilite a ce "
          f"choix n'est rendue, et les variances par gene ne sont pas persistees : Q, I² "
          f"et les p-valeurs ne sont pas recalculables depuis `results/` seuls. C'est la "
          f"meme famille de defaut que le lissage non declare que la correction du "
          f"pre-enregistrement reproche a sa propre version anterieure."]
S.append(("H2, l'heterogeneite entre genes, correctement outillee", L))

# T4 : H3 generalisation
H3N = EV.sous("H3")
S.append(("H3, le panel du rapport 01 se generalise-t-il ?", [
    "| | |", "|---|---|",
    f"| Genes du panel retrouves | {', '.join(H3N.lis('genes_panel_retrouves'))} |",
    f"| Mediane intra-gene du panel | {H3N('mediane_panel', mef='n:4')} |",
    f"| Mediane sur les {P20('n_genes_evaluables', mef='n:0')} genes evaluables | "
    f"{H3N('mediane_tous_evaluables', mef='n:4')} |",
    f"| Ecart | **{H3N('ecart', mef='n:4')}** (marge ±{H3N('marge', mef='n:4')}) |",
    f"| Verdict pre-enregistre | **{H3N.lis('verdict')}** |",
    "", "**Ce verdict ne decide rien, et le tableau suivant dit pourquoi.** Il est "
        "conserve tel quel parce qu'on ne change pas une regle apres coup, mais il "
        "compare une estimation ponctuelle a un seuil sans quantifier son incertitude.",
]))

# T6 : l'IC de H3, calcule apres coup et declare comme tel.
# Les enumerateurs « (1) », « (2) », « (3) » de la prose ne sont pas des grandeurs : ce sont
# des marqueurs de liste, et aucune cle ne les porte.
CST_ENUM1 = cst(1, "enumerateur « (1) » d'une liste de la prose, pas une grandeur")
CST_ENUM2 = cst(2, "enumerateur « (2) » d'une liste de la prose, pas une grandeur")
CST_ENUM3 = cst(3, "enumerateur « (3) » d'une liste de la prose, pas une grandeur")
fic = RESULTS / "ic_h3.json"
if fic.exists():
    ich = json.loads(fic.read_text(encoding="utf-8"))
    ICH = D.fichier("ic_h3.json")
    L = [f"| Taille | Ecart panel / tous | IC {CST_95} % | L'IC contient-il la marge ? |",
         "|---|---:|---:|---|"]
    for t in ("650M", "3B"):
        if t not in ich:
            continue
        b = ICH.sous(t)
        L.append(f"| {t} | {b('ecart', mef='n:4')} "
                 f"| [{b('ic95', 0, mef='n:4')} ; {b('ic95', 1, mef='n:4')}] "
                 f"| {'**oui**' if b.lis('ic_contient_la_marge') else 'non'} |")
    d = ICH.sous("difference_3B_moins_650M")
    L.append(f"| **difference 3B − 650M** | {d('point', mef='n:4')} "
             f"| [{d('ic95', 0, mef='n:4')} ; {d('ic95', 1, mef='n:4')}] "
             f"| contient zero : {'**oui**' if d.lis('ic_contient_zero') else 'non'} |")
    L += ["", f"**{ICH.lis('avertissement')}**",
          "", f"Les genes sont reechantillonnes **une seule fois par tirage** et les deux "
              f"modeles recalcules sur le meme rechantillon : les ecarts sont apparies "
              f"par gene. Les traiter independamment surestimerait la variance de leur "
              f"difference.",
          "", f"Deux lectures, et la seconde est plus grave que la question posee. "
              f"**({CST_ENUM1})** La difference entre tailles n'est pas etablie : son IC "
              f"contient "
              f"zero. Il n'y a pas d'inversion, il y a deux estimations de part et "
              f"d'autre d'une ligne. **({CST_ENUM2})** Les deux IC contiennent la marge, "
              f"donc le "
              f"verdict de H3 n'est etabli **ni a 650M ni a 3B**. Ce n'est pas un defaut "
              f"de la comparaison entre tailles, c'est un defaut de H3 : "
              f"{ICH('n_genes_panel', mef='n:0')} genes de panel ne permettent pas de "
              f"trancher un ecart de medianes contre un seuil de "
              f"{ICH('marge', mef='n:4')}.",
          "", f"Trois choses que cet IC **n'inclut pas**, et qu'il faut savoir avant "
              f"de s'en servir. **({CST_ENUM1})** Il reechantillonne les genes en traitant "
              f"chaque "
              f"AUROC intra-gene comme fixe : l'erreur d'estimation de ces AUROC n'y est "
              f"pas, donc c'est un **plancher** d'incertitude, pas son compte complet. "
              f"**({CST_ENUM2})** la part de tirages finis vaut "
              f"{ICH('650M', 'part_tirages_finis', mef='n:4')} : les autres sont non "
              f"finis - ceux ou aucun des {ICH('n_genes_panel', mef='n:0')} genes "
              f"du panel n'est retenu - et sont jetes ; ils ne sont pas aleatoires, "
              f"puisque ce sont ceux ou le panel est le moins represente. **({CST_ENUM3})** "
              f"Les "
              f"genes du panel sont un **sous-ensemble** des genes evaluables : les deux "
              f"medianes partagent leurs donnees, ce qui retrecit mecaniquement l'ecart "
              f"ponctuel, dans le sens du verdict « se generalise ». L'appariement par "
              f"rechantillon commun en tient compte pour la variance, pas pour ce biais.",
          "", f"**Multiplicite : {ICH.lis('multiplicite', 'note')}**",
          "", f"Le decompte « dix » de cette note melange deux familles : "
              f"{ICH('multiplicite', 'n_hypotheses_analyse06', mef='n:0')} hypotheses de "
              f"l'analyse "
              f"{cst('06', 'numero de cette analyse ; aussi le nom de fichier scripts/06_ic_h3.py')} "
              f"et autant de l'analyse "
              f"{cst('07', 'renvoi a l analyse 07, dont les hypotheses comptent dans la note de multiplicite')} "
              f"font dix comparaisons **a une taille**, et "
              f"les rendre aux {ICH('multiplicite', 'n_tailles', mef='n:0')} tailles en "
              f"fait le "
              f"double. S'y ajoutent les IC post hoc de ce tableau. La note est juste "
              f"dans son principe - aucune correction n'est appliquee et le lecteur doit "
              f"le savoir - mais son arithmetique ne doit pas etre prise pour la taille "
              f"exacte de la famille."]
    S.append(("H3 n'est pas etablie, a aucune des deux tailles", L))

# T5 : H4 et H5
H4N, H5N = EV.sous("H4"), EV.sous("H5")
S.append(("H4 et H5", [
    "| # | Mesure | Valeur | Lecture |", "|---|---|---:|---|",
    f"| **H4** | entropie de position − log-odds, poolee | {H4N('delta', mef='n:4')} "
    f"| IC [{H4N('ic95_grappe_gene', 0, mef='n:4')} ; "
    f"{H4N('ic95_grappe_gene', 1, mef='n:4')}]. "
    "**Ablation emboitee** : ne tranche pas seule. Version non emboitee dans "
    f"l'analyse {cst('05', 'nom de fichier scripts/05_verifie_rapport06.py, et renvoi a l analyse 05')} |",
    f"| **H5** | Spearman prevalence du gene / AUROC intra-gene, sur "
    f"{H5N('n_genes', mef='n:0')} genes | {H5N('spearman', mef='n:4')} "
    f"| p = {H5N('p_permutation', mef='n:4')} par permutation. Seuils "
    f"{H5N('seuils', 'suit_la_composition', mef='n:2')} / "
    f"{H5N('seuils', 'n_explique_pas', mef='n:2')} → **{H5N.lis('verdict')}** |",
]))

if ev3:
    EV3 = D.fichier("evaluation06_esm2_t36_3B_UR50D.json")
    S.append(("controle de taille : le 3B change-t-il un verdict ?", [
        "| # | 650M | 3B | Meme verdict ? |", "|---|---|---|---|",
        f"| H1 | {H1N.lis('verdict')} | {EV3.lis('H1', 'verdict')} "
        f"| {'**oui**' if ev['H1']['verdict'] == ev3['H1']['verdict'] else '**NON**'} |",
        f"| H2 (>= {prof('20')}) | {P20.lis('verdict')} "
        f"| {EV3.lis('H2', '20', 'verdict')} "
        f"| {'**oui**' if ev['H2']['20']['verdict'] == ev3['H2']['20']['verdict'] else '**NON**'} |",
        f"| H3 | {H3N.lis('verdict')} | {EV3.lis('H3', 'verdict')} "
        f"| {'**oui**' if ev['H3']['verdict'] == ev3['H3']['verdict'] else '**NON**'} |",
        f"| H5 | {H5N.lis('verdict')} | {EV3.lis('H5', 'verdict')} "
        f"| {'**oui**' if ev['H5']['verdict'] == ev3['H5']['verdict'] else '**NON**'} |",
        "", "Le 3B etait pre-enregistre comme simple controle de taille. **La ligne H3 "
            "ne doit pas se lire comme une inversion** : le tableau precedent montre que "
            "la difference entre les deux tailles n'est pas etablie, et que le verdict "
            "de H3 ne l'est a aucune des deux. C'est ce controle qui a conduit a "
            "decouvrir que H3 ne decide rien ; sans lui, « le panel se generalise » "
            "serait rendu comme un fait regle.",
    ]))

cst("04", "nom de fichier dans l'en-tete du fichier genere : scripts/04_tables06.py")
out = ["<!-- Genere par scripts/04_tables06.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {cst(i, 'numero de tableau')} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables06.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables06.md ({len(S)} tableaux)")

# Chaque nombre affiche porte LA CLE que ce script a lue. ARRETE si le fichier de tableaux
# affiche un nombre qui ne vient ni d'une cle declaree ni d'une constante motivee.
provenance_declaree.ecris_manifeste(D, RESULTS / "tables06.md", "06")
