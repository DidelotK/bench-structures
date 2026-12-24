"""Genere les tableaux du rapport a partir de results/*.json, dans l'ordre de lecture.

Aucun chiffre du rapport n'est saisi a la main : il est copie depuis results/tables.md,
et 07_verifie_rapport.py revalide ensuite le rapport ecrit.

Depuis le 2026-12-23, ce script ne se contente plus de mettre en forme : chaque nombre
affiche passe par le registre de ../../scripts/provenance.py, et le script S'ARRETE si
l'un d'eux ne se retrouve sous aucune cle de results/*.json. C'est ce qui permet au
verificateur d'exiger « ce nombre vient de cette cle-la » et non « ce nombre existe
quelque part », qui ne veut presque rien dire sur des resultats aussi denses.

ET CE QUI A CHANGE DEPUIS : LA CLE EST DECLAREE, PLUS CHERCHEE
=============================================================
`provenance.ecris_manifeste` CHERCHAIT, apres coup, les cles dont la valeur reproduit le
nombre affiche : la provenance d'un rendu etait un ENSEMBLE DE CANDIDATS, et le controle
passait des qu'UNE cle le reproduisait, fut-ce par coincidence de chiffres. Sur cette
analyse le risque etait le plus eleve du depot : les rapports obs/att des trois niveaux de
preuve a sept echelles de fenetre couvrent densement l'intervalle entre zero et un.

Ce script RECOIT desormais le chemin de la cle et lit la valeur a travers lui ; c'est ce
chemin-la qui part au manifeste. Le motif `FICHIER("chemin", "de", "cle", mef="n:3")`
remplace `n(valeur, 3)`. Voir `provenance_declaree.py`, a cote de ce script.

Deux consequences sur l'ordre des operations. Les fichiers derives — panel_analyse01.json
et derives_tables.json — sont ecrits AVANT les tableaux et non apres : une valeur affichee
doit avoir sa cle sur le disque au moment ou on la lit. Et les trois grandeurs du panel,
qui vivent dans data/processed/per_gene.json.gz, hors de results/, sont relues depuis
panel_analyse01.json : c'est la seule facon qu'elles portent une cle a declarer.

Le fichier de tableaux produit doit rester IDENTIQUE A L'OCTET a travers cette conversion :
c'est le seul moyen de distinguer un bug de cablage d'une vraie trouvaille.
"""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths02 import PROCESSED, RESULTS  # noqa: E402
import provenance_declaree  # noqa: E402

MANIFESTE = "manifeste_nombres02.json"

census = json.loads((RESULTS / "census.json").read_text())
nulls = json.loads((RESULTS / "nulls.json").read_text())
loc = json.loads((RESULTS / "null_local.json").read_text())
filt = json.loads((RESULTS / "filtering.json").read_text())
prov = json.loads((RESULTS / "provenance.json").read_text())
TIER_P = nulls["tier_primaire"]
NOMS = {"tier1_au_moins_1_etoile": "1 etoile et plus",
        "tier2_au_moins_2_etoiles": "2 etoiles et plus",
        "tier3_au_moins_3_etoiles": "3 etoiles et plus"}
T = list(NOMS)
PANEL = ['APC', 'ATM', 'BRCA1', 'BRCA2', 'CDH1', 'KRAS', 'MLH1', 'MSH2', 'PIK3CA',
         'PTEN', 'RB1', 'STK11', 'TP53', 'VHL']


# Chaque nombre affiche est lu A TRAVERS son chemin de cle, et c'est ce chemin qui part au
# manifeste. Les JSON bruts ci-dessus restent charges pour ITERER et pour decider (verdicts,
# branches) ; aucun nombre affiche n'en sort directement.
D = provenance_declaree.RegistreDeclare(RESULTS, MANIFESTE)
CENSUS = D.fichier("census.json")
NULLS = D.fichier("nulls.json")
LOC = D.fichier("null_local.json")
FILT = D.fichier("filtering.json")
PROVN = D.fichier("provenance.json")
cst = D.constante

# Les seuils pre-enregistres de H1 a H5 et les criteres de l'amendement du nul C sont
# ecrits dans QUESTION.md, commite avant le premier comptage : ce sont des engagements de
# texte, pas des resultats, et aucun fichier de results/ ne les porte. Chacun porte donc son
# motif, et `constante()` refuse une entree qui n'en aurait pas.
CST_H1 = cst("0,90", "seuil pre-enregistre de H1 (ratio obs/att), QUESTION.md")
CST_H2 = cst("0,80", "seuil pre-enregistre de H2 (ratio obs/att), et critere "
                     "« segregation regionale » de la section 8 de QUESTION.md")
CST_H3 = cst("0,01", "seuil pre-enregistre de H3 (p unilaterale), QUESTION.md")
CST_H4 = cst("0,50", "seuil pre-enregistre de H4 (Spearman), et critere « deficit local "
                     "au residu » de la section 8 de QUESTION.md")
CST_H5H = cst("2,0", "borne haute du seuil pre-enregistre de H5, QUESTION.md")
CST_H5B = cst("0,5", "borne basse du seuil pre-enregistre de H5, QUESTION.md")


# ---- sources hors results/, et les derivees qu'on en persiste ----
sp = NULLS.sous("tiers", TIER_P)
pf = LOC.sous("tiers", TIER_P, "par_fenetre")
with gzip.open(PROCESSED / "per_gene.json.gz", "rt", encoding="utf-8") as fh:
    pg = json.load(fh)[TIER_P]
R01 = Path(__file__).resolve().parent.parent.parent / "results"
a01 = json.loads((R01 / "dataset_composition.json").read_text())
# Les trois grandeurs de la colonne « Analyse 01 » du tableau 3 etaient ecrites a la main
# pour deux d'entre elles. Elles sont maintenant relues des resultats de l'analyse 01 :
# la comparaison croisee ne vaut que si les deux colonnes viennent chacune de leur propre
# pipeline, et non d'un chiffre recopie qui se trouverait coincider.
s01 = json.loads((R01 / "substitution_signal.json").read_text())["esm2_t33_650M_UR50D"]
REF01 = {"n_variants_etiquetes": a01["n_variants_etiquetes"],
         "n_positions_etiquetees": s01["n_positions_etiquetees"],
         "n_positions_mixtes": s01["n_positions_deux_classes"]}
tv = sum(pg[g]["n_variants"] for g in PANEL)
tp = sum(pg[g]["n_positions_etiquetees"] for g in PANEL)
tm = sum(pg[g]["n_positions_mixtes"] for g in PANEL)

# Les chiffres du panel viennent de data/processed/per_gene.json.gz, hors de results/ : on
# les recopie dans results/ pour que 07_verifie_rapport.py puisse les controler. ECRIT
# AVANT les tableaux, et non apres comme auparavant : les tableaux lisent desormais leurs
# valeurs A TRAVERS ces cles, qui doivent donc exister sur le disque a ce moment-la.
(RESULTS / "panel_analyse01.json").write_text(json.dumps({
    "tier": TIER_P, "genes": PANEL,
    # Le compte de genes etait affiche par un len() sur la liste ci-dessus : aucune cle ne
    # le portait, et le manifeste devait donc chercher un 14 ailleurs dans results/.
    "n_genes": len(PANEL),
    "total_variants": tv,
    "total_positions_etiquetees": tp, "total_positions_mixtes": tm,
    "fraction_positions_mixtes": tm / tp,
    "par_gene": {g: pg[g] for g in PANEL},
}, indent=2, ensure_ascii=False), encoding="utf-8")

# Grandeurs citees par la PROSE du rapport et calculees nulle part ailleurs. Une grandeur
# derivee qu'on affiche sans l'ecrire n'est pas re-derivable par un verificateur : il
# faudrait l'accepter sur parole, ce qui est exactement la porte que le controle de
# provenance ferme.
(RESULTS / "derives_tables.json").write_text(json.dumps({
    "_lisez_moi": "Grandeurs derivees citees par rapport-02-positions-mixtes.md, "
                  "calculees par scripts/06_tables.py depuis filtering.json et les "
                  "resultats de l'analyse 01. La fraction de lignes ecartees n'est pas "
                  "affichee dans les tableaux : le verificateur la rattache par "
                  "CITATIONS_PROSE. La reference a l'analyse 01, elle, EST affichee par "
                  "le tableau 3, et lue a travers ces cles-ci.",
    # Section 2 : « la moitie des lignes de ClinVar (50,4 %) ».
    "fraction_lignes_assemblage_non_GRCh38":
        filt["02_assemblage"] / filt["00_lignes_brutes"],
    # Colonne « Analyse 01 » du tableau 3, relue des resultats de l'analyse 01. Les trois
    # valeurs vivent hors de ce results/ : les persister ici leur donne une cle que le
    # generateur peut declarer et que le verificateur peut reparcourir.
    "reference_analyse_01": REF01,
}, indent=2, ensure_ascii=False), encoding="utf-8")

PAN = D.fichier("panel_analyse01.json")
DER = D.fichier("derives_tables.json")
REF = DER.sous("reference_analyse_01")


def t_recensement():
    L = ["| Niveau de preuve | Genes | Variants | Pathogenes | Benins "
         "| Positions etiquetees | Positions mixtes | Fraction |",
         "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for t in T:
        c = CENSUS.sous(t)
        L.append(f"| {NOMS[t]} | {c('n_genes', mef='n:0')} | {c('n_variants', mef='n:0')} "
                 f"| {c('n_pathogene', mef='n:0')} | {c('n_benin', mef='n:0')} "
                 f"| {c('n_positions_etiquetees', mef='n:0')} "
                 f"| **{c('n_positions_mixtes', mef='n:0')}** "
                 f"| {c('fraction_positions_mixtes', mef='pc:3')} |")
    return "recensement", L


def t_journal():
    LIB = {"00_lignes_brutes": "lignes lues dans variant_summary.txt.gz",
           "01_ligne_tronquee": "ligne tronquee",
           "02_assemblage": "assemblage different de GRCh38",
           "03_type": "type different de single nucleotide variant",
           "04_pas_faux_sens": "pas de notation p.Xaa###Yaa",
           "05_non_sens_ou_synonyme": "non-sens, synonyme ou codon stop",
           "06_faux_sens": "**faux-sens identifies**",
           "07_preuve_exclue": "niveau de preuve exclu (0 etoile ou conflicting)",
           "08_classification_ambigue": "classification ambigue (P et B melanges)",
           "09_autre_classification":
               "ni pathogene ni benin (VUS, reponse au traitement...)",
           "10_gene_absent_de_swissprot": "symbole de gene absent de Swiss-Prot",
           "11_position_hors_sequence": "position au-dela de la sequence canonique",
           "12_residu_sauvage_discordant": "residu sauvage discordant avec UniProt",
           "13_retenu_avant_dedup": "**retenus avant deduplication**",
           "14_doublons_fusionnes": "doublons fusionnes (meme substitution)",
           "15_variants_uniques": "**variants faux-sens uniques retenus**"}
    L = ["| Etape | Lignes |", "|---|---:|"]
    L += [f"| {LIB.get(k, k)} | {FILT(k, mef='n:0')} |" for k in sorted(filt)]
    return "journal de filtrage (toutes lignes de ClinVar)", L


def t_croisee():
    L = [f"| Grandeur, sur le panel de {PAN('n_genes', mef='n:0')} genes a "
         f">= {CENSUS(TIER_P, 'etoiles_minimum', mef='n:0')} etoiles "
         f"| Analyse 01 | Analyse 02 |",
         "|---|---:|---:|",
         f"| variants etiquetes | {REF('n_variants_etiquetes', mef='n:0')} "
         f"| {PAN('total_variants', mef='n:0')} |",
         f"| positions etiquetees | {REF('n_positions_etiquetees', mef='n:0')} "
         f"| {PAN('total_positions_etiquetees', mef='n:0')} |",
         f"| positions mixtes | {REF('n_positions_mixtes', mef='n:0')} "
         f"| {PAN('total_positions_mixtes', mef='n:0')} |",
         "",
         f"Les deux pipelines sont independants : l'analyse 01 part d'accessions UniProt "
         f"figees gene par gene, l'analyse 02 du proteome Swiss-Prot entier "
         f"({PROVN('proteome', 'n_entrees_fasta', mef='n:0')} entrees, regle de la "
         f"sequence la plus longue). Ils tombent sur les memes "
         f"{PAN('total_positions_mixtes', mef='n:0')} positions mixtes."]
    return "verification croisee contre l'analyse 01", L


def t_panel():
    L = ["| Gene | Longueur (aa) | Pathogenes | Benins | Positions etiquetees "
         "| Positions mixtes |", "|---|---:|---:|---:|---:|---:|"]
    for g in PANEL:
        d = PAN.sous("par_gene", g)
        L.append(f"| {g} | {d('longueur_aa', mef='n:0')} | {d('n_pathogene', mef='n:0')} "
                 f"| {d('n_benin', mef='n:0')} | {d('n_positions_etiquetees', mef='n:0')} "
                 f"| {d('n_positions_mixtes', mef='n:0')} |")
    L.append(f"| **total** | — | — | — | **{PAN('total_positions_etiquetees', mef='n:0')}** "
             f"| **{PAN('total_positions_mixtes', mef='n:0')}** |")
    return "detail des genes du panel de l'analyse 01", L


def t_nuls_ab():
    L = ["| Niveau | Observe | Attendu nul A | obs/att A | Attendu nul B | obs/att B "
         "| p (nul B) |", "|---|---:|---:|---:|---:|---:|---:|"]
    for t in T:
        s_ = NULLS.sous("tiers", t)
        a, b = s_.sous("nul_A"), s_.sous("nul_B")
        L.append(f"| {NOMS[t]} | {s_('observe_positions_mixtes', mef='n:0')} "
                 f"| {a('attendu_mixtes_forme_close', mef='n:1')} "
                 f"| **{a('ratio_observe_sur_attendu', mef='n:3')}** "
                 f"| {b('attendu_mixtes', mef='n:1')} "
                 f"| **{b('ratio_observe_sur_attendu', mef='n:3')}** "
                 f"| {b('p_unilateral', mef='n:4')} |")
    return "observe contre attendu, nuls A et B", L


def t_nulc_echelle():
    L = ["| Echelle W | Bins actifs | Variants permutes | Attendu | Ecart-type "
         "| obs/att | p |", "|---|---:|---:|---:|---:|---:|---:|"]
    for i, w in enumerate(loc["fenetres_W"]):
        d = pf.sous(str(w))
        if d.lis("ratio_observe_sur_attendu") is None:
            continue
        # L'echelle W est une VALEUR de la liste fenetres_W, pas seulement un nom de cle :
        # on la lit a travers son indice, de sorte qu'elle aussi porte une cle declaree.
        L.append(f"| {LOC('fenetres_W', i, mef='n:0')} residus "
                 f"| {d('n_bins_actifs', mef='n:0')} "
                 f"| {d('n_variants_permutes', mef='n:0')} "
                 f"| {d('attendu_mixtes', mef='n:1')} "
                 f"| {d('ecart_type', mef='n:2')} "
                 f"| **{d('ratio_observe_sur_attendu', mef='n:3')}** "
                 f"| {d('p_unilateral', mef='n:4')} |")
    g = LOC.sous("tiers", TIER_P, "gene_entier_nul_B")
    L.append(f"| gene entier (= nul B) | — | — | {g('attendu_mixtes', mef='n:1')} | — "
             f"| **{g('ratio_observe_sur_attendu', mef='n:3')}** "
             f"| {g('p_unilateral', mef='n:4')} |")
    return f"nul C, echelle de permutation (niveau {NOMS[TIER_P]})", L


def t_nulc_verdict():
    r25 = pf.lis("25", "ratio_observe_sur_attendu")
    r200 = pf.lis("200", "ratio_observe_sur_attendu")
    return "nul C, verdict de l'amendement (QUESTION.md section 8)", [
        "| Critere declare a l'aveugle | Mesure | Issue |", "|---|---:|---|",
        f"| rapport <= {CST_H4} a W = {LOC('fenetres_W', loc['fenetres_W'].index(25), mef='n:0')} "
        f"-> deficit local au residu "
        f"| {pf('25', 'ratio_observe_sur_attendu', mef='n:3')} | "
        f"{'**oui**' if r25 <= 0.50 else 'non'} |",
        f"| rapport > {CST_H2} des W = "
        f"{LOC('fenetres_W', loc['fenetres_W'].index(200), mef='n:0')} "
        f"-> segregation regionale "
        f"| {pf('200', 'ratio_observe_sur_attendu', mef='n:3')} | "
        f"{'oui' if r200 > 0.80 else '**non**'} |"]


def t_nulc_niveaux():
    L = ["| Echelle W | " + " | ".join(NOMS[t] for t in T) + " |", "|---|---:|---:|---:|"]
    for i, w in enumerate(loc["fenetres_W"]):
        cells = []
        for t in T:
            d = LOC.sous("tiers", t, "par_fenetre", str(w))
            r = d.lis("ratio_observe_sur_attendu")
            cells.append("—" if r is None
                         else d("ratio_observe_sur_attendu", mef="n:3"))
        L.append(f"| {LOC('fenetres_W', i, mef='n:0')} residus | " + " | ".join(cells) + " |")
    L.append("| gene entier (= nul B) | " + " | ".join(
        LOC("tiers", t, "gene_entier_nul_B", "ratio_observe_sur_attendu", mef="n:3")
        for t in T) + " |")
    return "nul C aux trois niveaux de preuve, rapport obs/att", L


def t_spearman():
    L = ["| Niveau | Tous genes | n | Genes portant les deux classes | n |",
         "|---|---:|---:|---:|---:|"]
    for t in T:
        s_ = NULLS.sous("tiers", t, "H4_spearman_profondeur_vs_fraction")
        L.append(f"| {NOMS[t]} | {s_('tous_genes', mef='n:3')} "
                 f"| {s_('n_tous_genes', mef='n:0')} "
                 f"| {s_('genes_avec_les_deux_classes', mef='n:3')} "
                 f"| {s_('n_genes_avec_les_deux_classes', mef='n:0')} |")
    return "H4, Spearman profondeur d'annotation / fraction mixte", L


def t_verdicts():
    h1 = sp.lis("nul_A", "ratio_observe_sur_attendu")
    h2 = sp.lis("nul_B", "ratio_observe_sur_attendu")
    h3 = sp.lis("nul_B", "p_unilateral")
    h4 = sp.lis("H4_spearman_profondeur_vs_fraction", "tous_genes")
    h5 = NULLS.lis("H5_rapport_fraction_1etoile_sur_3etoiles")
    V = [("H1", "La rarete est mecanique (nul A)", f"ratio obs/att >= {CST_H1}",
          sp("nul_A", "ratio_observe_sur_attendu", mef="n:3"), h1 >= 0.90),
         ("H2", "Sous-representation active (nul B)", f"ratio obs/att <= {CST_H2}",
          sp("nul_B", "ratio_observe_sur_attendu", mef="n:3"), h2 <= 0.80),
         ("H3", "H2 statistiquement etablie", f"p < {CST_H3}",
          sp("nul_B", "p_unilateral", mef="n:4"), h3 < 0.01),
         ("H4", "L'effet n'est pas qu'une affaire de profondeur", f"Spearman > {CST_H4}",
          sp("H4_spearman_profondeur_vs_fraction", "tous_genes", mef="n:3"), h4 > 0.50),
         ("H5", "Le resultat depend du niveau de preuve",
          f"rapport > {CST_H5H} ou < {CST_H5B}",
          NULLS("H5_rapport_fraction_1etoile_sur_3etoiles", mef="n:3"),
          (h5 > 2.0 or h5 < 0.5))]
    L = ["| # | Hypothese | Seuil pre-enregistre | Mesure | Verdict |",
         "|---|---|---|---:|---|"]
    L += [f"| **{k}** | {lab} | {seuil} | **{val}** | "
          f"{'atteint' if ok else '**rejetee**'} |" for k, lab, seuil, val, ok in V]
    return f"verdicts pre-enregistres (niveau primaire {NOMS[TIER_P]})", L, V


# ---- ordre de lecture du rapport, pas ordre de calcul ----
v_table = t_verdicts()
SECTIONS = [t_recensement(), t_journal(), t_croisee(), t_panel(), t_nuls_ab(),
            t_nulc_echelle(), t_nulc_verdict(), t_nulc_niveaux(), t_spearman(),
            (v_table[0], v_table[1])]

# Nombres de l'en-tete et des libelles qui ne sont pas des grandeurs mesurees.
cst("06", "nom de fichier dans l'en-tete du fichier genere : scripts/06_tables.py")
cst("01", "renvoi a l'analyse 01 : en-tete de colonne du tableau 3 et titre des "
          "tableaux 3 et 4, pas une grandeur")
cst("02", "numero de cette analyse : en-tete de colonne du tableau 3, pas une grandeur")
cst(0, "« 0 etoile » dans le libelle d'une etape du journal de filtrage : un niveau de "
       "preuve de ClinVar, pas une quantite")
cst(8, "renvoi a la section 8 de QUESTION.md, qui porte l'amendement du nul C")
out = ["<!-- Genere par scripts/06_tables.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(SECTIONS, 1):
    out.append(f"### Tableau {cst(i, 'numero de tableau')} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables.md").write_text("\n".join(out) + "\n", encoding="utf-8")

print(f"results/tables.md ({len(SECTIONS)} tableaux)")
for i, (titre, _) in enumerate(SECTIONS, 1):
    print(f"  Tableau {i:2d} — {titre}")
print()
for k, lab, seuil, val, ok in v_table[2]:
    print(f"  {k} {val:>10s}  {'atteint' if ok else 'REJETEE'}")

# Chaque nombre affiche porte LA CLE que ce script a lue. ARRETE si le fichier de tableaux
# affiche un nombre qui ne vient ni d'une cle declaree ni d'une constante motivee.
provenance_declaree.ecris_manifeste(D, RESULTS / "tables.md", "02")
