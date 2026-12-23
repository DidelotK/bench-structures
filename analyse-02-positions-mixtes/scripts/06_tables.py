"""Genere les tableaux du rapport a partir de results/*.json, dans l'ordre de lecture.

Aucun chiffre du rapport n'est saisi a la main : il est copie depuis results/tables.md,
et 07_verifie_rapport.py revalide ensuite le rapport ecrit.

Depuis le 2026-12-23, ce script ne se contente plus de mettre en forme : chaque nombre
affiche passe par le registre de ../../scripts/provenance.py, et le script S'ARRETE si
l'un d'eux ne se retrouve sous aucune cle de results/*.json. C'est ce qui permet au
verificateur d'exiger « ce nombre vient de cette cle-la » et non « ce nombre existe
quelque part », qui ne veut presque rien dire sur des resultats aussi denses.
"""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths02 import PROCESSED, RESULTS  # noqa: E402
import provenance  # noqa: E402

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


# La mise en forme vient du module partage, et tout nombre affiche s'enregistre au passage
# dans REGISTRE : c'est lui qui permet, a la fin, de rattacher chaque nombre publie a la
# cle de results/*.json dont il est la mise en forme. Un nombre calcule a la main dans une
# f-string ne se rattache a rien et arrete ce script.
# Les deux enveloppes gardent les valeurs par defaut de CETTE analyse (zero decimale pour
# n, trois pour pc) ; les defauts du module sont differents, et s'aligner dessus changerait
# la sortie de tableaux deja publies.
REGISTRE = provenance.Registre()


def n(x, d=0):
    """Nombre en convention francaise : espace pour les milliers, virgule decimale."""
    return REGISTRE.n(x, d)


def pc(x, d=3):
    """Une FRACTION, affichee en pourcentage : le facteur cent appartient au module.

    L'appelant passe donc la fraction telle qu'elle est persistee, et la valeur
    enregistree reste exactement celle de la cle — sans quoi le verificateur devrait
    deviner une transformation au lieu de comparer.
    """
    return REGISTRE.pc(x, d)


sp = nulls["tiers"][TIER_P]
pf = loc["tiers"][TIER_P]["par_fenetre"]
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


def t_recensement():
    L = ["| Niveau de preuve | Genes | Variants | Pathogenes | Benins "
         "| Positions etiquetees | Positions mixtes | Fraction |",
         "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for t in T:
        c = census[t]
        L.append(f"| {NOMS[t]} | {n(c['n_genes'])} | {n(c['n_variants'])} "
                 f"| {n(c['n_pathogene'])} | {n(c['n_benin'])} "
                 f"| {n(c['n_positions_etiquetees'])} "
                 f"| **{n(c['n_positions_mixtes'])}** "
                 f"| {pc(c['fraction_positions_mixtes'])} |")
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
    L += [f"| {LIB.get(k, k)} | {n(filt[k])} |" for k in sorted(filt)]
    return "journal de filtrage (toutes lignes de ClinVar)", L


def t_croisee():
    L = [f"| Grandeur, sur le panel de {n(len(PANEL))} genes a "
         f">= {n(census[TIER_P]['etoiles_minimum'])} etoiles | Analyse 01 | Analyse 02 |",
         "|---|---:|---:|",
         f"| variants etiquetes | {n(REF01['n_variants_etiquetes'])} | {n(tv)} |",
         f"| positions etiquetees | {n(REF01['n_positions_etiquetees'])} | {n(tp)} |",
         f"| positions mixtes | {n(REF01['n_positions_mixtes'])} | {n(tm)} |",
         "",
         f"Les deux pipelines sont independants : l'analyse 01 part d'accessions UniProt "
         f"figees gene par gene, l'analyse 02 du proteome Swiss-Prot entier "
         f"({n(prov['proteome']['n_entrees_fasta'])} entrees, regle de la sequence la "
         f"plus longue). Ils tombent sur les memes {n(tm)} positions mixtes."]
    return "verification croisee contre l'analyse 01", L


def t_panel():
    L = ["| Gene | Longueur (aa) | Pathogenes | Benins | Positions etiquetees "
         "| Positions mixtes |", "|---|---:|---:|---:|---:|---:|"]
    for g in PANEL:
        d = pg[g]
        L.append(f"| {g} | {n(d['longueur_aa'])} | {n(d['n_pathogene'])} "
                 f"| {n(d['n_benin'])} | {n(d['n_positions_etiquetees'])} "
                 f"| {n(d['n_positions_mixtes'])} |")
    L.append(f"| **total** | — | — | — | **{n(tp)}** | **{n(tm)}** |")
    return "detail des genes du panel de l'analyse 01", L


def t_nuls_ab():
    L = ["| Niveau | Observe | Attendu nul A | obs/att A | Attendu nul B | obs/att B "
         "| p (nul B) |", "|---|---:|---:|---:|---:|---:|---:|"]
    for t in T:
        s = nulls["tiers"][t]
        a, b = s["nul_A"], s["nul_B"]
        L.append(f"| {NOMS[t]} | {n(s['observe_positions_mixtes'])} "
                 f"| {n(a['attendu_mixtes_forme_close'], 1)} "
                 f"| **{n(a['ratio_observe_sur_attendu'], 3)}** "
                 f"| {n(b['attendu_mixtes'], 1)} "
                 f"| **{n(b['ratio_observe_sur_attendu'], 3)}** "
                 f"| {n(b['p_unilateral'], 4)} |")
    return "observe contre attendu, nuls A et B", L


def t_nulc_echelle():
    L = ["| Echelle W | Bins actifs | Variants permutes | Attendu | Ecart-type "
         "| obs/att | p |", "|---|---:|---:|---:|---:|---:|---:|"]
    for w in loc["fenetres_W"]:
        d = pf[str(w)]
        if d["ratio_observe_sur_attendu"] is None:
            continue
        L.append(f"| {n(w)} residus | {n(d['n_bins_actifs'])} "
                 f"| {n(d['n_variants_permutes'])} | {n(d['attendu_mixtes'], 1)} "
                 f"| {n(d['ecart_type'], 2)} "
                 f"| **{n(d['ratio_observe_sur_attendu'], 3)}** "
                 f"| {n(d['p_unilateral'], 4)} |")
    g = loc["tiers"][TIER_P]["gene_entier_nul_B"]
    L.append(f"| gene entier (= nul B) | — | — | {n(g['attendu_mixtes'], 1)} | — "
             f"| **{n(g['ratio_observe_sur_attendu'], 3)}** "
             f"| {n(g['p_unilateral'], 4)} |")
    return f"nul C, echelle de permutation (niveau {NOMS[TIER_P]})", L


def t_nulc_verdict():
    r25 = pf["25"]["ratio_observe_sur_attendu"]
    r200 = pf["200"]["ratio_observe_sur_attendu"]
    return "nul C, verdict de l'amendement (QUESTION.md section 8)", [
        "| Critere declare a l'aveugle | Mesure | Issue |", "|---|---:|---|",
        f"| rapport <= 0,50 a W = 25 -> deficit local au residu | {n(r25, 3)} | "
        f"{'**oui**' if r25 <= 0.50 else 'non'} |",
        f"| rapport > 0,80 des W = 200 -> segregation regionale | {n(r200, 3)} | "
        f"{'oui' if r200 > 0.80 else '**non**'} |"]


def t_nulc_niveaux():
    L = ["| Echelle W | " + " | ".join(NOMS[t] for t in T) + " |", "|---|---:|---:|---:|"]
    for w in loc["fenetres_W"]:
        cells = []
        for t in T:
            r = loc["tiers"][t]["par_fenetre"][str(w)]["ratio_observe_sur_attendu"]
            cells.append("—" if r is None else n(r, 3))
        L.append(f"| {n(w)} residus | " + " | ".join(cells) + " |")
    L.append("| gene entier (= nul B) | " + " | ".join(
        n(loc["tiers"][t]["gene_entier_nul_B"]["ratio_observe_sur_attendu"], 3)
        for t in T) + " |")
    return "nul C aux trois niveaux de preuve, rapport obs/att", L


def t_spearman():
    L = ["| Niveau | Tous genes | n | Genes portant les deux classes | n |",
         "|---|---:|---:|---:|---:|"]
    for t in T:
        s = nulls["tiers"][t]["H4_spearman_profondeur_vs_fraction"]
        L.append(f"| {NOMS[t]} | {n(s['tous_genes'], 3)} | {n(s['n_tous_genes'])} "
                 f"| {n(s['genes_avec_les_deux_classes'], 3)} "
                 f"| {n(s['n_genes_avec_les_deux_classes'])} |")
    return "H4, Spearman profondeur d'annotation / fraction mixte", L


def t_verdicts():
    h1 = sp["nul_A"]["ratio_observe_sur_attendu"]
    h2 = sp["nul_B"]["ratio_observe_sur_attendu"]
    h3 = sp["nul_B"]["p_unilateral"]
    h4 = sp["H4_spearman_profondeur_vs_fraction"]["tous_genes"]
    h5 = nulls["H5_rapport_fraction_1etoile_sur_3etoiles"]
    V = [("H1", "La rarete est mecanique (nul A)", "ratio obs/att >= 0,90",
          n(h1, 3), h1 >= 0.90),
         ("H2", "Sous-representation active (nul B)", "ratio obs/att <= 0,80",
          n(h2, 3), h2 <= 0.80),
         ("H3", "H2 statistiquement etablie", "p < 0,01", n(h3, 4), h3 < 0.01),
         ("H4", "L'effet n'est pas qu'une affaire de profondeur", "Spearman > 0,50",
          n(h4, 3), h4 > 0.50),
         ("H5", "Le resultat depend du niveau de preuve", "rapport > 2,0 ou < 0,5",
          n(h5, 3), (h5 > 2.0 or h5 < 0.5))]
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

out = ["<!-- Genere par scripts/06_tables.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(SECTIONS, 1):
    out.append(f"### Tableau {i} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables.md").write_text("\n".join(out) + "\n", encoding="utf-8")

# Les chiffres du panel viennent de data/processed/per_gene.json.gz, hors de results/ :
# on les recopie dans results/ pour que 07_verifie_rapport.py puisse les controler.
(RESULTS / "panel_analyse01.json").write_text(json.dumps({
    "tier": TIER_P, "genes": PANEL, "total_variants": tv,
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
                  "resultats de l'analyse 01. Elles ne sont pas affichees dans les "
                  "tableaux : le verificateur les rattache par CITATIONS_PROSE.",
    # Section 2 : « la moitie des lignes de ClinVar (50,4 %) ».
    "fraction_lignes_assemblage_non_GRCh38":
        filt["02_assemblage"] / filt["00_lignes_brutes"],
    # Colonne « Analyse 01 » du tableau 3, relue des resultats de l'analyse 01.
    "reference_analyse_01": REF01,
}, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"results/tables.md ({len(SECTIONS)} tableaux)")
for i, (titre, _) in enumerate(SECTIONS, 1):
    print(f"  Tableau {i:2d} — {titre}")
print()
for k, lab, seuil, val, ok in v_table[2]:
    print(f"  {k} {val:>10s}  {'atteint' if ok else 'REJETEE'}")

# Rattache chaque nombre affiche a sa cle, et ARRETE si l'un d'eux ne s'y rattache pas.
provenance.ecris_manifeste(REGISTRE, RESULTS, RESULTS / "tables.md",
                           "manifeste_nombres02.json", "02")
