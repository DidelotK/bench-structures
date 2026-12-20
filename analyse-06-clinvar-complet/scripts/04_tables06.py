"""Tableaux du rapport 06, tous depuis results/*.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths06 import RESULTS  # noqa: E402

PRIM = "esm2_t33_650M_UR50D"
ds = json.loads((RESULTS / "dataset06.json").read_text(encoding="utf-8"))
ev = json.loads((RESULTS / f"evaluation06_{PRIM}.json").read_text(encoding="utf-8"))
ev3 = None
f3 = RESULTS / "evaluation06_esm2_t36_3B_UR50D.json"
if f3.exists():
    ev3 = json.loads(f3.read_text(encoding="utf-8"))

LIB = {"score_esm": "ESM-2 650M, log-odds masque",
       "score_pos_entropy": "ESM-2, entropie de position (ablation **emboitee**)",
       "score_gene_null": "null d'identite de gene (prevalence du gene seule)"}


def n(x, d=4):
    return f"{x:,.{d}f}".replace(",", " ").replace(".", ",")


LIBELLES_EXCLUSION = {
    "gene_absent_du_proteome": "Gene absent du proteome",
    "position_hors_sequence": "Position hors sequence",
    "residu_sauvage_discordant": "**Residu sauvage discordant** (tautologique, voir plus bas)",
    "gene_a_isoforme_douteuse": "**Gene a isoforme douteuse** (2e amendement)",
}

DIAG = json.loads((RESULTS / "diagnostic_isoforme.json").read_text(encoding="utf-8"))


def mil(v):
    """Separateur de milliers par espace insecable fine, comme le reste du depot."""
    return f"{v:,}".replace(",", " ")


S = []

# T1 : perimetre
x = ds["exclusions"]
S.append(("perimetre, et ce qui en a ete retire", [
    "| | |", "|---|---|",
    f"| Source | recensement de l'analyse 03 ; **rien de retelecharge** |",
    f"| Variants a >= {ds['etoiles_minimum']} etoiles, classe P ou B | "
    f"{ds['n_variants_apres_filtre']} |",
    # Boucle sur TOUTES les exclusions. Trois clefs etaient listees en dur, et la
    # quatrieme - 684 variants ecartes par le 2e amendement, la seule exclusion qu'une
    # section entiere du pre-enregistrement justifie - etait invisible : le tableau ne
    # bouclait meme pas arithmetiquement (62 620 - 0 - 0 - 0 != 61 936).
    *[f"| {LIBELLES_EXCLUSION.get(k, k)} | {v} |" for k, v in x.items()],
    f"| Variants retenus | **{ds['n_variants_retenus']}** "
    f"({ds['n_pathogene']} pathogenes, {ds['n_benin']} benins) |",
    f"| Genes | **{ds['n_genes']}** |",
    f"| Positions distinctes scorees | {ds['n_positions_distinctes']} |",
    "", "Le controle du residu sauvage vaut 0 sur tout le perimetre, mais **ce zero est "
        "tautologique** : le recensement de l'analyse 03 avait deja filtre sur ce meme "
        "proteome (`01_census03.py:142`), donc ce controle reteste une condition "
        "garantie vraie. Il ne demontre rien sur le choix d'isoforme.",
    # Tous ces chiffres sont LUS dans diagnostic_isoforme.json. Ils y etaient ecrits en
    # dur, ce que 05_verifie_rapport06.py ne peut pas attraper : il verifie qu'un nombre
    # present a une source, jamais qu'il vient vraiment de la.
    "", f"Le vrai chiffre est en amont, mesure par `00_diagnostic_isoforme.py` : "
        f"**{mil(DIAG['n_discordants'])} faux-sens ecartes sur "
        f"{mil(DIAG['n_faux_sens_mappables'])}, soit "
        f"{100 * DIAG['part_discordante']:.2f} %**. Cette discordance est "
        f"**concentree, pas systematique** : "
        f"{mil(DIAG['n_genes_totalement_concordants_n10'])} genes (n >= 10) sont "
        f"parfaitement concordants, tandis que "
        f"{mil(DIAG['concentration']['0.5']['n_genes'])} genes en portent "
        f"{100 * DIAG['concentration']['0.5']['part_de_toute_la_discordance']:.1f} %. "
        f"Les variants discordants sont **ecartes, pas mal scores**. Le risque "
        f"residuel est ailleurs : chez les variants RETENUS vivant dans un gene casse, "
        f"dont le residu sauvage peut correspondre par hasard a la mauvaise position "
        f"({mil(DIAG['exposition_scoring_silencieux']['n_variants_retenus_exposes'])} "
        f"variants, soit "
        f"{100 * DIAG['exposition_scoring_silencieux']['part_des_retenus']:.2f} % des "
        f"retenus a l'echelle de ClinVar entier).",
]))

# T2 : AUROC poolees et H1
L = ["| Predicteur | AUROC poolee | IC 95 % groupe par gene |", "|---|---:|---:|"]
for c in ("score_esm", "score_pos_entropy", "score_gene_null"):
    i = ev["ic95_grappe_gene"][c]
    L.append(f"| {LIB[c]} | {n(ev['auroc_poolee'][c])} | [{n(i[0])} ; {n(i[1])}] |")
h1 = ev["H1"]
L += ["", f"**H1 : {h1['verdict']}.** ESM-2 depasse le null d'identite de gene de "
          f"**{n(h1['delta'])}**, IC [{n(h1['ic95_grappe_gene'][0])} ; "
          f"{n(h1['ic95_grappe_gene'][1])}], marge ±{n(h1['marge'])}. "
          f"{ev['n_genes']} grappes de gene reechantillonnees."]
S.append(("AUROC poolee et H1, la comparaison au vrai adversaire", L))

# T3 : H2 heterogeneite
L = ["| Minimum par classe | Genes evaluables | Mediane | Etendue | Etendue nulle | I² "
     "| p du Q | Verdict |", "|---:|---:|---:|---:|---:|---:|---:|---|"]
for k, v in ev["H2"].items():
    if not v.get("evaluable", True):
        # une profondeur non evaluable est DITE, pas omise en silence
        L.append(f"| >= {k} | {v.get('n_genes_a_variance_non_nulle', 0)} | - | - | - "
                 f"| - | - | non evaluable : {v.get('motif', '')} |")
        continue
    L.append(f"| >= {k} | **{v['n_genes_evaluables']}** | {n(v['mediane'])} "
             f"| {n(v['etendue'])} | {n(v['etendue_nulle_mediane'])} "
             f"| {n(v['I2'], 3)} | {n(v['p_Q_monte_carlo'])} "
             f"| **{v['verdict']}** |")
p20 = ev["H2"]["20"]
if not p20.get("evaluable", True):
    L += ["", f"La profondeur principale (>= 20 par classe) est **non evaluable** sur ce "
              f"jeu : {p20.get('motif', '')}. H3 et H5 en dependent et ne sont donc pas "
              f"rendues."]
    S.append(("H2 heterogeneite", L))
    (RESULTS / "tables06.md").write_text(
        "\n".join(f"## {t}\n\n" + "\n".join(c) + "\n" for t, c in S),
        encoding="utf-8")
    print("tables06.md ecrit (profondeur principale non evaluable)")
    raise SystemExit(0)
L += ["", f"Le rapport 01 ne disposait que de **6** genes evaluables ; il y en a "
          f"**{p20['n_genes_evaluables']}** ici. Son H2 comparait une etendue a un seuil "
          "de 0,15 que rien ne calibrait ; cette version-ci donne le Q de Cochran, son I² "
          "et la distribution nulle de l'etendue."]
S.append(("H2, l'heterogeneite entre genes, correctement outillee", L))

# T4 : H3 generalisation
h3 = ev["H3"]
S.append(("H3, le panel du rapport 01 se generalise-t-il ?", [
    "| | |", "|---|---|",
    f"| Genes du panel retrouves | {', '.join(h3['genes_panel_retrouves'])} |",
    f"| Mediane intra-gene du panel | {n(h3['mediane_panel'])} |",
    f"| Mediane sur les {p20['n_genes_evaluables']} genes evaluables | "
    f"{n(h3['mediane_tous_evaluables'])} |",
    f"| Ecart | **{n(h3['ecart'])}** (marge ±{n(h3['marge'])}) |",
    f"| Verdict | **{h3['verdict']}** |",
]))

# T5 : H4 et H5
h4, h5 = ev["H4"], ev["H5"]
S.append(("H4 et H5", [
    "| # | Mesure | Valeur | Lecture |", "|---|---|---:|---|",
    f"| **H4** | entropie de position − log-odds, poolee | {n(h4['delta'])} "
    f"| IC [{n(h4['ic95_grappe_gene'][0])} ; {n(h4['ic95_grappe_gene'][1])}]. "
    "**Ablation emboitee** : ne tranche pas seule. Version non emboitee dans "
    "l'analyse 05 |",
    f"| **H5** | Spearman prevalence du gene / AUROC intra-gene, sur "
    f"{h5['n_genes']} genes | {n(h5['spearman'])} "
    f"| p = {n(h5['p_permutation'])} par permutation. Seuils "
    f"{n(h5['seuils']['suit_la_composition'], 2)} / "
    f"{n(h5['seuils']['n_explique_pas'], 2)} → **{h5['verdict']}** |",
]))

if ev3:
    S.append(("controle de taille : le 3B change-t-il un verdict ?", [
        "| # | 650M | 3B | Meme verdict ? |", "|---|---|---|---|",
        f"| H1 | {ev['H1']['verdict']} | {ev3['H1']['verdict']} "
        f"| {'**oui**' if ev['H1']['verdict'] == ev3['H1']['verdict'] else '**NON**'} |",
        f"| H2 (>= 20) | {ev['H2']['20']['verdict']} | {ev3['H2']['20']['verdict']} "
        f"| {'**oui**' if ev['H2']['20']['verdict'] == ev3['H2']['20']['verdict'] else '**NON**'} |",
        f"| H3 | {ev['H3']['verdict']} | {ev3['H3']['verdict']} "
        f"| {'**oui**' if ev['H3']['verdict'] == ev3['H3']['verdict'] else '**NON**'} |",
        f"| H5 | {ev['H5']['verdict']} | {ev3['H5']['verdict']} "
        f"| {'**oui**' if ev['H5']['verdict'] == ev3['H5']['verdict'] else '**NON**'} |",
    ]))

out = ["<!-- Genere par scripts/04_tables06.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables06.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables06.md ({len(S)} tableaux)")
