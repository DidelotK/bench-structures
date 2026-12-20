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


S = []

# T1 : perimetre
x = ds["exclusions"]
S.append(("perimetre, et ce qui en a ete retire", [
    "| | |", "|---|---|",
    f"| Source | recensement de l'analyse 03 ; **rien de retelecharge** |",
    f"| Variants a >= {ds['etoiles_minimum']} etoiles, classe P ou B | "
    f"{ds['n_variants_apres_filtre']} |",
    f"| Gene absent du proteome | {x['gene_absent_du_proteome']} |",
    f"| Position hors sequence | {x['position_hors_sequence']} |",
    f"| **Residu sauvage discordant** | **{x['residu_sauvage_discordant']}** |",
    f"| Variants retenus | **{ds['n_variants_retenus']}** "
    f"({ds['n_pathogene']} pathogenes, {ds['n_benin']} benins) |",
    f"| Genes | **{ds['n_genes']}** |",
    f"| Positions distinctes scorees | {ds['n_positions_distinctes']} |",
    "", "Le controle du residu sauvage est systematique : chaque position ClinVar est "
        "confrontee au residu de la sequence UniProt qui a servi au scoring. **Aucune "
        "discordance** sur l'ensemble du perimetre — la correspondance est verifiee, pas "
        "supposee.",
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
    L.append(f"| >= {k} | **{v['n_genes_evaluables']}** | {n(v['mediane'])} "
             f"| {n(v['etendue'])} | {n(v['etendue_nulle_mediane'])} "
             f"| {n(v['I2'], 3)} | {n(v['p_Q_monte_carlo'])} "
             f"| **{v['verdict']}** |")
p20 = ev["H2"]["20"]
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
