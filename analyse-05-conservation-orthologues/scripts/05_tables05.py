"""Tableaux du rapport 05, tous depuis results/*.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths05 import RESULTS  # noqa: E402

cons = json.loads((RESULTS / "construction_conservation.json").read_text(encoding="utf-8"))
comp = json.loads((RESULTS / "comparaison05.json").read_text(encoding="utf-8"))
red = json.loads((RESULTS / "redondance05.json").read_text(encoding="utf-8"))
prov = json.loads((RESULTS / "provenance05.json").read_text(encoding="utf-8"))
marge = json.loads((RESULTS / "marge_equivalence.json").read_text(encoding="utf-8"))

LIB = {"score_esm": "ESM-2 650M, log-odds masque",
       "score_pos_entropy": "ESM-2, entropie de position (ablation emboitee)",
       "score_gene_null": "null d'identite de gene",
       "cons_jsd": "conservation JSD (orthologues)",
       "cons_entropie": "entropie de colonne (orthologues)",
       "cons_freq_mutant": "frequence du mutant dans la colonne (orthologues)"}
VERDICT = {"equivalence": "**equivalence**", "le premier apporte": "**le premier apporte**",
           "le second apporte": "**le second apporte**", "indetermine": "**indetermine**"}


def n(x, d=4):
    return f"{x:,.{d}f}".replace(",", " ").replace(".", ",")


S = []
P = comp["seuils"][str(comp["seuil_profondeur_primaire"])]

# T1 : provenance
g = prov["genes"]
S.append(("provenance de l'ensemble d'orthologues", [
    "| | |", "|---|---|",
    f"| Source | Ensembl Compara, release **{prov['ensembl_releases'][0]}** "
    f"(REST {prov['ensembl_rest_version']}) |",
    f"| Genes interroges | {len(g)} |",
    f"| Orthologues, mediane par gene | "
    f"{sorted(x['n_homologies'] for x in g.values())[len(g) // 2]} |",
    f"| Especes, mediane par gene | "
    f"{sorted(x['n_especes'] for x in g.values())[len(g) // 2]} |",
    "| Selection d'especes | **aucune** : tous les orthologues rendus sont retenus |",
    f"| Genes retenus apres la regle de concordance | "
    f"**{len(cons['genes_retenus'])}** sur {len(cons['genes_panel'])} |",
    f"| Genes exclus | {', '.join(f'**{k}** ({v.split(' :')[0]})' for k, v in cons['genes_exclus'].items()) or 'aucun'} |",
    f"| Variants scores (profondeur de colonne >= {comp['seuil_profondeur_primaire']}) | "
    f"**{P['n_variants']}** ({P['n_pathogene']} pathogenes, {P['n_benin']} benins) |",
]))

# T2 : AUROC poolees
L = ["| Predicteur | Exterieur a ESM-2 ? | AUROC poolee |", "|---|---|---:|"]
for c in ("score_esm", "cons_entropie", "cons_jsd", "score_pos_entropy",
          "cons_freq_mutant", "score_gene_null"):
    ext = "**oui**" if c.startswith("cons_") else ("—" if c == "score_gene_null" else "non")
    L.append(f"| {LIB[c]} | {ext} | {n(P['auroc'][c])} |")
S.append(("AUROC poolee de chaque predicteur", L))

# T3 : tests d'equivalence
L = [f"| # | Comparaison | Delta | IC 95 % groupe par gene | Marge | Verdict |",
     "|---|---|---:|---:|---:|---|"]
for k, v in P["comparaisons"].items():
    L.append(f"| **{k}** | {v['libelle']} | {n(v['delta'])} "
             f"| [{n(v['ic95_grappe_gene'][0])} ; {n(v['ic95_grappe_gene'][1])}] "
             f"| ±{n(v['marge'])} | {VERDICT[v['verdict']]} |")
L += ["", f"Marge d'equivalence **{n(marge['MARGE_EQUIVALENCE_AUROC'])}**, derivee avant "
          f"tout calcul de {n(marge['delta_faux_positifs_juge_perceptible'], 2)} de taux "
          f"de faux positifs a {n(marge['sensibilite_fixee'], 2)} de sensibilite."]
S.append(("tests d'equivalence, profondeur de colonne >= 20", L))

# T4 : sensibilite a la profondeur de colonne
L = ["| Profondeur minimale | Variants | H1 delta | H1 IC 95 % | H1 verdict |",
     "|---:|---:|---:|---:|---|"]
for s_, b in comp["seuils"].items():
    h1 = b["comparaisons"]["H1"]
    L.append(f"| {s_} | {b['n_variants']} | {n(h1['delta'])} "
             f"| [{n(h1['ic95_grappe_gene'][0])} ; {n(h1['ic95_grappe_gene'][1])}] "
             f"| {VERDICT[h1['verdict']]} |")
S.append(("sensibilite au seuil de profondeur de colonne", L))

# T5 : H5 redondance
h5, hg = red["H5_poolee"], red["H5_par_gene"]
S.append(("H5, redondance entre le signal positionnel d'ESM-2 et la conservation", [
    "| | |", "|---|---|",
    f"| Spearman poolee | **{n(h5['spearman'])}** |",
    f"| IC 95 % groupe par gene | [{n(h5['ic95_grappe_gene'][0])} ; "
    f"{n(h5['ic95_grappe_gene'][1])}] |",
    f"| Seuils pre-enregistres | >= {n(red['seuils_pre_enregistres']['redondance_large'], 2)} "
    f"redondance large ; <= {n(red['seuils_pre_enregistres']['mesures_differentes'], 2)} "
    f"mesures differentes |",
    f"| Etendue entre genes | {n(hg['etendue'])} |",
    f"| Etendue mediane sous homogeneite | {n(hg['etendue_nulle_mediane'])} |",
    f"| p de l'etendue | **{n(hg['p_etendue'])}** |",
]))

# T6 : intra-gene
ig = red["intra_gene"]
L = ["| Predicteur | Mediane intra-gene | Etendue |", "|---|---:|---:|"]
for c in ("score_esm", "cons_entropie", "cons_jsd", "score_pos_entropy",
          "cons_freq_mutant"):
    v = ig["predicteurs"][c]
    L.append(f"| {LIB[c]} | {n(v['mediane'])} | {n(v['etendue'])} |")
L += ["", f"Sur les {len(ig['genes_evaluables'])} genes evaluables : "
          f"{', '.join(ig['genes_evaluables'])}."]
S.append(("AUROC intra-gene sur les genes evaluables", L))

out = ["<!-- Genere par scripts/05_tables05.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables05.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables05.md ({len(S)} tableaux)")
