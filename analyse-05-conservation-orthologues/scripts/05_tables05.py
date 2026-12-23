"""Tableaux du rapport 05, tous depuis results/*.json."""
import json
from statistics import median
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths05 import RESULTS  # noqa: E402
import provenance  # noqa: E402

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


# La mise en forme vient du module partage, et tout nombre affiche s'enregistre au
# passage dans REGISTRE : c'est ce registre qui permet, a la fin, de rattacher chaque
# nombre publie a la cle de results/*.json dont il est la mise en forme. Un nombre
# calcule a la main dans une f-string ne se rattache a rien et arrete ce script.
REGISTRE = provenance.Registre()
n = REGISTRE.n


S = []
P = comp["seuils"][str(comp["seuil_profondeur_primaire"])]

# T1 : provenance
g = prov["genes"]

# Les deux medianes sont des grandeurs derivees : on les persiste, pour qu'un verificateur
# puisse les retrouver dans results/ au lieu de devoir les accepter sur parole.
MED_ORTHO = median(x["n_homologies"] for x in g.values())
MED_ESP = median(x["n_especes"] for x in g.values())
(RESULTS / "derives_tables05.json").write_text(json.dumps({
    "_lisez_moi": "Grandeurs derivees publiees dans les tableaux, calculees par "
                  "05_tables05.py depuis provenance05.json. Elles portent sur les 14 genes "
                  "INTERROGES, exclusion comprise, et non sur les 13 retenus.",
    "n_genes_interroges": len(g),
    "mediane_orthologues_par_gene_interroge": MED_ORTHO,
    "mediane_especes_par_gene_interroge": MED_ESP,
    # Affiche par le dernier tableau, donc persiste : une grandeur derivee qu'on affiche
    # sans l'ecrire nulle part n'est pas re-derivable, et le registre de provenance
    # l'arrete.
    "n_genes_evaluables_intra_gene": len(red["intra_gene"]["genes_evaluables"]),
}, ensure_ascii=False, indent=2), encoding="utf-8")
S.append(("provenance de l'ensemble d'orthologues", [
    "| | |", "|---|---|",
    f"| Source | Ensembl Compara, release **{n(prov['ensembl_releases'][0], 0)}** "
    f"(REST {n(prov['ensembl_rest_version'], 0)}) |",
    f"| Genes interroges | {n(len(g), 0)} |",
    # median() et non sorted(...)[len // 2] : sur un effectif pair, l'indice len // 2
    # rend la borne haute des deux valeurs centrales et non leur moyenne. Sur les 14
    # genes interroges il publiait 216 (la 8e plus petite) au lieu de 210.
    f"| Orthologues, mediane par gene interroge | {n(MED_ORTHO, 0)} |",
    f"| Especes, mediane par gene interroge | {n(MED_ESP, 0)} |",
    "| Selection d'especes | **aucune** : tous les orthologues rendus sont retenus |",
    f"| Genes retenus apres la regle de concordance | "
    f"**{n(len(cons['genes_retenus']), 0)}** sur {n(len(cons['genes_panel']), 0)} |",
    f"| Genes exclus | {', '.join(f'**{k}** ({v.split(' :')[0]})' for k, v in cons['genes_exclus'].items()) or 'aucun'} |",
    f"| Variants scores (profondeur de colonne >= {n(comp['seuil_profondeur_primaire'], 0)}) | "
    f"**{n(P['n_variants'], 0)}** ({n(P['n_pathogene'], 0)} pathogenes, {n(P['n_benin'], 0)} benins) |",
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

# T4 : sensibilite a la profondeur de colonne.
# Les CINQ comparaisons aux trois profondeurs, et non la seule H1 : QUESTION-05.md
# s'engage a ce que « tout est recalcule a 10 et a 40, et les trois valeurs sont
# rapportees ». N'en publier qu'une cinquieme contredisait la regle ecrite.
L = ["| Profondeur minimale | Variants | # | Delta | IC 95 % groupe par gene | Verdict |",
     "|---:|---:|---|---:|---:|---|"]
for s_, b in comp["seuils"].items():
    for i, (cle, c) in enumerate(b["comparaisons"].items()):
        L.append(f"| {n(int(s_), 0) if i == 0 else ''} | {n(b['n_variants'], 0) if i == 0 else ''} "
                 f"| **{cle}** | {n(c['delta'])} "
                 f"| [{n(c['ic95_grappe_gene'][0])} ; {n(c['ic95_grappe_gene'][1])}] "
                 f"| {VERDICT[c['verdict']]} |")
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
L += ["", f"Sur les {n(len(ig['genes_evaluables']), 0)} genes evaluables : "
          f"{', '.join(ig['genes_evaluables'])}."]
S.append(("AUROC intra-gene sur les genes evaluables", L))

out = ["<!-- Genere par scripts/05_tables05.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables05.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables05.md ({len(S)} tableaux)")

# Rattache chaque nombre affiche a sa cle, et ARRETE si l'un d'eux ne s'y rattache pas.
provenance.ecris_manifeste(REGISTRE, RESULTS, RESULTS / "tables05.md",
                           "manifeste_nombres05.json", "05")
