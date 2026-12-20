"""Tableaux de la correction post-publication du rapport 01, depuis results/*.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import RESULTS  # noqa: E402

het = json.loads((RESULTS / "heterogeneite.json").read_text())
gra = json.loads((RESULTS / "bootstrap_grappe.json").read_text())
def _metrics(nom, court):
    f = RESULTS / f"metrics_{nom}.json"
    if not f.exists():
        raise SystemExit(
            f"{f.name} absent : le modele {court} n'a pas ete evalue. "
            f"Lancer 05_evaluate.py, ou retirer ce modele de la table.")
    return json.loads(f.read_text())


m650 = _metrics("esm2_t33_650M_UR50D", "650M")

LIB = {"score_esm": "ESM-2 (log-odds masque)",
       "score_pos_entropy": "entropie de position (ablation)",
       "score_blosum62": "BLOSUM62", "score_grantham": "Grantham",
       "score_hydropathy": "hydrophobicite"}


def n(x, d=4):
    return f"{x:,.{d}f}".replace(",", " ").replace(".", ",")


S = []


def tab(titre, lignes):
    S.append((titre, lignes))


# --- A. le seuil de H2 n'etait pas calibre ---
b650 = het["modeles"]["650M"]["predicteurs"]
b3b = het["modeles"]["3B"]["predicteurs"]
ORDRE = ["score_esm", "score_pos_entropy", "score_hydropathy", "score_blosum62",
         "score_grantham"]
L = ["| Predicteur | Etendue, 650M | Etendue, 3B | Franchit le seuil 0,15 ? |",
     "|---|---:|---:|---|"]
franchissent = []
for p in ORDRE:
    v, w = b650[p], b3b[p]
    ou = [c for c, x in (("650M", v), ("3B", w))
          if x["franchit_le_seuil_pre_enregistre"]]
    if ou:
        franchissent.append(p)
    L.append(f"| {LIB[p]} | {n(v['etendue_observee'])} | {n(w['etendue_observee'])} "
             f"| {('**oui**, a ' + ' et '.join(ou)) if ou else 'non'} |")
naifs = [x for x in franchissent if x != "score_esm"]
L += ["", f"**{len(naifs)} des {len(ORDRE) - 1} predicteurs naifs franchissent le seuil** "
          "sur le meme jeu de 6 genes "
          f"({', '.join(LIB[x].split(' (')[0] for x in naifs)}). Personne ne soutiendrait "
          "que BLOSUM62 ou Grantham mesurent une performance « homogene entre genes » : "
          "le seuil ne separait donc pas ce qu'il pretendait separer."]
tab("le seuil pre-enregistre de H2 n'etait pas calibre", L)

# --- B. distribution nulle de l'etendue, et vrai test ---
L = ["| Modele | Etendue observee | Etendue mediane sous homogeneite | IC 95 % du nul "
     "| p | I² | p du Q de Cochran |", "|---|---:|---:|---:|---:|---:|---:|"]
for court in ("650M", "3B"):
    v = het["modeles"][court]["predicteurs"]["score_esm"]
    L.append(f"| ESM-2 {court} | {n(v['etendue_observee'])} "
             f"| {n(v['etendue_nulle_mediane'])} "
             f"| [{n(v['etendue_nulle_ic95'][0])} ; {n(v['etendue_nulle_ic95'][1])}] "
             f"| {n(v['p_etendue_superieure_au_nul'])} | {n(v['I2'], 3)} "
             f"| {n(v['p_Q_monte_carlo'])} |")
L += ["", "Le nul simule des genes qui ne different **pas**, chacun avec sa propre "
          "variance d'echantillonnage. **L'etendue observee a 650M est superieure a la "
          "mediane du nul**, pas inferieure : 0,0895 est ce que l'homogeneite produit "
          "deja, et un peu plus. Le raisonnement « 0,089 < 0,15 donc homogene » etait "
          "donc faux dans son principe meme."]
tab("distribution nulle de l'etendue, et test d'heterogeneite", L)

# --- C. IC par grappe de gene contre IC par etiquette ---
L = ["| Quantite | IC 95 % par etiquette (publie) | Largeur | IC 95 % par grappe de gene "
     "| Largeur |", "|---|---:|---:|---:|---:|"]
pe = m650["pooled"]["score_esm"]
gg = gra["modeles"]["650M"]
ic = gg["predicteurs"]["score_esm"]["ic95_grappe_gene"]
L.append(f"| AUROC poolee ESM-2 650M | [{n(pe['ci_low'])} ; {n(pe['ci_high'])}] "
         f"| {n(pe['ci_high'] - pe['ci_low'])} | [{n(ic[0])} ; {n(ic[1])}] "
         f"| **{n(ic[1] - ic[0])}** |")
for cle, lab, dp in (("H3_esm_moins_meilleure_base", "H3 : ESM − meilleure base naive",
                      "esm_moins_score_blosum62"),
                     ("H4_esm_moins_null_identite_gene", "H4 : ESM − null d'identite",
                      "esm_moins_score_gene_null"),
                     ("H5_esm_moins_entropie_position", "H5 : ESM − entropie de position",
                      "esm_moins_score_pos_entropy")):
    d = gg["deltas"][cle]
    o = m650["deltas_pooled"][dp]
    L.append(f"| {lab} | [{n(o['ci_low'])} ; {n(o['ci_high'])}] "
             f"| {n(o['ci_high'] - o['ci_low'])} "
             f"| [{n(d['ic95_grappe_gene'][0])} ; {n(d['ic95_grappe_gene'][1])}] "
             f"| **{n(d['ic95_grappe_gene'][1] - d['ic95_grappe_gene'][0])}** |")
L += ["", f"{gg['n_genes_reechantillonnes']} genes reechantillonnes avec remise. "
          "Les IC publies traitaient 2 002 variants comme independants ; ce travail "
          "etablit pourtant lui-meme que l'identite de gene porte 0,800 d'AUROC a elle "
          "seule."]
tab("intervalles de confiance : par etiquette contre par grappe de gene", L)

# --- D. ce que la correction change aux verdicts ---
d3 = gg["deltas"]["H3_esm_moins_meilleure_base"]
d4 = gg["deltas"]["H4_esm_moins_null_identite_gene"]
d5 = gg["deltas"]["H5_esm_moins_entropie_position"]
tab("ce que la correction change aux verdicts",
    ["| # | Verdict publie | Ce que la correction change |", "|---|---|---|",
     "| H1 | atteint | **inchange** : la borne basse par grappe reste au-dessus de 0,80 |",
     "| **H2** | **rejetee** | **le verdict tient sur son seuil, mais sa lecture etait "
     "fausse.** Le seuil n'etait pas calibre, et les vrais tests ne soutiennent pas "
     f"l'homogeneite : a 3B, I² = {n(het['modeles']['3B']['predicteurs']['score_esm']['I2'], 3)} "
     f"et p = {n(het['modeles']['3B']['predicteurs']['score_esm']['p_Q_monte_carlo'])} "
     "**soutiennent l'heterogeneite** |",
     f"| H3 | atteint | **inchange** : IC par grappe [{n(d3['ic95_grappe_gene'][0])} ; "
     f"{n(d3['ic95_grappe_gene'][1])}], toujours au-dessus de 0,10 |",
     f"| **H4** | atteint | **fragilise** : la borne basse par grappe tombe a "
     f"{n(d4['ic95_grappe_gene'][0])}, **sous le seuil de 0,03**. Le point reste au-dessus, "
     "l'intervalle non |",
     f"| **H5** | **rejetee** | verdict inchange, mais l'ecart n'est **plus distinguable "
     f"de zero** a 650M : IC par grappe [{n(d5['ic95_grappe_gene'][0])} ; "
     f"{n(d5['ic95_grappe_gene'][1])}] |",
     "| H6, H7 | rejetee / atteint | **inchanges** |"])

out = ["<!-- Genere par scripts/10_tables_correction.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"#### Tableau C{i} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables_correction.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables_correction.md ({len(S)} tableaux)")
