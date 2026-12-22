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
# Compte par taille, et non en union des deux : une phrase qui additionne les deux tailles
# sans le dire laisse croire que le franchissement vaut sur le modele primaire.
comparaison = [x for x in ORDRE if x != "score_esm"]
a650 = [x for x in comparaison if b650[x]["franchit_le_seuil_pre_enregistre"]]
a3b = [x for x in comparaison if b3b[x]["franchit_le_seuil_pre_enregistre"]]
L += ["", f"**{len(a650)} des {len(comparaison)} predicteurs de comparaison franchissent "
          f"le seuil a 650M**, le modele primaire pre-enregistre "
          f"({', '.join(LIB[x].split(' (')[0] for x in a650)}), **et {len(a3b)} a 3B** "
          f"({', '.join(LIB[x].split(' (')[0] for x in a3b)}), sur le meme jeu de 6 genes. "
          "L'entropie de position n'est pas un predicteur « naif » mais une **ablation** du "
          "modele teste, dont elle n'est pas independante. Cela ne change pas l'argument : "
          "personne ne soutiendrait que BLOSUM62 ou Grantham mesurent une performance "
          "« homogene entre genes », et le seuil ne separait donc pas ce qu'il pretendait "
          "separer."]
tab("le seuil pre-enregistre de H2 n'etait pas calibre", L)

# --- B. distribution nulle de l'etendue, et vrai test ---
L = ["| Modele | Etendue observee | Etendue mediane sous homogeneite | IC 95 % du nul "
     "| p | I² | p du Q de Cochran |", "|---|---:|---:|---:|---:|---:|---:|"]
# Les cinq predicteurs, et pas seulement ESM-2 : le tableau C1 tire argument du
# franchissement du seuil par BLOSUM62 et Grantham, donc leurs propres tests doivent
# etre lisibles ici. N'en montrer que deux lignes sur dix laissait le lecteur sans le
# moyen de verifier l'argument de C1.
def ligne(lib, v):
    L.append(f"| {lib} | {n(v['etendue_observee'])} "
             f"| {n(v['etendue_nulle_mediane'])} "
             f"| [{n(v['etendue_nulle_ic95'][0])} ; {n(v['etendue_nulle_ic95'][1])}] "
             f"| {n(v['p_etendue_superieure_au_nul'])} | {n(v['I2'], 3)} "
             f"| {n(v['p_Q_monte_carlo'])} |")


# ESM-2 et son ablation dependent du modele : une ligne par taille. Les trois predicteurs
# naifs n'en dependent pas — les afficher deux fois laisserait croire le contraire.
for p in ("score_esm", "score_pos_entropy"):
    for court in ("650M", "3B"):
        ligne(f"{LIB[p].split(' (')[0]}, {court}", het["modeles"][court]["predicteurs"][p])
for p in ("score_hydropathy", "score_blosum62", "score_grantham"):
    a, b = (het["modeles"][c]["predicteurs"][p] for c in ("650M", "3B"))
    assert a["etendue_observee"] == b["etendue_observee"], (
        f"{p} differe entre les deux tailles : il faut une ligne par taille")
    ligne(f"{LIB[p].split(' (')[0]} (independant du modele)", a)
L += ["", "Le nul simule des genes qui ne different **pas**, chacun avec sa propre "
          "variance d'echantillonnage. **L'etendue observee a 650M est superieure a la "
          "mediane du nul**, pas inferieure : 0,0895 est ce que l'homogeneite produit "
          "deja, et un peu plus. Le raisonnement « 0,089 < 0,15 donc homogene » etait "
          "donc faux dans son principe meme.",
      "", "**Ce que les lignes des predicteurs de comparaison ajoutent**, et qui n'etait "
          "pas montre jusqu'au 2026-12-22 : BLOSUM62 et Grantham ne franchissent pas le "
          "seuil par accident. Leur Q de Cochran est significatif (p = 0,0028 et p = "
          "0,0119), c'est-a-dire que leur performance est **reellement heterogene entre "
          "genes**. Le seuil de 0,15 ne produisait donc pas un faux positif sur eux ; il "
          "signalait une heterogeneite qui existe, pour des predicteurs dont personne "
          "n'attend une performance homogene. L'argument de C1 reste que le seuil ne "
          "separait pas ce qu'il pretendait separer, mais la raison en est que "
          "l'heterogeneite entre genes est la regle sur ce jeu, et non que le seuil se "
          "trompait."]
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
