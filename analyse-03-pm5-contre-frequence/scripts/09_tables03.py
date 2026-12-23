"""Genere les tableaux du rapport 03 depuis results/*.json, dans l'ordre de lecture."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths03 import RESULTS  # noqa: E402
import provenance  # noqa: E402

census = json.loads((RESULTS / "census03.json").read_text())
filt = json.loads((RESULTS / "filtering03.json").read_text())
comp = json.loads((RESULTS / "composition.json").read_text())
pv = json.loads((RESULTS / "pvaleurs.json").read_text())
h7 = json.loads((RESULTS / "h7_appariement.json").read_text())
sym = json.loads((RESULTS / "symetrie.json").read_text())
frq = json.loads((RESULTS / "frequences_provenance.json").read_text())
tf = json.loads((RESULTS / "test_frequence.json").read_text())

T1, T2 = "tier1_au_moins_1_etoile", "tier2_au_moins_2_etoiles"
NOMS = {T1: "1 etoile et plus (primaire)", T2: "2 etoiles et plus"}
NB, NC = "nul_B_gene_entier", "nul_C_fenetre_25"
CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
LIB_CL = {"P": "pathogene", "B": "benin", "VUS_incertain": "VUS incertain",
          "VUS_conflit": "VUS conflit", "VUS_absent": "VUS sans classement",
          "VUS_total": "**VUS, toutes nuances**"}


# Les mises en forme viennent du module partage, et tout nombre affiche s'enregistre au
# passage dans REGISTRE : c'est lui qui permet, a la fin, de rattacher chaque nombre
# publie a la CLE de results/*.json dont il est la mise en forme. Un nombre calcule a la
# main dans une f-string ne se rattache a rien et arrete ce script.
#
# Deux pieges, et les deux changeraient la valeur enregistree sans changer l'affichage :
#   - la valeur par defaut du n() local etait 0 decimale, elle est de 4 dans le module ;
#     les appels passent donc desormais leur nombre de decimales explicitement ;
#   - pc() du module prend la FRACTION et porte le facteur cent lui-meme, comme la version
#     locale le faisait deja, de sorte que la valeur enregistree reste exactement celle de
#     la cle et qu'aucune transformation n'a a etre devinee a la verification.
REGISTRE = provenance.Registre()
n = REGISTRE.n
pc = REGISTRE.pc


def p_fmt(x):
    return n(x, 4)


S = []


def tab(titre, lignes):
    S.append((titre, lignes))


# 1 — recensement
L = ["| Niveau | Genes | Variants | " + " | ".join(LIB_CL[c] for c in CLASSES) + " |",
     "|---|---:|---:|---:|---:|---:|---:|---:|"]
for t in (T1, T2):
    c = census[t]
    L.append(f"| {NOMS[t]} | {n(c['n_genes'], 0)} | {n(c['n_variants'], 0)} | "
             + " | ".join(n(c["par_classe"][k], 0) for k in CLASSES) + " |")
tab("recensement, VUS inclus", L)

# 2 — journal
LIB = {"00_lignes_brutes": "lignes lues", "01_ligne_tronquee": "ligne tronquee",
       "02_assemblage": "assemblage different de GRCh38",
       "03_type": "type different de single nucleotide variant",
       "04_pas_faux_sens": "pas de notation p.Xaa###Yaa",
       "05_non_sens_ou_synonyme": "non-sens, synonyme ou codon stop",
       "06_faux_sens": "**faux-sens identifies**",
       "07_preuve_nulle": "aucun critere fourni (0 etoile)",
       "08_classe_autre": "assertion hors pathogenicite germinale (classe autre)",
       "09_gene_absent_de_swissprot": "symbole de gene absent de Swiss-Prot",
       "10_position_hors_sequence": "position au-dela de la sequence canonique",
       "11_residu_sauvage_discordant": "residu sauvage discordant avec UniProt",
       "12_retenu_avant_dedup": "**retenus avant deduplication**",
       "13_doublons_fusionnes": "doublons fusionnes (meme substitution)",
       "14_variants_uniques": "**variants faux-sens uniques retenus**"}
tab("journal de filtrage", ["| Etape | Lignes |", "|---|---:|"]
    + [f"| {LIB.get(k, k)} | {n(v, 0)} |" for k, v in sorted(filt["journal"].items())])

# 3 — composition observee brute
L = ["| Classe | Aux positions portant un pathogene | Aux positions n'en portant aucun |",
     "|---|---:|---:|"]
c1 = comp["tiers"][T1]
for k in CLASSES:
    if c1["composition_autres"][k] or c1["composition_positions_sans_P"][k]:
        L.append(f"| {LIB_CL[k]} | {n(c1['composition_autres'][k], 0)} "
                 f"({pc(c1['parts_autres'][k])}) | "
                 f"{n(c1['composition_positions_sans_P'][k], 0)} "
                 f"({pc(c1['parts_positions_sans_P'][k])}) |")
L += ["", f"{n(c1['n_positions_avec_P_et_2_variants'], 0)} positions portent un pathogene et "
          f"au moins deux variants, soit {n(c1['n_autres'], 0)} « autres » substitutions "
          f"apres retrait d'une ancre pathogene par position. "
          f"{n(c1['n_positions_sans_P_et_2_variants'], 0)} positions a deux variants ou plus "
          f"n'en portent aucun."]
tab("composition brute des « autres » substitutions (1 etoile et plus)", L)

# 4 — observe contre attendu (le tableau central)
# La p affichee est UNILATERALE, et sa queue change de cote d'une ligne a l'autre : elle
# est prise du cote ou le ratio s'ecarte de 1. Sans le dire, la colonne donnait l'apparence
# d'une significativite bilaterale sur chaque ligne. Le sens est desormais note en clair,
# « sous » pour la queue basse (ratio < 1) et « sur » pour la queue haute.
L = ["| Classe | Observe | Attendu nul B | obs/att | p unilaterale (queue) "
     "| Attendu nul C (25 residus) | obs/att | p unilaterale (queue) |",
     "|---|---:|---:|---:|---:|---:|---:|---:|"]
for k in CLASSES + ["VUS_total"]:
    b, c = pv["tiers"][T1][NB][k], pv["tiers"][T1][NC][k]
    if b["part_observee"] < 1e-5 and b["part_attendue"] < 1e-5:
        continue
    qb = "sous" if b["ratio"] < 1 else "sur"
    qc = "sous" if c["ratio"] < 1 else "sur"
    pb = b["p_inf"] if b["ratio"] < 1 else b["p_sup"]
    pcc = c["p_inf"] if c["ratio"] < 1 else c["p_sup"]
    L.append(f"| {LIB_CL[k]} | {pc(b['part_observee'])} | {pc(b['part_attendue'])} "
             f"| **{n(b['ratio'], 3)}** | {p_fmt(pb)} ({qb}) | {pc(c['part_attendue'])} "
             f"| **{n(c['ratio'], 3)}** | {p_fmt(pcc)} ({qc}) |")
tab("observe contre attendu sous permutation (1 etoile et plus)", L)

# 5 — meme chose a >= 2 etoiles
L = ["| Classe | Observe | Attendu nul B | obs/att | Attendu nul C | obs/att |",
     "|---|---:|---:|---:|---:|---:|"]
for k in CLASSES + ["VUS_total"]:
    b, c = pv["tiers"][T2][NB][k], pv["tiers"][T2][NC][k]
    if b["part_observee"] < 1e-5 and b["part_attendue"] < 1e-5:
        continue
    L.append(f"| {LIB_CL[k]} | {pc(b['part_observee'])} | {pc(b['part_attendue'])} "
             f"| **{n(b['ratio'], 3)}** | {pc(c['part_attendue'])} "
             f"| **{n(c['ratio'], 3)}** |")
tab("controle a 2 etoiles et plus", L)

# 6 — signatures PM5
L = ["| Mesure | Pathogenes « seconds » | Pathogenes seuls | Rapport | IC 95 % | Seuil |",
     "|---|---:|---:|---:|---:|---:|"]
s, u = c1["pathogenes_seconds"], c1["pathogenes_seuls"]
for lab, kp, kr, kic, seuil in [
        ("part de *Likely pathogenic*", "part_likely_pathogenic",
         "H3_ratio_part_likely_pathogenic", "H3_ic95", ">= 1,20"),
        ("soumetteurs (mediane)", "soumetteurs_median",
         "H4_ratio_soumetteurs_median", "H4_ic95", "<= 0,85"),
        ("part a >= 2 etoiles", "part_au_moins_2_etoiles",
         "H5_ratio_part_2_etoiles", "H5_ic95", "<= 0,90")]:
    fm = (lambda v: n(v, 1)) if "median" in kp else (lambda v: pc(v))
    L.append(f"| {lab} | {fm(s[kp])} | {fm(u[kp])} | **{n(c1[kr], 3)}** "
             f"| [{n(c1[kic][0], 3)} ; {n(c1[kic][1], 3)}] | {seuil} |")
L += ["", f"Effectifs : {n(s['n'], 0)} pathogenes « seconds » (un autre pathogene au meme "
          f"residu) contre {n(u['n'], 0)} pathogenes seuls."]
tab("signatures PM5 : les pathogenes « seconds » reposent-ils sur moins de preuve ?", L)

# 7 — H7
L = ["| Variants a preuve minimale (1 soumetteur, 1 etoile) | n | classes pathogenes "
     "| part |", "|---|---:|---:|---:|"]
for k, lab in [("avec_autre_P", "un **autre** variant du meme residu est pathogene"),
               ("sans_autre_P", "aucun autre variant pathogene au meme residu")]:
    L.append(f"| {lab} | {n(h7[k]['n'], 0)} | {n(h7[k]['n_classes_P'], 0)} "
             f"| {pc(h7[k]['part_P'], 4)} |")
L += [f"| **rapport** | | | **{n(h7['H7_ratio'], 3)}** |", "",
      f"IC 95 % [{n(h7['H7_ic95'][0], 2)} ; {n(h7['H7_ic95'][1], 2)}], bootstrap groupe "
      f"par position sur {n(h7['H7_n_grappes'], 0)} grappes. "
      f"{n(h7['n_variants_preuve_minimale'], 0)} variants sont a preuve minimale, "
      f"{n(h7['n_testables'], 0)} sont testables."]
tab("H7 — l'association survit-elle a l'appariement sur l'attention ?", L)

# 8 — symetrie
L = ["| Contraste | Avec voisin de la meme classe | Sans | Rapport | IC 95 % |",
     "|---|---:|---:|---:|---:|"]
for k, lab in [("P_voisin_P", "etre pathogene, avec un pathogene au meme residu"),
               ("B_voisin_B", "etre benin, avec un benin au meme residu")]:
    c = sym["contrastes"][k]
    L.append(f"| {lab} | {pc(c['part_avec_voisin'], 3)} | {pc(c['part_sans_voisin'], 3)} "
             f"| **{n(c['ratio'], 2)}** | [{n(c['ic95'][0], 2)} ; {n(c['ic95'][1], 2)}] |")
L += ["", f"Asymetrie : le voisinage pathogene est "
          f"**{n(sym['asymetrie_P_sur_B'], 1)} fois** plus predictif que le voisinage "
          f"benin. Descriptif post-hoc, sans verdict (voir le rapport)."]
tab("symetrie du regroupement — descriptif post-hoc", L)

# 9 — verdicts
V = [("H1", "les autres substitutions restent VUS (contrainte)",
      ">= 1,05", n(pv["tiers"][T1][NB]["VUS_total"]["ratio"], 3),
      pv["tiers"][T1][NB]["VUS_total"]["ratio"] >= 1.05),
     ("H2", "enrichissement en pathogenes — *declare non discriminant*",
      ">= 1,50", n(pv["tiers"][T1][NB]["P"]["ratio"], 3),
      pv["tiers"][T1][NB]["P"]["ratio"] >= 1.50),
     ("H3", "PM5 : classement moins ferme", ">= 1,20",
      n(c1["H3_ratio_part_likely_pathogenic"], 3),
      c1["H3_ratio_part_likely_pathogenic"] >= 1.20),
     ("H4", "PM5 : moins de preuve propre", "<= 0,85",
      n(c1["H4_ratio_soumetteurs_median"], 3),
      c1["H4_ratio_soumetteurs_median"] <= 0.85),
     ("H5", "PM5 : niveau de preuve plus bas", "<= 0,90",
      n(c1["H5_ratio_part_2_etoiles"], 3), c1["H5_ratio_part_2_etoiles"] <= 0.90),
     ("H6", "H1 n'est pas un effet regional", ">= 1,05",
      n(pv["tiers"][T1][NC]["VUS_total"]["ratio"], 3),
      pv["tiers"][T1][NC]["VUS_total"]["ratio"] >= 1.05),
     ("H7", "l'association survit a l'appariement sur l'attention", ">= 1,50",
      n(h7["H7_ratio"], 3), h7["H7_ratio"] >= 1.50)]
tab("verdicts pre-enregistres (niveau primaire : 1 etoile et plus)",
    ["| # | Hypothese | Seuil | Mesure | Verdict |", "|---|---|---:|---:|---|"]
    + [f"| **{k}** | {lab} | {se} | **{va}** | {'atteinte' if ok else '**rejetee**'} |"
       for k, lab, se, va, ok in V])

# ---- phase 2 ----
cv = frq["couverture"][T1]
L = ["| Classe | Variants | Portent une frequence rapportee |", "|---|---:|---:|"]
for c in CLASSES:
    if f"n_{c}" in cv:
        L.append(f"| {LIB_CL[c]} | {n(cv[f'n_{c}'], 0)} "
                 f"| {pc(cv[f'part_avec_frequence_{c}'])} |")
L += [f"| **ensemble** | {n(cv['n_variants'], 0)} | **{pc(cv['part_avec_frequence'])}** |",
      "",
      f"Sur les {n(tf['n_vus_testables'], 0)} VUS testables, "
      f"**{pc(tf['H10_part_avec_frequence'])}** portent une frequence : H10 est atteinte, "
      f"la source suffit.",
      "",
      "| Taux d'absence, rapporte a part | Groupe A (residu porteur d'un pathogene) "
      "| Groupe B |", "|---|---:|---:|",
      f"| sans frequence rapportee | {pc(tf['absence']['part_sans_frequence_groupe_A'])} "
      f"| {pc(tf['absence']['part_sans_frequence_groupe_B'])} |"]
tab("couverture de la source et taux d'absence (phase 2)", L)

L = ["| Profondeur de la position | n groupe A | mediane A | n groupe B | mediane B |",
     "|---|---:|---:|---:|---:|"]
for s2 in tf["par_strate"]:
    # La profondeur est un LIBELLE de strate, pas toujours un nombre : « 2 » passe par le
    # registre et se rattache a sa cle, « 5-6 » est une borne et reste tel quel — int()
    # leverait. Le verificateur rattache ces libelles a leur cle par citation de texte.
    prof = s2["profondeur"]
    L.append(f"| {n(int(prof), 0) if prof.isdigit() else prof} variants "
             f"| {n(s2['n_A'], 0)} | {s2['mediane_A']:.0e} "
             f"| {n(s2['n_B'], 0)} | {s2['mediane_B']:.0e} |")
L += ["", f"Strate ecartee : {tf['strates_exclues'][0]['profondeur']} variants, "
          f"{tf['strates_exclues'][0]['raison']}. "
          f"{n(tf['n_avec_frequence_dans_strates_retenues'], 0)} variants a frequence sont "
          f"retenus sur {n(tf['n_avec_frequence_total'], 0)}."]
tab("frequences par strate de profondeur (phase 2)", L)

# Le verdict d'une hypothese a IC se lit sur l'INTERVALLE, pas sur le point. Les clefs
# H8_atteinte / H9_atteinte de test_frequence.json comparent le point estime au seuil et
# rendent donc « rejetee » ou « atteinte » la ou l'intervalle, lui, ne tranche pas. Le
# rapport porte la requalification depuis la relecture ; ce tableau la portait pas, si
# bien que results/tables03.md contredisait le rapport qu'il sert a produire.
def verdict_ic(valeur, ic, seuil, sens):
    """sens = '>=' : l'hypothese demande valeur >= seuil ; '<=' : l'inverse."""
    franchit = ic[1] > seuil if sens == ">=" else ic[0] < seuil
    atteint = valeur >= seuil if sens == ">=" else valeur <= seuil
    if atteint and not franchit:
        return "atteinte"
    if not atteint and not franchit:
        return "**rejetee**"
    mot = "franchit" if sens == ">=" else "depasse"
    return f"**non tranchee** (l'IC {mot} le seuil)"


tab("verdicts de la phase 2",
    ["| # | Mesure | Seuil | Valeur | IC 95 % | Verdict |",
     "|---|---|---:|---:|---:|---|",
     f"| **H10** | part des VUS portant une frequence | >= 0,10 "
     f"| **{n(tf['H10_part_avec_frequence'], 4)}** | — "
     f"| {'atteinte' if tf['H10_atteinte'] else '**rejetee**'} |",
     f"| **H8** | P(un VUS du groupe A est plus rare qu'un du groupe B), intra-strate "
     f"| >= 0,60 | **{n(tf['H8_proba_A_plus_rare'], 4)}** "
     f"| [{n(tf['H8_ic95'][0], 4)} ; {n(tf['H8_ic95'][1], 4)}] "
     f"| {verdict_ic(tf['H8_proba_A_plus_rare'], tf['H8_ic95'], 0.60, '>=')} |",
     f"| **H9** | rapport des medianes A / B | <= 0,50 "
     f"| **{n(tf['H9_rapport_medianes'], 4)}** "
     f"| [{n(tf['H9_ic95'][0], 4)} ; {n(tf['H9_ic95'][1], 4)}] "
     f"| {verdict_ic(tf['H9_rapport_medianes'], tf['H9_ic95'], 0.50, '<=')} |"])

# Une grandeur derivee que la PROSE du rapport cite sans qu'aucun tableau l'affiche : le
# nombre de variants exprime en millions, « 2,3 millions », dans la section Reproduire.
# Arrondi a la main, il ne se rattachait a aucune cle, et un ordre de grandeur n'est pas
# pour autant une constante : on le persiste, pour que le verificateur le recalcule depuis
# le recensement au lieu de l'accepter sur parole. S'il changeait, le controle le verrait.
(RESULTS / "derives_rapport03.json").write_text(json.dumps({
    "_lisez_moi": "Grandeurs derivees citees par la PROSE du rapport et par aucun "
                  "tableau, calculees ici depuis census03.json pour qu'elles aient une "
                  "cle a verifier.",
    "n_variants_tier1_en_millions": census[T1]["n_variants"] / 1e6,
}, ensure_ascii=False, indent=2), encoding="utf-8")

out = ["<!-- Genere par scripts/09_tables03.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables03.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables03.md ({len(S)} tableaux)")
for k2, v2 in [("H8", tf["H8_atteinte"]), ("H9", tf["H9_atteinte"]),
               ("H10", tf["H10_atteinte"])]:
    print(f"  {k2:4s} {'atteinte' if v2 else 'REJETEE'}")
for k, lab, se, va, ok in V:
    print(f"  {k} {va:>10s}  seuil {se:>7s}  {'atteinte' if ok else 'REJETEE'}")

# Rattache chaque nombre affiche a sa cle, et ARRETE si l'un d'eux ne s'y rattache pas :
# une grandeur derivee affichee sans etre persistee n'est pas re-derivable, et la publier
# reviendrait a demander qu'on la croie sur parole.
provenance.ecris_manifeste(REGISTRE, RESULTS, RESULTS / "tables03.md",
                           "manifeste_nombres03.json", "03")
