"""Genere les tableaux du rapport 03 depuis des CLES NOMMEES de results/*.json.

CE QUI A CHANGE, ET POURQUOI
===========================
Ce script passait a `provenance.Registre` la VALEUR d'un nombre, et
`provenance.ecris_manifeste` cherchait ensuite, apres coup, les cles de results/*.json qui
reproduisent le nombre affiche. La provenance etait donc un ENSEMBLE DE CANDIDATS, et le
controle passait des qu'UNE cle reproduisait le rendu, fut-ce par coincidence de chiffres.
Sur ce rapport la faiblesse avait deja coute : la section 11 ecrivait « 23,20 % » la ou la
cle vaut 23,22 %, et l'ancien controle l'acceptait parce que « 23,2 » existait ailleurs.

Desormais ce script RECOIT le chemin de la cle et lit la valeur a travers lui : c'est ce
chemin-la qui part au manifeste. Le motif `FICHIER("chemin", "de", "cle", mef="n:3")`
remplace `n(valeur, 3)`. Voir `provenance_declaree.py`, a cote de ce script.

TROIS POINTS PROPRES A CETTE ANALYSE
====================================
1. Les seuils de la PHASE 2 sont persistes (`test_frequence.json:seuils`) : ils sont lus a
   leur cle, et non recopies. Ceux de la phase 1 ne le sont pas — QUESTION.md les fige en
   texte, avant tout comptage — et sont donc declares en constantes AVEC LEUR MOTIF. Ils
   etaient jusqu'ici ecrits en clair dans les f-strings du tableau des verdicts, c'est-a-dire
   affiches sans qu'aucun controle ne les regarde : l'ancien mecanisme cherchait des cles
   pour ce que le REGISTRE avait vu passer, pas pour ce que le fichier affiche.
2. Les medianes de frequence sont rendues en notation scientifique, que
   `../../scripts/provenance.py` ne porte pas. Elles passent par la mise en forme `exp:0`
   de `provenance_declaree`, declaree a part dans le manifeste et recontrolee par le
   verificateur avec une seconde implementation. Elles echappaient jusqu'ici completement
   au registre.
3. Les libelles de strate de profondeur sont des CHAINES de results/ (« 2 », « 5-6 »,
   « 7+ ») : ils sont declares comme telles, avec la cle de la chaine.

Le fichier de tableaux produit doit rester IDENTIQUE A L'OCTET a travers cette conversion :
c'est le seul moyen de distinguer un bug de cablage d'une vraie trouvaille.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths03 import RESULTS  # noqa: E402
import provenance_declaree  # noqa: E402

MANIFESTE = "manifeste_nombres03.json"

# Les JSON bruts servent a ITERER et a decider (verdicts, branches). Aucun nombre affiche
# n'en sort directement : tout ce qui s'affiche passe par les noeuds declares plus bas.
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

D = provenance_declaree.RegistreDeclare(RESULTS, MANIFESTE)
CENSUS = D.fichier("census03.json")
FILT = D.fichier("filtering03.json")
COMP = D.fichier("composition.json")
PV = D.fichier("pvaleurs.json")
H7 = D.fichier("h7_appariement.json")
SYM = D.fichier("symetrie.json")
FRQ = D.fichier("frequences_provenance.json")
TF = D.fichier("test_frequence.json")
cst = D.constante

CST_95 = cst("95", "« IC 95 % » : niveau de confiance, convention du depot")
# Seuils pre-enregistres de la PHASE 1. Ils sont fixes dans QUESTION.md section 9, commite
# avant tout comptage, et aucun fichier de results/ ne les porte : ce sont des parametres
# de la regle de decision, pas des mesures. Ils etaient jusqu'ici ecrits en clair dans les
# f-strings, donc affiches sans qu'aucun controle les regarde ; ils portent maintenant leur
# motif, et `constante()` refuse une entree qui n'en aurait pas.
CST_H1 = cst("1,05", "seuil pre-enregistre de H1 et H6, QUESTION.md section 9")
CST_H2 = cst("1,50", "seuil pre-enregistre de H2 et H7, QUESTION.md section 9 ; pour H7 "
                     "il est aussi persiste sous h7_appariement.json:H7_seuil, et c'est a "
                     "cette cle que ce script le lit")
CST_H3 = cst("1,20", "seuil pre-enregistre de H3, QUESTION.md section 9")
CST_H4 = cst("0,85", "seuil pre-enregistre de H4, QUESTION.md section 9")
CST_H5 = cst("0,90", "seuil pre-enregistre de H5, QUESTION.md section 9")

S = []


def tab(titre, lignes):
    S.append((titre, lignes))


# 1 — recensement
L = ["| Niveau | Genes | Variants | " + " | ".join(LIB_CL[c] for c in CLASSES) + " |",
     "|---|---:|---:|---:|---:|---:|---:|---:|"]
for t in (T1, T2):
    c = CENSUS.sous(t)
    L.append(f"| {NOMS[t]} | {c('n_genes', mef='n:0')} | {c('n_variants', mef='n:0')} | "
             + " | ".join(c("par_classe", k, mef="n:0") for k in CLASSES) + " |")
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
    + [f"| {LIB.get(k, k)} | {FILT('journal', k, mef='n:0')} |"
       for k in sorted(filt["journal"])])

# 3 — composition observee brute
L = ["| Classe | Aux positions portant un pathogene | Aux positions n'en portant aucun |",
     "|---|---:|---:|"]
C1 = COMP.sous("tiers", T1)
c1 = comp["tiers"][T1]
for k in CLASSES:
    if c1["composition_autres"][k] or c1["composition_positions_sans_P"][k]:
        L.append(f"| {LIB_CL[k]} | {C1('composition_autres', k, mef='n:0')} "
                 f"({C1('parts_autres', k, mef='pc:2')}) | "
                 f"{C1('composition_positions_sans_P', k, mef='n:0')} "
                 f"({C1('parts_positions_sans_P', k, mef='pc:2')}) |")
L += ["", f"{C1('n_positions_avec_P_et_2_variants', mef='n:0')} positions portent un "
          f"pathogene et au moins deux variants, soit {C1('n_autres', mef='n:0')} "
          f"« autres » substitutions apres retrait d'une ancre pathogene par position. "
          f"{C1('n_positions_sans_P_et_2_variants', mef='n:0')} positions a deux variants "
          f"ou plus n'en portent aucun."]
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
    B, C = PV.sous("tiers", T1, NB, k), PV.sous("tiers", T1, NC, k)
    if b["part_observee"] < 1e-5 and b["part_attendue"] < 1e-5:
        continue
    qb = "sous" if b["ratio"] < 1 else "sur"
    qc = "sous" if c["ratio"] < 1 else "sur"
    pb = "p_inf" if b["ratio"] < 1 else "p_sup"
    pcc = "p_inf" if c["ratio"] < 1 else "p_sup"
    L.append(f"| {LIB_CL[k]} | {B('part_observee', mef='pc:2')} "
             f"| {B('part_attendue', mef='pc:2')} "
             f"| **{B('ratio', mef='n:3')}** | {B(pb, mef='n:4')} ({qb}) "
             f"| {C('part_attendue', mef='pc:2')} "
             f"| **{C('ratio', mef='n:3')}** | {C(pcc, mef='n:4')} ({qc}) |")
tab("observe contre attendu sous permutation (1 etoile et plus)", L)

# 5 — meme chose a >= 2 etoiles
L = ["| Classe | Observe | Attendu nul B | obs/att | Attendu nul C | obs/att |",
     "|---|---:|---:|---:|---:|---:|"]
for k in CLASSES + ["VUS_total"]:
    b = pv["tiers"][T2][NB][k]
    B, C = PV.sous("tiers", T2, NB, k), PV.sous("tiers", T2, NC, k)
    if b["part_observee"] < 1e-5 and b["part_attendue"] < 1e-5:
        continue
    L.append(f"| {LIB_CL[k]} | {B('part_observee', mef='pc:2')} "
             f"| {B('part_attendue', mef='pc:2')} "
             f"| **{B('ratio', mef='n:3')}** | {C('part_attendue', mef='pc:2')} "
             f"| **{C('ratio', mef='n:3')}** |")
tab("controle a 2 etoiles et plus", L)

# 6 — signatures PM5
L = ["| Mesure | Pathogenes « seconds » | Pathogenes seuls | Rapport | IC "
     + CST_95 + " % | Seuil |", "|---|---:|---:|---:|---:|---:|"]
SEC, SEUL = C1.sous("pathogenes_seconds"), C1.sous("pathogenes_seuls")
for lab, kp, kr, kic, seuil in [
        ("part de *Likely pathogenic*", "part_likely_pathogenic",
         "H3_ratio_part_likely_pathogenic", "H3_ic95", f">= {CST_H3}"),
        ("soumetteurs (mediane)", "soumetteurs_median",
         "H4_ratio_soumetteurs_median", "H4_ic95", f"<= {CST_H4}"),
        ("part a >= 2 etoiles", "part_au_moins_2_etoiles",
         "H5_ratio_part_2_etoiles", "H5_ic95", f"<= {CST_H5}")]:
    mef = "n:1" if "median" in kp else "pc:2"
    L.append(f"| {lab} | {SEC(kp, mef=mef)} | {SEUL(kp, mef=mef)} "
             f"| **{C1(kr, mef='n:3')}** "
             f"| [{C1(kic, 0, mef='n:3')} ; {C1(kic, 1, mef='n:3')}] | {seuil} |")
L += ["", f"Effectifs : {SEC('n', mef='n:0')} pathogenes « seconds » (un autre pathogene "
          f"au meme residu) contre {SEUL('n', mef='n:0')} pathogenes seuls."]
tab("signatures PM5 : les pathogenes « seconds » reposent-ils sur moins de preuve ?", L)

# 7 — H7
L = ["| Variants a preuve minimale (1 soumetteur, 1 etoile) | n | classes pathogenes "
     "| part |", "|---|---:|---:|---:|"]
for k, lab in [("avec_autre_P", "un **autre** variant du meme residu est pathogene"),
               ("sans_autre_P", "aucun autre variant pathogene au meme residu")]:
    g = H7.sous(k)
    L.append(f"| {lab} | {g('n', mef='n:0')} | {g('n_classes_P', mef='n:0')} "
             f"| {g('part_P', mef='pc:4')} |")
L += [f"| **rapport** | | | **{H7('H7_ratio', mef='n:3')}** |", "",
      f"IC {CST_95} % [{H7('H7_ic95', 0, mef='n:2')} ; {H7('H7_ic95', 1, mef='n:2')}], "
      f"bootstrap groupe par position sur {H7('H7_n_grappes', mef='n:0')} grappes. "
      f"{H7('n_variants_preuve_minimale', mef='n:0')} variants sont a preuve minimale, "
      f"{H7('n_testables', mef='n:0')} sont testables."]
tab("H7 — l'association survit-elle a l'appariement sur l'attention ?", L)

# 8 — symetrie
L = ["| Contraste | Avec voisin de la meme classe | Sans | Rapport | IC "
     + CST_95 + " % |", "|---|---:|---:|---:|---:|"]
for k, lab in [("P_voisin_P", "etre pathogene, avec un pathogene au meme residu"),
               ("B_voisin_B", "etre benin, avec un benin au meme residu")]:
    c = SYM.sous("contrastes", k)
    L.append(f"| {lab} | {c('part_avec_voisin', mef='pc:3')} "
             f"| {c('part_sans_voisin', mef='pc:3')} "
             f"| **{c('ratio', mef='n:2')}** "
             f"| [{c('ic95', 0, mef='n:2')} ; {c('ic95', 1, mef='n:2')}] |")
L += ["", f"Asymetrie : le voisinage pathogene est "
          f"**{SYM('asymetrie_P_sur_B', mef='n:1')} fois** plus predictif que le voisinage "
          f"benin. Descriptif post-hoc, sans verdict (voir le rapport)."]
tab("symetrie du regroupement — descriptif post-hoc", L)

# 9 — verdicts
V = [("H1", "les autres substitutions restent VUS (contrainte)",
      f">= {CST_H1}", PV("tiers", T1, NB, "VUS_total", "ratio", mef="n:3"),
      pv["tiers"][T1][NB]["VUS_total"]["ratio"] >= 1.05),
     ("H2", "enrichissement en pathogenes — *declare non discriminant*",
      f">= {CST_H2}", PV("tiers", T1, NB, "P", "ratio", mef="n:3"),
      pv["tiers"][T1][NB]["P"]["ratio"] >= 1.50),
     ("H3", "PM5 : classement moins ferme", f">= {CST_H3}",
      C1("H3_ratio_part_likely_pathogenic", mef="n:3"),
      c1["H3_ratio_part_likely_pathogenic"] >= 1.20),
     ("H4", "PM5 : moins de preuve propre", f"<= {CST_H4}",
      C1("H4_ratio_soumetteurs_median", mef="n:3"),
      c1["H4_ratio_soumetteurs_median"] <= 0.85),
     ("H5", "PM5 : niveau de preuve plus bas", f"<= {CST_H5}",
      C1("H5_ratio_part_2_etoiles", mef="n:3"), c1["H5_ratio_part_2_etoiles"] <= 0.90),
     ("H6", "H1 n'est pas un effet regional", f">= {CST_H1}",
      PV("tiers", T1, NC, "VUS_total", "ratio", mef="n:3"),
      pv["tiers"][T1][NC]["VUS_total"]["ratio"] >= 1.05),
     # Le seuil de H7 est, lui, PERSISTE : on le lit a sa cle au lieu de le recopier.
     ("H7", "l'association survit a l'appariement sur l'attention",
      f">= {H7('H7_seuil', mef='n:2')}", H7("H7_ratio", mef="n:3"),
      h7["H7_ratio"] >= h7["H7_seuil"])]
tab("verdicts pre-enregistres (niveau primaire : 1 etoile et plus)",
    ["| # | Hypothese | Seuil | Mesure | Verdict |", "|---|---|---:|---:|---|"]
    + [f"| **{k}** | {lab} | {se} | **{va}** | {'atteinte' if ok else '**rejetee**'} |"
       for k, lab, se, va, ok in V])

# ---- phase 2 ----
cv = frq["couverture"][T1]
CV = FRQ.sous("couverture", T1)
L = ["| Classe | Variants | Portent une frequence rapportee |", "|---|---:|---:|"]
for c in CLASSES:
    if f"n_{c}" in cv:
        L.append(f"| {LIB_CL[c]} | {CV(f'n_{c}', mef='n:0')} "
                 f"| {CV(f'part_avec_frequence_{c}', mef='pc:2')} |")
L += [f"| **ensemble** | {CV('n_variants', mef='n:0')} "
      f"| **{CV('part_avec_frequence', mef='pc:2')}** |",
      "",
      f"Sur les {TF('n_vus_testables', mef='n:0')} VUS testables, "
      f"**{TF('H10_part_avec_frequence', mef='pc:2')}** portent une frequence : H10 est "
      f"atteinte, la source suffit.",
      "",
      "| Taux d'absence, rapporte a part | Groupe A (residu porteur d'un pathogene) "
      "| Groupe B |", "|---|---:|---:|",
      f"| sans frequence rapportee "
      f"| {TF('absence', 'part_sans_frequence_groupe_A', mef='pc:2')} "
      f"| {TF('absence', 'part_sans_frequence_groupe_B', mef='pc:2')} |"]
tab("couverture de la source et taux d'absence (phase 2)", L)

L = ["| Profondeur de la position | n groupe A | mediane A | n groupe B | mediane B |",
     "|---|---:|---:|---:|---:|"]
for i2, s2 in enumerate(tf["par_strate"]):
    # La profondeur est un LIBELLE de strate, pas toujours un nombre : « 2 » est une chaine
    # de chiffres, « 5-6 » est une borne. Les deux sont declares comme CHAINE, avec la cle
    # de la chaine, de sorte que le verificateur reparcoure ce chemin plutot que de laisser
    # « 5 » ou « 6 » se rattacher a une valeur sans rapport.
    prof = D.texte("test_frequence.json", "par_strate", i2, "profondeur")
    st = TF.sous("par_strate", i2)
    L.append(f"| {prof} variants "
             f"| {st('n_A', mef='n:0')} | {st('mediane_A', mef='exp:0')} "
             f"| {st('n_B', mef='n:0')} | {st('mediane_B', mef='exp:0')} |")
L += ["", f"Strate ecartee : "
          f"{D.texte('test_frequence.json', 'strates_exclues', 0, 'profondeur')} variants, "
          f"{D.texte('test_frequence.json', 'strates_exclues', 0, 'raison')}. "
          f"{TF('n_avec_frequence_dans_strates_retenues', mef='n:0')} variants a frequence "
          f"sont retenus sur {TF('n_avec_frequence_total', mef='n:0')}."]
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


# Les seuils de la phase 2 SONT persistes : ils sont lus a leur cle, pas recopies.
tab("verdicts de la phase 2",
    ["| # | Mesure | Seuil | Valeur | IC " + CST_95 + " % | Verdict |",
     "|---|---|---:|---:|---:|---|",
     f"| **H10** | part des VUS portant une frequence "
     f"| >= {TF('seuils', 'H10', mef='n:2')} "
     f"| **{TF('H10_part_avec_frequence', mef='n:4')}** | — "
     f"| {'atteinte' if tf['H10_atteinte'] else '**rejetee**'} |",
     f"| **H8** | P(un VUS du groupe A est plus rare qu'un du groupe B), intra-strate "
     f"| >= {TF('seuils', 'H8', mef='n:2')} "
     f"| **{TF('H8_proba_A_plus_rare', mef='n:4')}** "
     f"| [{TF('H8_ic95', 0, mef='n:4')} ; {TF('H8_ic95', 1, mef='n:4')}] "
     f"| {verdict_ic(tf['H8_proba_A_plus_rare'], tf['H8_ic95'], tf['seuils']['H8'], '>=')} |",
     f"| **H9** | rapport des medianes A / B "
     f"| <= {TF('seuils', 'H9', mef='n:2')} "
     f"| **{TF('H9_rapport_medianes', mef='n:4')}** "
     f"| [{TF('H9_ic95', 0, mef='n:4')} ; {TF('H9_ic95', 1, mef='n:4')}] "
     f"| {verdict_ic(tf['H9_rapport_medianes'], tf['H9_ic95'], tf['seuils']['H9'], '<=')} |"])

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

# Nombres de l'en-tete et des libelles qui ne sont pas des grandeurs mesurees.
cst("09", "nom de fichier dans l'en-tete du fichier genere : scripts/09_tables03.py")
cst(0, "« 0 etoile » dans le libelle d'une etape du journal de filtrage : un niveau de "
       "preuve de ClinVar, pas une quantite")
cst(1, "« 1 etoile », « 1 soumetteur » et « ratio < 1 » : des etiquettes de niveau de "
       "preuve et le point de comparaison d'un rapport, pas des grandeurs mesurees")
cst(2, "« 2 etoiles », « deux variants » : etiquettes de niveau de preuve et de seuil "
       "d'effectif, pas des grandeurs mesurees")
cst(15, "numero d'etape du journal de filtrage : la cle « 15_sans_variation_id » est "
        "rendue telle quelle faute de libelle, et le motif d'extraction lit le chiffre "
        "parce qu'un souligne n'est pas une lettre")
cst(25, "la fenetre du nul C, en residus : elle est persistee sous nulls03.json:W_local "
        "et nommee dans la cle nul_C_fenetre_25 ; ici elle n'apparait que dans un en-tete "
        "de colonne")
out = ["<!-- Genere par scripts/09_tables03.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {cst(i, 'numero de tableau')} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables03.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables03.md ({len(S)} tableaux)")
for k2, v2 in [("H8", tf["H8_atteinte"]), ("H9", tf["H9_atteinte"]),
               ("H10", tf["H10_atteinte"])]:
    print(f"  {k2:4s} {'atteinte' if v2 else 'REJETEE'}")
for k, lab, se, va, ok in V:
    print(f"  {k} {va:>10s}  seuil {se:>7s}  {'atteinte' if ok else 'REJETEE'}")

# Chaque nombre affiche porte LA CLE que ce script a lue. ARRETE si le fichier de tableaux
# affiche un nombre qui ne vient ni d'une cle declaree ni d'une constante motivee.
provenance_declaree.ecris_manifeste(D, RESULTS / "tables03.md", "03")
