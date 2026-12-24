"""Genere les tableaux du rapport 04 depuis des CLES NOMMEES de results/*.json.

CE QUI A CHANGE, ET POURQUOI
===========================
Ce script passait a `provenance.Registre` la VALEUR d'un nombre, et
`provenance.ecris_manifeste` cherchait ensuite, apres coup, les cles de results/*.json qui
reproduisent le nombre affiche. La provenance etait donc un ENSEMBLE DE CANDIDATS, et le
controle passait des qu'UNE cle reproduisait le rendu, fut-ce par coincidence de chiffres.
Sur cette analyse le risque etait eleve : onze instantanes annuels y portent chacun les
memes grandeurs, et des dizaines de comptes y partagent leurs ordres de grandeur.

Desormais le generateur RECOIT le chemin de la cle et lit la valeur a travers lui : c'est
ce chemin-la qui part au manifeste. Le motif `FICHIER("chemin", "de", "cle", mef="n:3")`
remplace `n(valeur, 3)`. Voir `provenance_declaree.py`, a cote de ce script.

Les annees sont les NOMS DE CLE des fichiers de recensement, pas des valeurs : elles
restent du texte, declarees en constantes motivees, parce que la convention de milliers du
depot en ferait « 2 016 ».

Le fichier de tableaux produit doit rester IDENTIQUE A L'OCTET a travers cette conversion :
c'est le seul moyen de distinguer un bug de cablage d'une vraie trouvaille.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths04 import RESULTS  # noqa: E402
import provenance_declaree  # noqa: E402

MANIFESTE = "manifeste_nombres04.json"

# Les JSON bruts servent a ITERER et a decider (verdicts, branches). Aucun nombre affiche
# n'en sort directement : tout ce qui s'affiche passe par les noeuds declares ci-dessous,
# qui lisent la valeur A TRAVERS son chemin de cle.
prov = json.loads((RESULTS / "archives_provenance.json").read_text())
sci = json.loads((RESULTS / "scission2024.json").read_text())
cens = json.loads((RESULTS / "census04.json").read_text())
tp = json.loads((RESULTS / "temporel.json").read_text())
ctr = json.loads((RESULTS / "contrainte.json").read_text())
fen = json.loads((RESULTS / "fenetre.json").read_text())

D = provenance_declaree.RegistreDeclare(RESULTS, MANIFESTE)
AG = D.fichier("agregats.json")
CENS = D.fichier("census04.json")
SCI = D.fichier("scission2024.json")
TP = D.fichier("temporel.json")
CTR = D.fichier("contrainte.json")
FEN = D.fichier("fenetre.json")
cst = D.constante

CST_95 = cst("95", "« IC 95 % » : niveau de confiance, convention du depot")
# Le mois des instantanes. C'est une etiquette de date, pas une grandeur, et aucun fichier
# de results/ ne la porte sous une cle.
CST_MOIS = cst("12", "mois des instantanes annuels : chaque archive est celle de decembre")
for _an in sorted(cens):
    cst(_an, "etiquette d'instantane annuel : nom de cle de census04.json et "
             "d'archives_provenance.json, pas une grandeur mesuree")

S = []


def tab(titre, lignes):
    S.append((titre, lignes))


# ---- 1. les instantanes ----
L = ["| Instantane | Taille | Faux-sens uniques | Dont >= 1 etoile | MD5 |",
     "|---|---:|---:|---:|---|"]
for an in sorted(prov):
    c = CENS.sous(an, "compte")
    # `an` reste du texte : c'est l'etiquette d'un instantane annuel, pas une grandeur, et
    # la convention de milliers du depot en ferait « 2 016-12 ».
    L.append(f"| {an}-{CST_MOIS} | {AG('tailles_mo', an, mef='n:1')} Mo "
             f"| {c('10_variants_uniques', mef='n:0')} "
             f"| {c('11_au_moins_1_etoile_et_taxonomie', mef='n:0')} "
             f"| `{prov[an]['md5'][:16]}…` |")
L += ["", f"Total telecharge : {AG('total_go', mef='n:2')} Go. "
          f"Le NCBI ne publie pas de `.md5` pour ces archives ; celui de chaque fichier est "
          f"calcule et enregistre."]
tab("les onze instantanes annuels", L)

# ---- 2. stabilite du schema ----
L = ["| Instantane | Colonnes | Colonne `Oncogenicity` | Vocabulaire `ClinicalSignificance` |",
     "|---|---:|---|---:|"]
for an in sorted(cens):
    c = CENS.sous(an)
    L.append(f"| {an}-{CST_MOIS} | {c('n_colonnes', mef='n:0')} "
             f"| {'oui' if c.lis('a_colonne_oncogenicity') else 'non'} "
             f"| {c('vocabulaire_clinical_significance', mef='n:0')} valeurs |")
L += ["", "Le recensement **s'arrete** sur toute valeur de `ReviewStatus` absente de sa "
          "table de correspondance. Il ne s'est arrete sur aucun des onze instantanes : le "
          "vocabulaire des niveaux de preuve est donc entierement couvert, renommage de "
          "2024 compris."]
tab("stabilite du schema sur la plage retenue", L)

# ---- 3. controle de la scission 2024 ----
# La plage primaire est une CHAINE de results/ (« 2016-2026 ») : ses nombres sont
# declares avec la cle de la chaine, et non laisses se rattacher a un compte quelconque.
PLAGE = D.texte("scission2024.json", "plage_primaire")
tab("controle de la scission germinal / somatique de 2024 (H5)",
    ["| Mesure | Valeur |", "|---|---:|",
     f"| pathogenes a >= 1 etoile en 2023 | {SCI('n_pathogenes_2023', mef='n:0')} |",
     f"| absents du recensement 2024 | {SCI('n_absents_du_recensement_2024', mef='n:0')} |",
     f"| perdent leur etiquette germinale, toute cause | "
     f"{SCI('n_perdent_etiquette_germinale', mef='n:0')} "
     f"({SCI('part_perdent_toute_cause', mef='pc:4')}) |",
     f"| **dont `Oncogenicity` non vide — c'est H5** | "
     f"**{SCI('n_perdent_avec_oncogenicity_non_vide', mef='n:0')}** "
     f"({SCI('part_H5', mef='pc:4')}) |",
     f"| dont `Oncogenicity` vide | {SCI('n_perdent_sans_oncogenicity', mef='n:0')} |",
     "",
     f"Seuil fixe a l'aveugle : < {SCI('seuil_H5', mef='pc:0')}. **H5 est atteinte**, et tres "
     f"largement : la scission de 2024 ne fabrique **aucune** perte d'etiquette parmi les "
     f"pathogenes. La plage primaire reste **{PLAGE}**."])

# ---- 4. le dispositif, agrege par transition ----
for nom, lib in (("pathogene", "pathogene"), ("benin", "benin")):
    par_t = AG.sous("par_transition", f"{nom}_temoin_large")
    L = ["| Transition | Residus cas | Temoins disponibles | Temoins retenus |",
         "|---|---:|---:|---:|"]
    for t in par_t.cles():
        a = par_t.sous(t)
        L.append(f"| {t} | {a('n_residus_cas', mef='n:0')} "
                 f"| {a('n_residus_temoin_disponibles', mef='n:0')} "
                 f"| {a('n_residus_temoin_retenus', mef='n:0')} |")
    L += ["", f"{TP(nom, 'n_strates', mef='n:0')} strates (profondeur a T-1) x (transition) "
              f"non vides. {TP(nom, 'n_residus_reechantillonnes', mef='n:0')} residus sont "
              f"reechantillonnes par le bootstrap. L'echantillonnage des temoins est "
              f"plafonne a {TP('ratio_temoins_par_cas', mef='n:0')} par cas."]
    tab(f"le dispositif {lib}, par transition", L)

# ---- 5 et 6. resultats ----
for nom, lib, hs in (("pathogene", "pathogene", ("H1", "H2", "H3")),
                     ("benin", "benin (controle de falsification)", ("H4",))):
    L = [f"| Statistique | Taux cas | Taux temoin | Rapport MH | IC {CST_95} % |",
         "|---|---:|---:|---:|---:|"]
    for k, klib in (("reclassement", "reclassement (primaire)"),
                    ("arrivee", "arrivee (secondaire)")):
        b = TP.sous(nom, k)
        if tp[nom][k].get("rapport_mh") is None:
            L.append(f"| {klib} | — | — | non calculable | — |")
            continue
        L.append(f"| {klib} | {b('taux_cas', mef='pc:3')} | {b('taux_temoin', mef='pc:3')} "
                 f"| **{b('rapport_mh', mef='n:3')}** "
                 f"| [{b('ic95', 0, mef='n:3')} ; {b('ic95', 1, mef='n:3')}] |")
    b = TP.sous(nom, "reclassement")
    L += ["", f"Reclassement : {b('n_variants_cas', mef='n:0')} variants au denominateur "
              f"cote cas, {b('n_variants_temoin', mef='n:0')} cote temoin."]
    tab(f"resultat {lib}", L)

# ---- le bras apparie sur la contrainte ----
bp = CTR.sous("benin_post_hoc")
tab("cas contre temoin apparie sur la contrainte",
    [f"| Bras | Taux cas | Taux temoin | Rapport MH | IC {CST_95} % |",
     "|---|---:|---:|---:|---:|",
     f"| **pathogene (H6)** | {CTR('taux_cas', mef='pc:3')} "
     f"| {CTR('taux_temoin', mef='pc:3')} "
     f"| **{CTR('H6_rapport_mh', mef='n:3')}** "
     f"| [{CTR('H6_ic95', 0, mef='n:3')} ; {CTR('H6_ic95', 1, mef='n:3')}] |",
     f"| benin (post-hoc descriptif) | {bp('taux_cas', mef='pc:3')} "
     f"| {bp('taux_temoin', mef='pc:3')} | {bp('rapport_mh', mef='n:3')} "
     f"| [{bp('ic95', 0, mef='n:3')} ; {bp('ic95', 1, mef='n:3')}] |",
     "",
     f"Pour memoire, avec le temoin large de la section "
     f"{cst(5, 'numero de section du rapport')} le bras pathogene valait "
     f"**{CTR('H1_pour_comparaison', mef='n:3')}**. Le temoin apparie sur la contrainte est "
     f"constitue des residus dont le premier pathogene arrive **plus tard** : "
     f"{CTR('n_variants_temoin', mef='n:0')} variants au denominateur, contre "
     f"{CTR('n_variants_cas', mef='n:0')} cote cas, sur "
     f"{CTR('n_strates', mef='n:0')} strates.",
     "",
     f"Garde-fou de code : ce script recalcule le temoin large et retrouve "
     f"**{CTR('garde_fou_temoin_large_recalcule', mef='n:4')}**, identique a H1 — les deux "
     f"implementations ne divergent pas."])

# ---- le bras a fenetre appariee ----
fp, fb = FEN.sous("pathogene"), FEN.sous("benin_post_hoc")
if fen["pathogene"].get("calculable"):
    tab("cas contre temoin a fenetre appariee",
        [f"| Bras | Taux cas | Taux temoin | Rapport MH | IC {CST_95} % |",
         "|---|---:|---:|---:|---:|",
         f"| **pathogene (H8)** | {fp('taux_cas', mef='pc:3')} "
         f"| {fp('taux_temoin', mef='pc:3')} "
         f"| **{fp('rapport_mh', mef='n:3')}** "
         f"| [{fp('ic95', 0, mef='n:3')} ; {fp('ic95', 1, mef='n:3')}] |",
         f"| benin (post-hoc) | {fb('taux_cas', mef='pc:3')} "
         f"| {fb('taux_temoin', mef='pc:3')} "
         f"| **{fb('rapport_mh', mef='n:3')}** "
         f"| [{fb('ic95', 0, mef='n:3')} ; {fb('ic95', 1, mef='n:3')}] |"])
else:
    tab("le bras a fenetre appariee est structurellement degenere",
        ["| Bras | Variants cas | Evenements cas | Variants temoin | Evenements temoin |",
         "|---|---:|---:|---:|---:|",
         f"| pathogene (H8) | {fp('n_variants_cas', mef='n:0')} "
         f"| {fp('evenements_cas', mef='n:0')} "
         f"| {fp('n_variants_temoin', mef='n:0')} "
         f"| **{fp('evenements_temoin', mef='n:0')}** |",
         f"| benin (post-hoc) | {fb('n_variants_cas', mef='n:0')} "
         f"| {fb('evenements_cas', mef='n:0')} "
         f"| {fb('n_variants_temoin', mef='n:0')} "
         f"| **{fb('evenements_temoin', mef='n:0')}** |",
         "",
         "**Zero evenement temoin, exactement**, et non « trop peu ». Un residu sans "
         "declencheur dans la fenetre n'a par definition aucun variant pathogene a T+1, "
         "or c'est precisement l'evenement mesure : le declencheur et l'evenement sont la "
         "meme sorte de chose. Le denominateur de Mantel-Haenszel est nul par "
         "construction et **H8 n'est pas rendu**."])

# ---- recapitulatif des trois temoins ----
tab("ce que chaque temoin controle, et ce qu'il laisse passer",
    ["| Temoin | Derive globale | Contrainte | Duree d'observation | Rapport MH |",
     "|---|---|---|---|---:|",
     f"| large, section {cst(5, 'numero de section du rapport')} (H1) | oui | **non** "
     f"| non | {CTR('H1_pour_comparaison', mef='n:3')} |",
     f"| apparie sur la contrainte, section "
     f"{cst(10, 'numero de section et de tableau du rapport')} (H6) | oui | oui | **non** "
     f"| {CTR('H6_rapport_mh', mef='n:3')} |",
     f"| **a fenetre appariee, section "
     f"{cst(12, 'numero de section du rapport ; aussi le mois des instantanes')} (H8)** "
     f"| oui | oui | oui "
     f"| **{'non calculable' if not fen['pathogene'].get('calculable') else fp('rapport_mh', mef='n:3')}** |",
     "",
     "Chaque ligne ajoute un controle a la precedente. La derniere aurait ete la seule "
     "dont le rapport soit interpretable comme un effet de **date d'arrivee** — et elle "
     "est structurellement impossible. **L'asymetrie temporelle n'est donc pas etablie.**"])

# ---- 7. verdicts ----
# Les seuils pre-enregistres sont lus dans les fichiers qui les ont figes, et non recopies
# dans ce script : recopies, ils seraient des nombres sans cle, exactement ce que la
# provenance declaree est la pour interdire.
V = [("H1", "rapport MH du reclassement vers pathogene",
      f">= {TP('seuils', 'H1', mef='n:2')}",
      TP('pathogene', 'reclassement', 'rapport_mh', mef='n:3'), tp["H1_atteinte"]),
     ("H2", f"borne basse de l'IC {CST_95} % de H1", f"> {TP('seuils', 'H2', mef='n:2')}",
      TP('pathogene', 'reclassement', 'ic95', 0, mef='n:3'), tp["H2_atteinte"]),
     ("H3", "rapport MH des arrivees", f">= {TP('seuils', 'H3', mef='n:2')}",
      TP('pathogene', 'arrivee', 'rapport_mh', mef='n:3'), tp["H3_atteinte"]),
     ("H4", "meme rapport, controle benin", f"<= {TP('seuils', 'H4', mef='n:2')}",
      TP('benin', 'reclassement', 'rapport_mh', mef='n:3'), tp["H4_atteinte"]),
     ("H5", "part des pathogenes 2023 perdus par la scission",
      f"< {TP('seuils', 'H5', mef='n:2')}", SCI('part_H5', mef='n:4'),
      sci["H5_atteinte"]),
     ("H6", "**rapport MH, temoin apparie sur la contrainte**",
      f">= {CTR('seuils', 'H6', mef='n:2')}", CTR('H6_rapport_mh', mef='n:3'),
      ctr["H6_atteinte"]),
     ("H7", f"borne basse de l'IC {CST_95} % de H6",
      f"> {CTR('seuils', 'H7', mef='n:2')}", CTR('H6_ic95', 0, mef='n:3'),
      ctr["H7_atteinte"]),
     ("H8", "**rapport MH, fenetre appariee — resultat principal**",
      f">= {FEN('seuils', 'H8', mef='n:2')}",
      fp('rapport_mh', mef='n:3') if fen["pathogene"].get("calculable") else "—",
      fen["H8_atteinte"]),
     ("H9", f"borne basse de l'IC {CST_95} % de H8",
      f"> {FEN('seuils', 'H9', mef='n:2')}",
      fp('ic95', 0, mef='n:3') if fen["pathogene"].get("calculable") else "—",
      fen["H9_atteinte"])]
tab("verdicts pre-enregistres",
    ["| # | Mesure | Seuil | Valeur | Verdict |", "|---|---|---:|---:|---|"]
    + [f"| **{k}** | {lab} | {se} | **{va}** | "
       f"{'non rendu' if ok is None else ('atteinte' if ok else '**rejetee**')} |"
       for k, lab, se, va, ok in V])

# Le « 10 » de l'en-tete est un nom de fichier, pas une grandeur : le motif d'extraction de
# provenance.py ecarte un chiffre colle a une lettre, mais pas un chiffre suivi d'un
# souligne. Il est deja declare comme numero de section plus haut ; on le redit ici pour que
# le motif couvre les deux emplois.
cst(10, "nom de fichier dans l'en-tete du fichier genere : scripts/10_tables04.py")
# « >= 1 etoile » dans l'en-tete du tableau 1, et « T-1 » / « T+1 » dans la prose.
cst(1, "« >= 1 etoile » : le plancher de niveau de preuve, et les pas « T-1 » et « T+1 » "
       "du dispositif ; ce sont des etiquettes, pas des grandeurs mesurees")
out = ["<!-- Genere par scripts/10_tables04.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {cst(i, 'numero de tableau')} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables04.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables04.md ({len(S)} tableaux)")
for k, lab, se, va, ok in V:
    print(f"  {k} {va:>10s}  seuil {se:>7s}  "
          f"{'NON RENDU' if ok is None else ('atteinte' if ok else 'REJETEE')}")

# Chaque nombre affiche porte LA CLE que ce script a lue. ARRETE si le fichier de tableaux
# affiche un nombre qui ne vient ni d'une cle declaree ni d'une constante motivee.
provenance_declaree.ecris_manifeste(D, RESULTS / "tables04.md", "04")
