"""Genere les tableaux du rapport 04 depuis results/*.json, dans l'ordre de lecture."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths04 import RESULTS  # noqa: E402
import provenance  # noqa: E402

prov = json.loads((RESULTS / "archives_provenance.json").read_text())
cens = json.loads((RESULTS / "census04.json").read_text())
sci = json.loads((RESULTS / "scission2024.json").read_text())
tp = json.loads((RESULTS / "temporel.json").read_text())
ctr = json.loads((RESULTS / "contrainte.json").read_text())
fen = json.loads((RESULTS / "fenetre.json").read_text())
ag = json.loads((RESULTS / "agregats.json").read_text())


# La mise en forme vient du module partage, et tout nombre affiche s'enregistre au passage
# dans REGISTRE : c'est ce registre qui permet, a la fin, de rattacher chaque nombre publie
# a la cle de results/*.json dont il est la mise en forme. Un nombre calcule a la main dans
# une f-string ne se rattache a aucune cle et arrete ce script.
#
# Les deux formateurs du module portent d'autres valeurs par defaut que les definitions
# locales qu'ils remplacent (n valait ici d=0, le module d=4). Plutot que de changer la
# sortie, chaque appel passe desormais son nombre de decimales explicitement : le fichier
# de tableaux doit rester identique a l'octet pres a travers cette conversion.
REGISTRE = provenance.Registre()
n = REGISTRE.n
pc = REGISTRE.pc

# Les seuils pre-enregistres sont lus dans les fichiers qui les ont figes, et non recopies
# dans ce script : recopies, ils seraient des nombres sans provenance, exactement ce que le
# registre est la pour interdire.
SEUILS = dict(tp["seuils"], H6=ctr["seuils"]["H6"], H7=ctr["seuils"]["H7"],
              H8=fen["seuils"]["H8"], H9=fen["seuils"]["H9"])

S = []


def tab(titre, lignes):
    S.append((titre, lignes))


# ---- 1. les instantanes ----
L = ["| Instantane | Taille | Faux-sens uniques | Dont >= 1 etoile | MD5 |",
     "|---|---:|---:|---:|---|"]
for an in sorted(prov):
    c = cens[an]["compte"]
    # `an` reste du texte : c'est l'etiquette d'un instantane annuel, pas une grandeur, et
    # la convention de milliers du depot en ferait « 2 016-12 ».
    L.append(f"| {an}-12 | {n(ag['tailles_mo'][an], 1)} Mo "
             f"| {n(c['10_variants_uniques'], 0)} "
             f"| {n(c['11_au_moins_1_etoile_et_taxonomie'], 0)} "
             f"| `{prov[an]['md5'][:16]}…` |")
L += ["", f"Total telecharge : {n(ag['total_go'], 2)} Go. "
          f"Le NCBI ne publie pas de `.md5` pour ces archives ; celui de chaque fichier est "
          f"calcule et enregistre."]
tab("les onze instantanes annuels", L)

# ---- 2. stabilite du schema ----
L = ["| Instantane | Colonnes | Colonne `Oncogenicity` | Vocabulaire `ClinicalSignificance` |",
     "|---|---:|---|---:|"]
for an in sorted(cens):
    L.append(f"| {an}-12 | {n(cens[an]['n_colonnes'], 0)} "
             f"| {'oui' if cens[an]['a_colonne_oncogenicity'] else 'non'} "
             f"| {n(cens[an]['vocabulaire_clinical_significance'], 0)} valeurs |")
L += ["", "Le recensement **s'arrete** sur toute valeur de `ReviewStatus` absente de sa "
          "table de correspondance. Il ne s'est arrete sur aucun des onze instantanes : le "
          "vocabulaire des niveaux de preuve est donc entierement couvert, renommage de "
          "2024 compris."]
tab("stabilite du schema sur la plage retenue", L)

# ---- 3. controle de la scission 2024 ----
tab("controle de la scission germinal / somatique de 2024 (H5)",
    ["| Mesure | Valeur |", "|---|---:|",
     f"| pathogenes a >= 1 etoile en 2023 | {n(sci['n_pathogenes_2023'], 0)} |",
     f"| absents du recensement 2024 | {n(sci['n_absents_du_recensement_2024'], 0)} |",
     f"| perdent leur etiquette germinale, toute cause | {n(sci['n_perdent_etiquette_germinale'], 0)} ({pc(sci['part_perdent_toute_cause'], 4)}) |",
     f"| **dont `Oncogenicity` non vide — c'est H5** | **{n(sci['n_perdent_avec_oncogenicity_non_vide'], 0)}** ({pc(sci['part_H5'], 4)}) |",
     f"| dont `Oncogenicity` vide | {n(sci['n_perdent_sans_oncogenicity'], 0)} |",
     "",
     f"Seuil fixe a l'aveugle : < {pc(sci['seuil_H5'], 0)}. **H5 est atteinte**, et tres "
     f"largement : la scission de 2024 ne fabrique **aucune** perte d'etiquette parmi les "
     f"pathogenes. La plage primaire reste **{sci['plage_primaire']}**."])

# ---- 4. le dispositif, agrege par transition ----
for nom, lib in (("pathogene", "pathogene"), ("benin", "benin")):
    par_t = ag["par_transition"][f"{nom}_temoin_large"]
    L = ["| Transition | Residus cas | Temoins disponibles | Temoins retenus |",
         "|---|---:|---:|---:|"]
    for t, a in par_t.items():
        L.append(f"| {t} | {n(a['n_residus_cas'], 0)} "
                 f"| {n(a['n_residus_temoin_disponibles'], 0)} "
                 f"| {n(a['n_residus_temoin_retenus'], 0)} |")
    L += ["", f"{n(tp[nom]['n_strates'], 0)} strates (profondeur a T-1) x (transition) "
              f"non vides. {n(tp[nom]['n_residus_reechantillonnes'], 0)} residus sont "
              f"reechantillonnes par le bootstrap. L'echantillonnage des temoins est "
              f"plafonne a {n(tp['ratio_temoins_par_cas'], 0)} par cas."]
    tab(f"le dispositif {lib}, par transition", L)

# ---- 5 et 6. resultats ----
for nom, lib, hs in (("pathogene", "pathogene", ("H1", "H2", "H3")),
                     ("benin", "benin (controle de falsification)", ("H4",))):
    L = ["| Statistique | Taux cas | Taux temoin | Rapport MH | IC 95 % |",
         "|---|---:|---:|---:|---:|"]
    for k, klib in (("reclassement", "reclassement (primaire)"),
                    ("arrivee", "arrivee (secondaire)")):
        b = tp[nom][k]
        if b.get("rapport_mh") is None:
            L.append(f"| {klib} | — | — | non calculable | — |")
            continue
        L.append(f"| {klib} | {pc(b['taux_cas'], 3)} | {pc(b['taux_temoin'], 3)} "
                 f"| **{n(b['rapport_mh'], 3)}** "
                 f"| [{n(b['ic95'][0], 3)} ; {n(b['ic95'][1], 3)}] |")
    b = tp[nom]["reclassement"]
    L += ["", f"Reclassement : {n(b['n_variants_cas'], 0)} variants au denominateur cote cas, "
              f"{n(b['n_variants_temoin'], 0)} cote temoin."]
    tab(f"resultat {lib}", L)

# ---- le bras apparie sur la contrainte ----
bp = ctr["benin_post_hoc"]
tab("cas contre temoin apparie sur la contrainte",
    ["| Bras | Taux cas | Taux temoin | Rapport MH | IC 95 % |",
     "|---|---:|---:|---:|---:|",
     f"| **pathogene (H6)** | {pc(ctr['taux_cas'], 3)} | {pc(ctr['taux_temoin'], 3)} "
     f"| **{n(ctr['H6_rapport_mh'], 3)}** "
     f"| [{n(ctr['H6_ic95'][0], 3)} ; {n(ctr['H6_ic95'][1], 3)}] |",
     f"| benin (post-hoc descriptif) | {pc(bp['taux_cas'], 3)} "
     f"| {pc(bp['taux_temoin'], 3)} | {n(bp['rapport_mh'], 3)} "
     f"| [{n(bp['ic95'][0], 3)} ; {n(bp['ic95'][1], 3)}] |",
     "",
     f"Pour memoire, avec le temoin large de la section 5 le bras pathogene valait "
     f"**{n(ctr['H1_pour_comparaison'], 3)}**. Le temoin apparie sur la contrainte est "
     f"constitue des residus dont le premier pathogene arrive **plus tard** : "
     f"{n(ctr['n_variants_temoin'], 0)} variants au denominateur, contre "
     f"{n(ctr['n_variants_cas'], 0)} cote cas, sur {n(ctr['n_strates'], 0)} strates.",
     "",
     f"Garde-fou de code : ce script recalcule le temoin large et retrouve "
     f"**{n(ctr['garde_fou_temoin_large_recalcule'], 4)}**, identique a H1 — les deux "
     f"implementations ne divergent pas."])

# ---- le bras a fenetre appariee ----
fp, fb = fen["pathogene"], fen["benin_post_hoc"]
if fp.get("calculable"):
    tab("cas contre temoin a fenetre appariee",
        ["| Bras | Taux cas | Taux temoin | Rapport MH | IC 95 % |",
         "|---|---:|---:|---:|---:|",
         f"| **pathogene (H8)** | {pc(fp['taux_cas'], 3)} | {pc(fp['taux_temoin'], 3)} "
         f"| **{n(fp['rapport_mh'], 3)}** "
         f"| [{n(fp['ic95'][0], 3)} ; {n(fp['ic95'][1], 3)}] |",
         f"| benin (post-hoc) | {pc(fb['taux_cas'], 3)} | {pc(fb['taux_temoin'], 3)} "
         f"| **{n(fb['rapport_mh'], 3)}** "
         f"| [{n(fb['ic95'][0], 3)} ; {n(fb['ic95'][1], 3)}] |"])
else:
    tab("le bras a fenetre appariee est structurellement degenere",
        ["| Bras | Variants cas | Evenements cas | Variants temoin | Evenements temoin |",
         "|---|---:|---:|---:|---:|",
         f"| pathogene (H8) | {n(fp['n_variants_cas'], 0)} | {n(fp['evenements_cas'], 0)} "
         f"| {n(fp['n_variants_temoin'], 0)} | **{n(fp['evenements_temoin'], 0)}** |",
         f"| benin (post-hoc) | {n(fb['n_variants_cas'], 0)} | {n(fb['evenements_cas'], 0)} "
         f"| {n(fb['n_variants_temoin'], 0)} | **{n(fb['evenements_temoin'], 0)}** |",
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
     f"| large, section 5 (H1) | oui | **non** | non | {n(ctr['H1_pour_comparaison'], 3)} |",
     f"| apparie sur la contrainte, section 10 (H6) | oui | oui | **non** "
     f"| {n(ctr['H6_rapport_mh'], 3)} |",
     f"| **a fenetre appariee, section 12 (H8)** | oui | oui | oui "
     f"| **{'non calculable' if not fp.get('calculable') else n(fp['rapport_mh'], 3)}** |",
     "",
     "Chaque ligne ajoute un controle a la precedente. La derniere aurait ete la seule "
     "dont le rapport soit interpretable comme un effet de **date d'arrivee** — et elle "
     "est structurellement impossible. **L'asymetrie temporelle n'est donc pas etablie.**"])

# ---- 7. verdicts ----
V = [("H1", "rapport MH du reclassement vers pathogene", f">= {n(SEUILS['H1'], 2)}",
      n(tp["pathogene"]["reclassement"]["rapport_mh"], 3), tp["H1_atteinte"]),
     ("H2", "borne basse de l'IC 95 % de H1", f"> {n(SEUILS['H2'], 2)}",
      n(tp["pathogene"]["reclassement"]["ic95"][0], 3), tp["H2_atteinte"]),
     ("H3", "rapport MH des arrivees", f">= {n(SEUILS['H3'], 2)}",
      n(tp["pathogene"]["arrivee"]["rapport_mh"], 3), tp["H3_atteinte"]),
     ("H4", "meme rapport, controle benin", f"<= {n(SEUILS['H4'], 2)}",
      n(tp["benin"]["reclassement"]["rapport_mh"], 3), tp["H4_atteinte"]),
     ("H5", "part des pathogenes 2023 perdus par la scission", f"< {n(SEUILS['H5'], 2)}",
      n(sci["part_H5"], 4), sci["H5_atteinte"]),
     ("H6", "**rapport MH, temoin apparie sur la contrainte**", f">= {n(SEUILS['H6'], 2)}",
      n(ctr["H6_rapport_mh"], 3), ctr["H6_atteinte"]),
     ("H7", "borne basse de l'IC 95 % de H6", f"> {n(SEUILS['H7'], 2)}",
      n(ctr["H6_ic95"][0], 3), ctr["H7_atteinte"]),
     ("H8", "**rapport MH, fenetre appariee — resultat principal**", f">= {n(SEUILS['H8'], 2)}",
      n(fp["rapport_mh"], 3) if fp.get("calculable") else "—", fen["H8_atteinte"]),
     ("H9", "borne basse de l'IC 95 % de H8", f"> {n(SEUILS['H9'], 2)}",
      n(fp["ic95"][0], 3) if fp.get("calculable") else "—", fen["H9_atteinte"])]
tab("verdicts pre-enregistres",
    ["| # | Mesure | Seuil | Valeur | Verdict |", "|---|---|---:|---:|---|"]
    + [f"| **{k}** | {lab} | {se} | **{va}** | "
       f"{'non rendu' if ok is None else ('atteinte' if ok else '**rejetee**')} |"
       for k, lab, se, va, ok in V])

out = ["<!-- Genere par scripts/10_tables04.py. Ne pas editer a la main. -->\n"]
for i, (titre, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {i} — {titre}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables04.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables04.md ({len(S)} tableaux)")
for k, lab, se, va, ok in V:
    print(f"  {k} {va:>10s}  seuil {se:>7s}  "
          f"{'NON RENDU' if ok is None else ('atteinte' if ok else 'REJETEE')}")

# Rattache chaque nombre affiche a sa cle, et ARRETE si l'un d'eux ne s'y rattache pas.
provenance.ecris_manifeste(REGISTRE, RESULTS, RESULTS / "tables04.md",
                           "manifeste_nombres04.json", "04")
