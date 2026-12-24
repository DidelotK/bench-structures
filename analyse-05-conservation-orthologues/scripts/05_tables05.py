"""Tableaux du rapport 05, tous depuis des CLES NOMMEES de results/*.json.

CE QUI A CHANGE, ET POURQUOI
===========================
Ce script passait a `provenance.Registre` la VALEUR d'un nombre, et
`provenance.ecris_manifeste` cherchait ensuite, apres coup, les cles de results/*.json qui
reproduisent le nombre affiche. La provenance etait donc un ENSEMBLE DE CANDIDATS, et le
controle passait des qu'UNE cle reproduisait le rendu, fut-ce par coincidence de chiffres.
Cette analyse en portait un exemple net : la mediane d'especes par gene interroge vaut 188,
et le motif d'exclusion de KRAS parle de « 188 vs 189 aa » — deux grandeurs sans le moindre
rapport, que l'ancien mecanisme rattachait l'une a l'autre.

Desormais le generateur RECOIT le chemin de la cle et lit la valeur a travers lui : c'est
ce chemin-la qui part au manifeste. Le motif `FICHIER("chemin", "de", "cle", mef="n:4")`
remplace `n(valeur)`. Voir `provenance_declaree.py`, a cote de ce script.

Le fichier de tableaux produit doit rester IDENTIQUE A L'OCTET a travers cette conversion :
c'est le seul moyen de distinguer un bug de cablage d'une vraie trouvaille.
"""
import json
from statistics import median
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from paths05 import RESULTS  # noqa: E402
import provenance  # noqa: E402
import provenance_declaree  # noqa: E402

MANIFESTE = "manifeste_nombres05.json"

# Les JSON bruts servent a ITERER et a CALCULER (medianes, longueurs de liste). Aucun
# nombre affiche n'en sort directement : tout ce qui s'affiche passe par les noeuds
# declares ci-dessous, qui lisent la valeur A TRAVERS son chemin de cle.
cons = json.loads((RESULTS / "construction_conservation.json").read_text(encoding="utf-8"))
comp = json.loads((RESULTS / "comparaison05.json").read_text(encoding="utf-8"))
red = json.loads((RESULTS / "redondance05.json").read_text(encoding="utf-8"))
prov = json.loads((RESULTS / "provenance05.json").read_text(encoding="utf-8"))

LIB = {"score_esm": "ESM-2 650M, log-odds masque",
       "score_pos_entropy": "ESM-2, entropie de position (ablation emboitee)",
       "score_gene_null": "null d'identite de gene",
       "cons_jsd": "conservation JSD (orthologues)",
       "cons_entropie": "entropie de colonne (orthologues)",
       "cons_freq_mutant": "frequence du mutant dans la colonne (orthologues)"}
VERDICT = {"equivalence": "**equivalence**", "le premier apporte": "**le premier apporte**",
           "le second apporte": "**le second apporte**", "indetermine": "**indetermine**"}


D = provenance_declaree.RegistreDeclare(RESULTS, MANIFESTE)
CONS = D.fichier("construction_conservation.json")
COMP = D.fichier("comparaison05.json")
RED = D.fichier("redondance05.json")
PROV = D.fichier("provenance05.json")
MARGE = D.fichier("marge_equivalence.json")
cst = D.constante

# Le niveau de confiance est une convention, pas une mesure : aucun fichier ne le porte.
CST_95 = cst("95", "« IC 95 % » : niveau de confiance, convention du depot")

S = []
SEUIL_PRIM = str(comp["seuil_profondeur_primaire"])

# T1 : provenance
g = prov["genes"]

# Les deux medianes sont des grandeurs derivees : on les persiste, pour qu'un verificateur
# puisse les retrouver dans results/ au lieu de devoir les accepter sur parole. Elles sont
# ensuite RELUES a travers leur cle, plus bas : un intermediaire calcule ici et affiche
# directement n'aurait pas de chemin a declarer.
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
# Le fichier des derivees est ecrit AVANT d'etre declare comme source : le noeud le lit sur
# le disque, pas en memoire.
DER = D.fichier("derives_tables05.json")

P = COMP.sous("seuils", SEUIL_PRIM)

# Le motif d'exclusion d'un gene est une PHRASE de results/ — « sequence Ensembl !=
# UniProt (188 vs 189 aa) » — et les nombres qu'elle porte ne sont sous aucune cle
# numerique. D.texte() declare la cle de la chaine, pour que le verificateur reparcoure ce
# chemin au lieu de laisser « 188 » se rattacher a la mediane d'especes, qui vaut 188 elle
# aussi et n'a aucun rapport. C'est exactement la coincidence que l'ancien mecanisme
# acceptait.
EXCLUS = ", ".join(
    "**{}** ({})".format(
        k, D.texte("construction_conservation.json", "genes_exclus", k).split(" :")[0])
    for k in cons["genes_exclus"]) or "aucun"

S.append(("provenance de l'ensemble d'orthologues", [
    "| | |", "|---|---|",
    f"| Source | Ensembl Compara, release **{PROV('ensembl_releases', 0, mef='n:0')}** "
    f"(REST {PROV('ensembl_rest_version', mef='n:0')}) |",
    f"| Genes interroges | {DER('n_genes_interroges', mef='n:0')} |",
    # median() et non sorted(...)[len // 2] : sur un effectif pair, l'indice len // 2
    # rend la borne haute des deux valeurs centrales et non leur moyenne. Sur les 14
    # genes interroges il publiait 216 (la 8e plus petite) au lieu de 210.
    f"| Orthologues, mediane par gene interroge | "
    f"{DER('mediane_orthologues_par_gene_interroge', mef='n:0')} |",
    f"| Especes, mediane par gene interroge | "
    f"{DER('mediane_especes_par_gene_interroge', mef='n:0')} |",
    "| Selection d'especes | **aucune** : tous les orthologues rendus sont retenus |",
    # n_genes_retenus et n_genes_panel sont des cles de construction_conservation.json :
    # ce tableau les recomptait avec len(), si bien que le manifeste n'avait aucune cle a
    # declarer et devait en chercher une qui porte 13 ou 14.
    f"| Genes retenus apres la regle de concordance | "
    f"**{CONS('n_genes_retenus', mef='n:0')}** sur {CONS('n_genes_panel', mef='n:0')} |",
    f"| Genes exclus | {EXCLUS} |",
    f"| Variants scores (profondeur de colonne >= "
    f"{COMP('seuil_profondeur_primaire', mef='n:0')}) | "
    f"**{P('n_variants', mef='n:0')}** ({P('n_pathogene', mef='n:0')} pathogenes, "
    f"{P('n_benin', mef='n:0')} benins) |",
]))

# T2 : AUROC poolees
L = ["| Predicteur | Exterieur a ESM-2 ? | AUROC poolee |", "|---|---|---:|"]
for c in ("score_esm", "cons_entropie", "cons_jsd", "score_pos_entropy",
          "cons_freq_mutant", "score_gene_null"):
    ext = "**oui**" if c.startswith("cons_") else ("—" if c == "score_gene_null" else "non")
    L.append(f"| {LIB[c]} | {ext} | {P('auroc', c, mef='n:4')} |")
S.append(("AUROC poolee de chaque predicteur", L))

# T3 : tests d'equivalence
L = [f"| # | Comparaison | Delta | IC {CST_95} % groupe par gene | Marge | Verdict |",
     "|---|---|---:|---:|---:|---|"]
for k in P.cles("comparaisons"):
    v = P.sous("comparaisons", k)
    L.append(f"| **{k}** | {v.lis('libelle')} | {v('delta', mef='n:4')} "
             f"| [{v('ic95_grappe_gene', 0, mef='n:4')} ; "
             f"{v('ic95_grappe_gene', 1, mef='n:4')}] "
             f"| ±{v('marge', mef='n:4')} | {VERDICT[v.lis('verdict')]} |")
L += ["", f"Marge d'equivalence **{MARGE('MARGE_EQUIVALENCE_AUROC', mef='n:4')}**, derivee "
          f"avant tout calcul de "
          f"{MARGE('delta_faux_positifs_juge_perceptible', mef='n:2')} de taux "
          f"de faux positifs a {MARGE('sensibilite_fixee', mef='n:2')} de sensibilite."]
S.append((f"tests d'equivalence, profondeur de colonne >= "
          f"{COMP('seuil_profondeur_primaire', mef='n:0')}", L))

# T4 : sensibilite a la profondeur de colonne.
# Les CINQ comparaisons aux trois profondeurs, et non la seule H1 : QUESTION-05.md
# s'engage a ce que « tout est recalcule a 10 et a 40, et les trois valeurs sont
# rapportees ». N'en publier qu'une cinquieme contredisait la regle ecrite.
#
# Les profondeurs sont les CLES de comp["seuils"] : un nom de cle n'est pas une valeur, et
# l'index de provenance ne regarde que les valeurs. construction_conservation.json porte
# la meme liste sous seuils_profondeur_colonne, et c'est elle qu'on lit — sans quoi ces
# trois nombres seraient affiches sans cle a declarer.
SEUILS_RANG = {str(s): i for i, s in enumerate(cons["seuils_profondeur_colonne"])}
L = [f"| Profondeur minimale | Variants | # | Delta | IC {CST_95} % groupe par gene "
     f"| Verdict |", "|---:|---:|---|---:|---:|---|"]
for s_ in COMP.cles("seuils"):
    b = COMP.sous("seuils", s_)
    for i, cle in enumerate(b.cles("comparaisons")):
        c = b.sous("comparaisons", cle)
        L.append(f"| {CONS('seuils_profondeur_colonne', SEUILS_RANG[s_], mef='n:0') if i == 0 else ''} "
                 f"| {b('n_variants', mef='n:0') if i == 0 else ''} "
                 f"| **{cle}** | {c('delta', mef='n:4')} "
                 f"| [{c('ic95_grappe_gene', 0, mef='n:4')} ; "
                 f"{c('ic95_grappe_gene', 1, mef='n:4')}] "
                 f"| {VERDICT[c.lis('verdict')]} |")
S.append(("sensibilite au seuil de profondeur de colonne", L))

# T5 : H5 redondance
h5 = RED.sous("H5_poolee")
hg = RED.sous("H5_par_gene")
S.append(("H5, redondance entre le signal positionnel d'ESM-2 et la conservation", [
    "| | |", "|---|---|",
    f"| Spearman poolee | **{h5('spearman', mef='n:4')}** |",
    f"| IC {CST_95} % groupe par gene | [{h5('ic95_grappe_gene', 0, mef='n:4')} ; "
    f"{h5('ic95_grappe_gene', 1, mef='n:4')}] |",
    f"| Seuils pre-enregistres | >= "
    f"{RED('seuils_pre_enregistres', 'redondance_large', mef='n:2')} "
    f"redondance large ; <= "
    f"{RED('seuils_pre_enregistres', 'mesures_differentes', mef='n:2')} "
    f"mesures differentes |",
    f"| Etendue entre genes | {hg('etendue', mef='n:4')} |",
    f"| Etendue mediane sous homogeneite | {hg('etendue_nulle_mediane', mef='n:4')} |",
    f"| p de l'etendue | **{hg('p_etendue', mef='n:4')}** |",
]))

# T6 : intra-gene
ig = RED.sous("intra_gene")
L = ["| Predicteur | Mediane intra-gene | Etendue |", "|---|---:|---:|"]
for c in ("score_esm", "cons_entropie", "cons_jsd", "score_pos_entropy",
          "cons_freq_mutant"):
    v = ig.sous("predicteurs", c)
    L.append(f"| {LIB[c]} | {v('mediane', mef='n:4')} | {v('etendue', mef='n:4')} |")
L += ["", f"Sur les {DER('n_genes_evaluables_intra_gene', mef='n:0')} genes evaluables : "
          f"{', '.join(ig.lis('genes_evaluables'))}."]
S.append(("AUROC intra-gene sur les genes evaluables", L))

# Le « 05 » de l'en-tete est un nom de fichier, pas une grandeur : le motif d'extraction
# de provenance.py ecarte un chiffre colle a une lettre, mais pas un chiffre suivi d'un
# souligne.
cst("05", "nom de fichier dans l'en-tete du fichier genere : scripts/05_tables05.py")
out = ["<!-- Genere par scripts/05_tables05.py. Ne pas editer a la main. -->\n"]
for i, (t, lignes) in enumerate(S, 1):
    out.append(f"### Tableau {cst(i, 'numero de tableau')} — {t}\n")
    out.extend(lignes)
    out.append("")
(RESULTS / "tables05.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print(f"results/tables05.md ({len(S)} tableaux)")

# Chaque nombre affiche porte LA CLE que ce script a lue. ARRETE si le fichier de tableaux
# affiche un nombre qui ne vient ni d'une cle declaree ni d'une constante motivee.
provenance_declaree.ecris_manifeste(D, RESULTS / "tables05.md", "05")
