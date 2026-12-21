"""Accord VARIANT PAR VARIANT entre les deux voies d'alignement, sur le panel.

POURQUOI CE SCRIPT EXISTE. La validation de la section 4 de QUESTION-07.md compare les
deux voies par leurs AUROC agregees : trois ecarts de 0,00066 a 0,0016 contre une marge
de 0,017962. Le tableau 2 du rapport declare lui-meme la limite de ce critere — « deux
instruments peuvent classer les variants differemment et rendre la meme AUROC ». Le
pre-enregistrement annoncait que « les scores differeront d'un montant que je ne connais
pas en ecrivant ces lignes » : ce montant n'avait jamais ete mesure, seulement son effet
agrege. Une difference de moyennes ne dit pas si les deux voies se trompent sur LES MEMES
variants ou sur des variants differents, et cela ne s'en infere pas.

CE QUE LE SCRIPT MESURE, sur exactement les 1 967 memes variants des 13 genes evaluables
du panel, a la profondeur de colonne 10 (celle des valeurs publiees comparees) :

  1. la concordance de rangs : Spearman et Kendall tau-b, par score ;
  2. le deplacement de rang variant par variant : mediane, 90e centile, maximum ;
  3. **l'accord des erreurs**, au point de fonctionnement PRE-ENREGISTRE de l'analyse 05
     (capturer 90 % des pathogenes, `00_marge.py:27`) : les benins que chaque voie
     oblige a relire, les pathogenes que chacune manque, et le recouvrement des deux
     ensembles compare a celui qu'un tirage independant donnerait.

CE QU'IL NE FAIT PAS. Il ne change aucun verdict et n'en cree aucun : les verdicts de
l'analyse 07 reposent sur la seule voie en masse, et aucun ne dependait d'une hypothese
d'accord entre voies. Il n'y a pas de regle de decision ici, parce qu'aucune n'a ete
pre-enregistree pour cette question : les chiffres sont descriptifs, et ils sont publies
comme tels. Le point de fonctionnement, lui, n'est PAS choisi apres coup — c'est celui
dont la marge d'equivalence est derivee depuis l'analyse 05.

Entrees, toutes deja sur disque :
  - voie REST, publiee  : data/analyse05/processed/conservation.json.gz
  - voie en masse       : data/analyse07/processed/conservation_panel_en_masse.json.gz
    (ecrit par 02_valide_panel.py ; relancer ce script s'il manque)

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/10_accord_voies07.py
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import PROCESSED, RESULTS  # noqa: E402

DEPOT = Path(__file__).resolve().parent.parent.parent
A05 = DEPOT / "analyse-05-conservation-orthologues"

SEUIL = "10"                 # profondeur de colonne des valeurs publiees comparees
SCORES = ("cons_jsd", "cons_entropie", "cons_freq_mutant")
# Point de fonctionnement pre-enregistre en analyse 05 (00_marge.py), non rechoisi ici.
SENSIBILITE = json.loads((A05 / "results" / "marge_equivalence.json").read_text(
    encoding="utf-8"))["sensibilite_fixee"]


def charge(chemin, quoi):
    if not chemin.exists():
        sys.exit(f"ARRET : {chemin} absent ({quoi}). Les deux voies doivent etre sur "
                 f"disque ; refus de mesurer un accord sur une seule.")
    return json.loads(gzip.open(chemin, "rt", encoding="utf-8").read())[SEUIL]


def indexe(lignes, quoi):
    """Clef (gene, pos, wt, mut) — la clef « gene:pos » n'est PAS unique.

    C'est le defaut que la relecture adverse a trouve dans 04_evaluate07.py : 4 281
    positions du perimetre portent plusieurs variants. Ici l'unicite est VERIFIEE, pas
    supposee : un doublon rendrait l'appariement entre voies arbitraire.
    """
    d = {}
    for x in lignes:
        k = (x["gene"], int(x["pos"]), x["wt"], x["mut"])
        if k in d:
            sys.exit(f"ARRET : clef {k} en double dans {quoi}. L'appariement entre les "
                     f"deux voies ne serait pas defini.")
        d[k] = x
    return d


def seuil_a_sensibilite(scores, labels, sens=SENSIBILITE):
    """Le plus grand seuil qui capture au moins `sens` des pathogenes.

    Egalites comptees telles quelles : avec `cons_freq_mutant`, beaucoup de variants
    partagent exactement le meme score, et la sensibilite effectivement atteinte au seuil
    peut depasser la cible. Elle est rendue, pas masquee.
    """
    p = np.sort(scores[labels == 1])[::-1]
    k = math.ceil(sens * len(p)) - 1
    return float(p[k])


def accord_ensembles(a, b, n_univers):
    """Recouvrement de deux ensembles, contre celui d'un tirage independant.

    Deux ensembles de meme taille dans le meme univers se recouvrent deja par hasard :
    |A|*|B|/N. Le rapport observe / attendu dit si les deux voies se trompent sur LES
    MEMES variants (rapport nettement > 1) ou sur des variants differents (~1).
    """
    inter = len(a & b)
    union = len(a | b)
    attendu = len(a) * len(b) / n_univers if n_univers else float("nan")
    return {
        "n_voie_rest": len(a), "n_voie_en_masse": len(b),
        "n_communs": inter, "n_union": union,
        "jaccard": inter / union if union else float("nan"),
        "n_communs_attendus_si_independants": attendu,
        "rapport_observe_sur_attendu": inter / attendu if attendu else float("nan"),
        "n_univers": int(n_univers),
    }


rest = charge(DEPOT / "data" / "analyse05" / "processed" / "conservation.json.gz",
              "voie REST, analyse 05")
masse = charge(PROCESSED / "conservation_panel_en_masse.json.gz",
               "voie en masse, ecrite par 02_valide_panel.py")

i_rest, i_masse = indexe(rest, "voie REST"), indexe(masse, "voie en masse")
communs = sorted(set(i_rest) & set(i_masse))
if set(i_rest) != set(i_masse):
    # Un accord mesure sur un sous-ensemble choisi par la disponibilite des fichiers ne
    # serait pas l'accord des deux voies. Le garde-fou echoue quand il ne peut pas
    # verifier, il ne retombe pas sur l'intersection.
    sys.exit(f"ARRET : les deux voies ne couvrent pas les memes variants "
             f"({len(i_rest)} REST, {len(i_masse)} en masse, {len(communs)} communs). "
             f"Relancer 02_valide_panel.py.")

for quoi, d in (("REST", i_rest), ("en masse", i_masse)):
    if not all("profondeur_colonne" in x for x in d.values()):
        # La profondeur de colonne dit si les deux voies ont construit la MEME colonne,
        # et pas seulement rendu le meme score. Sans elle on ne peut pas repondre, et un
        # garde-fou qui ne peut pas verifier doit echouer, pas sauter la mesure.
        sys.exit(f"ARRET : la voie {quoi} ne porte pas `profondeur_colonne` pour tous "
                 f"ses variants ; l'accord des colonnes ne serait pas mesurable.")

labels = np.array([i_rest[k]["label"] for k in communs], dtype=np.int64)
# Les deux fichiers portent la meme etiquette pour le meme variant : verifie, pas suppose.
if not all(i_rest[k]["label"] == i_masse[k]["label"] for k in communs):
    sys.exit("ARRET : etiquette ClinVar discordante entre les deux fichiers pour au "
             "moins un variant. L'appariement est faux.")

n = len(communs)
n_path, n_benin = int((labels == 1).sum()), int((labels == 0).sum())
print(f"{n} variants communs aux deux voies : {n_path} pathogenes, {n_benin} benins")

sortie = {
    "question": "les deux voies d'alignement se trompent-elles sur les MEMES variants ?",
    "statut": "descriptif ; aucune regle de decision pre-enregistree pour cette question, "
              "aucun verdict de l'analyse 07 n'en depend",
    "perimetre": f"les {n} memes variants des 13 genes evaluables du panel, "
                 f"profondeur de colonne {SEUIL}",
    "voie_rest": "data/analyse05/processed/conservation.json.gz (methode publiee, "
                 "alignements par paires ancres sur la proteine humaine)",
    "voie_en_masse": "data/analyse07/processed/conservation_panel_en_masse.json.gz "
                     "(MSA d'arbre Compara, membres filtres aux orthologues par le TSV)",
    "n_variants": n, "n_pathogenes": n_path, "n_benins": n_benin,
    "sensibilite_point_de_fonctionnement": SENSIBILITE,
    "source_du_point_de_fonctionnement":
        "analyse-05/results/marge_equivalence.json, pre-enregistre : c'est la "
        "sensibilite dont la marge d'equivalence est derivee, pas un seuil choisi ici",
    "scores": {},
}

for nom in SCORES:
    a = np.array([i_rest[k][nom] for k in communs], dtype=np.float64)
    b = np.array([i_masse[k][nom] for k in communs], dtype=np.float64)

    rho = stats.spearmanr(a, b)
    tau = stats.kendalltau(a, b)
    ra, rb = stats.rankdata(a), stats.rankdata(b)
    dep = np.abs(ra - rb)

    sa, sb = seuil_a_sensibilite(a, labels), seuil_a_sensibilite(b, labels)
    # Les benins AU-DESSUS du seuil : ceux qu'un curateur doit relire pour rien. C'est
    # exactement la consequence dont la marge d'equivalence est derivee.
    relire_a = {communs[i] for i in range(n) if labels[i] == 0 and a[i] >= sa}
    relire_b = {communs[i] for i in range(n) if labels[i] == 0 and b[i] >= sb}
    # Les pathogenes SOUS le seuil : ceux que la voie manque.
    manques_a = {communs[i] for i in range(n) if labels[i] == 1 and a[i] < sa}
    manques_b = {communs[i] for i in range(n) if labels[i] == 1 and b[i] < sb}

    # Le « montant » que le pre-enregistrement annoncait ne pas connaitre, section 3 :
    # l'ecart des scores eux-memes, et non son effet sur un classement. Les deux voies
    # emploient la MEME formule dans les MEMES unites (JSD et entropie en bits, frequence
    # en part), donc la difference absolue est interpretable telle quelle.
    ecart = np.abs(a - b)
    etendue = float(max(a.max() - a.min(), b.max() - b.min()))

    # OU la divergence se trouve. Un ecart reparti sur tous les genes et un ecart
    # concentre sur un seul ne se lisent pas de la meme facon, et la moyenne ne les
    # distingue pas. `profondeur_colonne` tranche entre « meme colonne, score different »
    # (impossible : le score est une fonction de la colonne) et « colonne differente ».
    diff_i = [i for i in range(n) if ecart[i] > 0]
    par_gene = {}
    for i in diff_i:
        par_gene[communs[i][0]] = par_gene.get(communs[i][0], 0) + 1
    prof_r = np.array([i_rest[k]["profondeur_colonne"] for k in communs])
    prof_m = np.array([i_masse[k]["profondeur_colonne"] for k in communs])
    localisation = {
        "n_variants_differents": len(diff_i),
        "n_genes_comparables": len({k[0] for k in communs}),
        "n_genes_portant_au_moins_un_variant_different": len(par_gene),
        "variants_differents_par_gene": dict(sorted(par_gene.items(),
                                                    key=lambda x: -x[1])),
        "n_variants_a_profondeur_de_colonne_identique": int((prof_r == prof_m).sum()),
        "n_variants_differents_dont_la_profondeur_differe": int(
            sum(1 for i in diff_i if prof_r[i] != prof_m[i])),
        "n_variants_identiques_dont_la_profondeur_differe": int(
            sum(1 for i in range(n) if ecart[i] == 0 and prof_r[i] != prof_m[i])),
    }

    bloc = {
        "ecart_des_scores": {
            "median": float(np.median(ecart)),
            "centile_90": float(np.percentile(ecart, 90)),
            "maximum": float(ecart.max()),
            "n_identiques_au_bit_pres": int((ecart == 0).sum()),
            "etendue_du_score": etendue,
            # Rapporte a l'etendue du score, un ecart absolu devient comparable d'un
            # score a l'autre : 0,01 bit ne veut pas dire la meme chose sur une entropie
            # et sur une frequence.
            "median_en_part_de_l_etendue": float(np.median(ecart) / etendue),
            "maximum_en_part_de_l_etendue": float(ecart.max() / etendue),
        },
        "ou_se_trouve_la_divergence": localisation,
        "spearman_rho": float(rho.statistic),
        "kendall_tau_b": float(tau.statistic),
        "deplacement_de_rang": {
            "median": float(np.median(dep)),
            "centile_90": float(np.percentile(dep, 90)),
            "maximum": float(dep.max()),
            "median_en_part_du_jeu": float(np.median(dep) / n),
            "centile_90_en_part_du_jeu": float(np.percentile(dep, 90) / n),
            "maximum_en_part_du_jeu": float(dep.max() / n),
        },
        "point_de_fonctionnement": {
            "seuil_voie_rest": sa, "seuil_voie_en_masse": sb,
            # Egalites : la sensibilite atteinte peut depasser la cible. Rendue.
            "sensibilite_atteinte_rest": float((a[labels == 1] >= sa).mean()),
            "sensibilite_atteinte_en_masse": float((b[labels == 1] >= sb).mean()),
        },
        "benins_a_relire": accord_ensembles(relire_a, relire_b, n_benin),
        "pathogenes_manques": accord_ensembles(manques_a, manques_b, n_path),
    }
    sortie["scores"][nom] = bloc
    print(f"\n{nom}")
    e = bloc["ecart_des_scores"]
    print(f"  ecart des scores : median {e['median']:.5f}, 90e centile "
          f"{e['centile_90']:.5f}, max {e['maximum']:.5f} "
          f"(etendue du score {etendue:.4f}, {e['n_identiques_au_bit_pres']} identiques)")
    lo = bloc["ou_se_trouve_la_divergence"]
    print(f"  divergence sur {lo['n_variants_differents']} variants, portes par "
          f"{lo['n_genes_portant_au_moins_un_variant_different']} gene(s) sur "
          f"{lo['n_genes_comparables']} : {lo['variants_differents_par_gene']}")
    print(f"    dont la profondeur de colonne differe : "
          f"{lo['n_variants_differents_dont_la_profondeur_differe']} ; variants au score "
          f"identique mais a profondeur differente : "
          f"{lo['n_variants_identiques_dont_la_profondeur_differe']}")
    print(f"  Spearman {bloc['spearman_rho']:.4f}   Kendall tau-b "
          f"{bloc['kendall_tau_b']:.4f}")
    print(f"  deplacement de rang : median {bloc['deplacement_de_rang']['median']:.1f}, "
          f"90e centile {bloc['deplacement_de_rang']['centile_90']:.1f}, "
          f"max {bloc['deplacement_de_rang']['maximum']:.0f} (sur {n})")
    for quoi in ("benins_a_relire", "pathogenes_manques"):
        e = bloc[quoi]
        print(f"  {quoi:20s} REST {e['n_voie_rest']:4d}  en masse "
              f"{e['n_voie_en_masse']:4d}  communs {e['n_communs']:4d}  "
              f"attendus si independants {e['n_communs_attendus_si_independants']:7.1f}  "
              f"rapport {e['rapport_observe_sur_attendu']:.2f}  "
              f"Jaccard {e['jaccard']:.3f}")

sortie["ce_que_ca_ne_dit_pas"] = [
    "Rien sur les genes du perimetre etendu. L'accord est mesure sur les seuls genes "
    "evaluables du panel, dont le tableau 3 montre qu'ils n'echantillonnent pas le "
    "domaine ou la voie est appliquee : une part importante du perimetre est sous leur "
    "minimum d'orthologues retenus. Un accord eleve ici ne se transporte pas.",
    "Rien sur laquelle des deux voies mesure le mieux la contrainte fonctionnelle. Les "
    "deux peuvent se tromper ensemble : un recouvrement d'erreurs eleve est compatible "
    "avec deux instruments egalement faux.",
    "Aucun intervalle. Les coefficients de concordance et les recouvrements sont des "
    "estimations ponctuelles, sans bootstrap de grappe par gene ; on ne peut pas dire "
    "si un rapport observe/attendu de 2 differe d'un rapport de 3.",
    "Aucune regle de decision. Aucun seuil d'accord n'avait ete pre-enregistre pour "
    "cette question ; ces chiffres decrivent, ils ne tranchent pas.",
]

(RESULTS / "accord_voies07.json").write_text(
    json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\n{RESULTS / 'accord_voies07.json'}")
