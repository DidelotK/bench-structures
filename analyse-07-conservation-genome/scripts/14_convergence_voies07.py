"""A partir de combien d'orthologues les deux voies d'alignement se rejoignent.

Met en oeuvre l'amendement du 21 decembre (soir), QUESTION-07.md section 12, commite
en 2adb694 AVANT ce script. La regle a passe le banc d'essai de 13_banc_seuils07.py
(618cd8e), lui-meme commite avant l'amendement.

CE QUE CE SCRIPT FAIT
=====================
Six bandes contigues de nombre d'orthologues retenus par la voie en masse. Dans
chacune, 60 genes tires sans remise a la graine 0 parmi ceux portant au moins un
variant evalue a la profondeur 20. Pour chaque bande :

  - MESURE PRIMAIRE, qui porte seule la reponse : la difference d'AUROC de cons_jsd
    entre la voie REST et la voie en masse, intervalle par bootstrap de grappe par
    gene, contre la marge d'equivalence DEJA pre-enregistree de l'analyse 05. Les
    intervalles qui decident sont corriges par Bonferroni sur six bandes ; les non
    corriges sont publies a cote.
  - COURBE DESCRIPTIVE, qui ne tranche rien : part de variants au score identique,
    concordance des profondeurs de colonne, Spearman. L'amendement interdit d'y lire
    un seuil.

CE QUE LA REGLE NE PEUT PAS RENDRE, ET QUI EST DECLARE
=====================================================
Le banc l'a etabli avant l'amendement : la branche d'equivalence est morte sous 0,80
de variants au score identique, et la branche de difference reste faible partout. Un
verdict « indetermine » sur une bande basse NE SE LIT PAS comme une equivalence. Le
script ecrit ce rappel dans sa sortie, a cote de chaque verdict indetermine.

La voie REST est reimplementee ici (via 12_accord_plancher07.py) et son autotest sans
reseau sur les 1 967 variants du panel doit passer avant toute mesure.
"""
import gzip
import importlib.util
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import norm, spearmanr

ICI = Path(__file__).resolve().parent
RACINE = ICI.parent
RESULTS = RACINE / "results"


def _charge(nom, fichier):
    spec = importlib.util.spec_from_file_location(nom, ICI / fichier)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


AC = _charge("acc12", "12_accord_plancher07.py")      # voie REST + garde-fous
EV = _charge("ev07", "04_evaluate07.py")              # AurocPondere, verdict, MARGE

# --- Constantes de l'amendement, section 12. Aucune n'est rechoisie ici. ---
BANDES = [("B1", 50, 74), ("B2", 75, 99), ("B3", 100, 137),
          ("B4", 138, 199), ("B5", 200, 299), ("B6", 300, 10 ** 9)]
N_PAR_BANDE = 60
GRAINE = 0
N_BOOTSTRAP = 10_000
MARGE = EV.MARGE
Z_NU = float(norm.ppf(0.975))
Z_BONF = float(norm.ppf(1 - 0.025 / len(BANDES)))
# Les quatre verdicts que 04_evaluate07.py peut rendre. « le premier apporte » et
# « le second apporte » valent ici « difference etablie », dans un sens ou l'autre.
VERDICTS_CONNUS = ("equivalence", "le premier apporte", "le second apporte",
                   "indetermine")
VERDICT_EQUIVALENCE = "equivalence"
RAPPEL_INDETERMINE = (
    "un indetermine N'EST PAS une equivalence : le banc (618cd8e) a montre que la "
    "branche d'equivalence est morte sous 0,80 de variants au score identique")


def selection():
    """Les six bandes et leurs 60 genes, par le tirage declare en section 12."""
    ortho, par_gene, _ = AC.groupes()
    eligibles = sorted(g for g in ortho if par_gene.get(g))
    bandes, vus = {}, {}
    for nom, bas, haut in BANDES:
        dans = [g for g in eligibles if bas <= ortho[g] <= haut]
        if len(dans) < N_PAR_BANDE:
            sys.exit(f"ARRET : la bande {nom} ({bas}-{haut}) ne compte que "
                     f"{len(dans)} genes eligibles, moins que les {N_PAR_BANDE} "
                     f"que la section 12 declare tirer. La grille annoncee ne peut "
                     f"pas etre honoree ; un garde-fou qui ne peut pas verifier "
                     f"echoue, il ne passe pas.")
        tires = sorted(np.random.default_rng(GRAINE).choice(
            dans, size=N_PAR_BANDE, replace=False).tolist())
        for g in tires:
            if g in vus:
                sys.exit(f"ARRET : le gene {g} tombe dans les bandes {vus[g]} et "
                         f"{nom}. Les bandes doivent etre disjointes.")
            vus[g] = nom
        bandes[nom] = {"bornes": [bas, haut if haut < 10 ** 9 else None],
                       "n_genes_eligibles": len(dans), "genes": tires}
    return ortho, par_gene, bandes


def apparie(genes, par_gene):
    """Apparie les variants d'une bande entre les deux voies. Budget qui doit boucler."""
    rejets = {"sequence du proteome absente": 0, "aucune homologie rendue": 0,
              "moins de 50 orthologues cote REST": 0, "sequence source discordante": 0,
              "position hors sequence REST": 0, "residu sauvage discordant": 0,
              "profondeur REST sous le seuil": 0, "colonne REST vide": 0}
    exclus_genes, lignes = {}, []
    total = sum(len(par_gene[g]) for g in genes)
    for g in sorted(genes):
        f = AC.CACHE / f"{g}.json.gz"
        homs = AC.homologies(f)
        ref = AC.sequence_proteome(g)
        motif = None
        if ref is None:
            motif = "sequence du proteome absente"
        elif not homs:
            motif = "aucune homologie rendue"
        elif len(homs) < AC.MIN_ORTHOLOGUES:
            motif = "moins de 50 orthologues cote REST"
        elif homs[0]["source"]["align_seq"].replace("-", "") != ref:
            motif = "sequence source discordante"
        if motif:
            exclus_genes[g] = motif
            rejets[motif] += len(par_gene[g])
            continue
        comptes, prof = AC.colonnes_rest(homs, ref)
        for x in par_gene[g]:
            i = int(x["pos"]) - 1
            if i < 0 or i >= len(prof):
                rejets["position hors sequence REST"] += 1
            elif ref[i] != AC.AA[int(x["iwt"])]:
                rejets["residu sauvage discordant"] += 1
            elif int(prof[i]) < int(AC.PROFONDEUR):
                rejets["profondeur REST sous le seuil"] += 1
            else:
                s = AC.scores_position(comptes, i, AC.AA[int(x["imut"])])
                if s is None:
                    rejets["colonne REST vide"] += 1
                else:
                    lignes.append({
                        "gene": g, "label": int(x["label"]),
                        "rest": float(s["cons_jsd"]), "masse": float(x["cons_jsd"]),
                        "prof_rest": int(prof[i]),
                        "prof_masse": int(x["profondeur_colonne"])})
    retenus = len(lignes)
    if total != retenus + sum(rejets.values()):
        sys.exit(f"ARRET : le bilan au niveau variant ne boucle pas : {total} "
                 f"variants dans la selection, {retenus} apparies et "
                 f"{sum(rejets.values())} rejetes. Un bilan qui ne boucle pas cache "
                 f"des variants ; il echoue, il ne passe pas.")
    return lignes, rejets, exclus_genes, total


def intervalle(lignes):
    """Delta d'AUROC et bootstrap de grappe par gene. Rend aussi les bornes brutes."""
    y = np.array([l["label"] for l in lignes], dtype=np.int64)
    a = np.array([l["rest"] for l in lignes])
    b = np.array([l["masse"] for l in lignes])
    if y.sum() < 2 or (len(y) - y.sum()) < 2:
        return None
    gu, gi = np.unique([l["gene"] for l in lignes], return_inverse=True)
    K = len(gu)
    fa, fb = EV.AurocPondere(a, y), EV.AurocPondere(b, y)
    un = np.ones(len(y))
    delta = fa(un) - fb(un)
    rng = np.random.default_rng(GRAINE)
    tir = np.empty(N_BOOTSTRAP)
    for t in range(N_BOOTSTRAP):
        w = np.bincount(rng.integers(0, K, K), minlength=K).astype(float)[gi]
        tir[t] = fa(w) - fb(w)
    fin = tir[np.isfinite(tir)]
    part_finie = fin.size / N_BOOTSTRAP
    if part_finie < 0.90:
        return {"delta": float(delta), "part_tirages_finis": float(part_finie),
                "verdict": "non evaluable",
                "pourquoi": "moins de 90 % de tirages finis"}
    se = float(fin.std(ddof=1))
    # Une equivalence exige |delta| + z*se <= marge. Donc AUCUN delta, meme nul, ne
    # peut la rendre si z*se depasse deja la marge. On enregistre ce plafond et on
    # dit, bande par bande, si l'equivalence y etait atteignable : sinon un
    # « indetermine » ne mesure que l'imprecision de la bande.
    atteignable = bool(Z_BONF * se <= MARGE)
    out = {"delta": float(delta), "n_genes": int(K), "n_variants": int(len(y)),
           "n_pathogenes": int(y.sum()), "part_tirages_finis": float(part_finie),
           "ecart_type_de_grappe": se,
           "equivalence_atteignable_a_delta_nul": atteignable,
           "demi_largeur_bonferroni": float(Z_BONF * se),
           "ic_percentile_non_corrige": [float(np.percentile(fin, 2.5)),
                                         float(np.percentile(fin, 97.5))],
           "ic_normal_non_corrige": [float(delta - Z_NU * se),
                                     float(delta + Z_NU * se)],
           "ic_normal_bonferroni": [float(delta - Z_BONF * se),
                                    float(delta + Z_BONF * se)]}
    lo, hi = out["ic_normal_bonferroni"]
    out["verdict"] = EV.verdict(lo, hi, MARGE)
    out["verdict_non_corrige"] = EV.verdict(*out["ic_normal_non_corrige"], MARGE)
    # 04_evaluate07.py rend « equivalence », « le premier apporte », « le second
    # apporte » ou « indetermine ». Une premiere version de ce script filtrait sur
    # les noms de branches du banc (« atteinte »), qui ne sont pas ceux-la : la
    # reponse annoncait « aucune bande equivalente » alors que deux l'etaient, sans
    # rien signaler. Un filtre qui ne reconnait pas ce qu'il filtre doit echouer,
    # pas compter zero.
    if out["verdict"] not in VERDICTS_CONNUS:
        sys.exit(f"ARRET : verdict inattendu '{out['verdict']}' rendu par "
                 f"04_evaluate07.py. Le depouillement ne sait pas le classer et "
                 f"compterait silencieusement faux.")
    if out["verdict"] == "indetermine":
        out["rappel"] = RAPPEL_INDETERMINE
        if not atteignable:
            out["rappel_atteignabilite"] = (
                f"dans cette bande, l'equivalence n'etait atteignable sous AUCUN "
                f"delta : la demi-largeur de l'intervalle corrige "
                f"({Z_BONF * se:.5f}) depasse deja la marge ({MARGE:.6f}). Cet "
                f"indetermine mesure l'imprecision de la bande, pas un desaccord "
                f"des deux voies.")
    return out


def descriptif(lignes):
    """La courbe qui accompagne la regle. L'amendement interdit d'y lire un seuil."""
    a = np.array([l["rest"] for l in lignes])
    b = np.array([l["masse"] for l in lignes])
    ident = int(np.sum(a == b))
    memes_prof = int(np.sum([l["prof_rest"] == l["prof_masse"] for l in lignes]))
    par_gene = {}
    for l in lignes:
        par_gene.setdefault(l["gene"], []).append(l["rest"] == l["masse"])
    rho = spearmanr(a, b).statistic if len(a) > 2 else float("nan")
    return {
        "n_variants_apparies": len(lignes),
        "n_variants_au_score_identique": ident,
        "part_variants_au_score_identique": ident / len(lignes) if lignes else None,
        "n_variants_a_profondeur_identique": memes_prof,
        "part_variants_a_profondeur_identique":
            memes_prof / len(lignes) if lignes else None,
        "n_genes_apparies": len(par_gene),
        "n_genes_sans_aucune_divergence": sum(1 for v in par_gene.values() if all(v)),
        "ecart_maximum": float(np.max(np.abs(a - b))) if lignes else None,
        "spearman_rho": float(rho) if rho == rho else None,
        "avertissement": "descriptif : la section 12 interdit de lire un seuil dans "
                         "ces parts. Seule la regle d'equivalence tranche.",
    }


def main():
    auto = AC.autotest_panel()
    print(f"autotest de la voie REST : {auto['n_variants_rejoues']} variants du panel "
          f"rejoues, accord exact sur les trois scores et les profondeurs\n", flush=True)

    ortho, par_gene, bandes = selection()

    # Garde-fou de release, avant tout telechargement. 12_accord_plancher07.py le
    # porte dans son main() et non dans une fonction : il est donc refait ici
    # plutot que de modifier un script deja commite.
    info, soft = AC.appelle("/info/data"), AC.appelle("/info/software")
    releases = info.get("releases") or []
    if list(releases) != [AC.RELEASE_EXIGEE]:
        sys.exit(f"ARRET : REST annonce la ou les releases {releases}, et non "
                 f"[{AC.RELEASE_EXIGEE}] — celle des dumps et celle interrogee par "
                 f"l'analyse 05. Un ecart entre les deux voies ne serait plus "
                 f"attribuable a la methode. La mesure est abandonnee, comme le "
                 f"pre-enregistrement l'exige.")
    print(f"release : releases={releases} REST={soft.get('release')} — conforme",
          flush=True)
    prov = {"source": "Ensembl Compara, /homology/symbol/human/{gene}",
            "releases": list(releases), "rest_version": soft.get("release"),
            "agent": AC.AGENT}

    tous = sorted({g for b in bandes.values() for g in b["genes"]})
    manquants = [g for g in tous if not (AC.CACHE / f"{g}.json.gz").exists()]
    print(f"{len(manquants)} genes a telecharger sur {len(tous)}", flush=True)
    for k, g in enumerate(manquants, 1):
        t = time.perf_counter()
        d = AC.appelle(f"/homology/symbol/human/{g}?type=orthologues"
                       "&sequence=protein&format=full")
        dt = time.perf_counter() - t
        homs = d["data"][0]["homologies"] if d.get("data") else []
        d["_provenance"] = {
            "n_homologies": len(homs),
            "n_especes": len({h["target"]["species"] for h in homs}),
            "proteines_source": sorted({h["source"]["protein_id"] for h in homs}),
            "horodatage_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "duree_s": round(dt, 2)}
        with gzip.open(AC.CACHE / f"{g}.json.gz", "wt", encoding="utf-8") as fh:
            json.dump(d, fh)
        if k % 25 == 0 or k == len(manquants):
            print(f"  {k}/{len(manquants)}", flush=True)
        time.sleep(AC.PAUSE)

    sortie = {
        "question": "a partir de combien d'orthologues retenus les deux voies "
                    "d'alignement rendent-elles le meme classement ?",
        "pre_enregistrement": "QUESTION-07.md section 12, commit 2adb694, ecrite "
                              "avant ce script",
        "banc_d_essai": "13_banc_seuils07.py, commit 618cd8e, passe avant "
                        "l'amendement ; toutes les branches vivantes",
        "statut": "mesure primaire avec regle de decision pre-enregistree ; aucun "
                  "verdict des hypotheses H1 a H4b de l'analyse 07 n'en depend",
        "score": "cons_jsd", "profondeur": int(AC.PROFONDEUR),
        "marge_equivalence": MARGE, "n_bandes": len(BANDES),
        "z_non_corrige": Z_NU, "z_bonferroni": Z_BONF,
        "correction_de_multiplicite":
            f"Bonferroni sur {len(BANDES)} bandes, declare en section 12 parce que la "
            f"reponse retenue est la plus petite bande qui passe, donc une selection "
            f"sur les donnees. Les intervalles corriges tranchent ; les non corriges "
            f"sont publies a cote.",
        "asymetrie_declaree": RAPPEL_INDETERMINE,
        "ecart_type_de_grappe_maximal_pour_une_equivalence": MARGE / Z_BONF,
        "pourquoi_ce_plafond": (
            "une equivalence exige |delta| + z*se <= marge ; une bande dont z*se "
            "depasse deja la marge ne peut pas etre jugee equivalente, quel que "
            "soit son delta. Le plafond est donc marge / z."),
        "release_exigee": AC.RELEASE_EXIGEE,
        "provenance_rest": prov,
        "autotest_voie_rest": auto,
        "bandes": {},
    }

    for nom, bas, haut in BANDES:
        b = bandes[nom]
        lignes, rejets, exclus, total = apparie(b["genes"], par_gene)
        ort = [ortho[g] for g in b["genes"]]
        bloc = {
            "bornes_declarees": b["bornes"],
            "n_genes_eligibles_dans_la_bande": b["n_genes_eligibles"],
            "n_genes_tires": len(b["genes"]),
            "orthologues_retenus": {"min": int(min(ort)), "median": float(np.median(ort)),
                                    "max": int(max(ort))},
            "bilan": {"n_variants_dans_la_selection": total,
                      "n_variants_apparies": len(lignes),
                      "rejets_par_motif": rejets,
                      "genes_exclus": exclus},
        }
        if lignes:
            bloc["descriptif"] = descriptif(lignes)
            bloc["regle"] = intervalle(lignes)
        else:
            bloc["regle"] = {"verdict": "non evaluable",
                             "pourquoi": "aucun variant apparie"}
        sortie["bandes"][nom] = bloc
        d = bloc.get("descriptif") or {}
        r = bloc.get("regle") or {}
        print(f"{nom} {bas:4d}-{haut if haut < 10**9 else 0:<6d} "
              f"genes {len(exclus):2d} exclus  variants {len(lignes):4d}  "
              f"identiques {d.get('part_variants_au_score_identique', 0):.3f}  "
              f"delta {r.get('delta', float('nan')):+.5f}  "
              f"IC_bonf [{r.get('ic_normal_bonferroni', [float('nan')]*2)[0]:+.5f} ; "
              f"{r.get('ic_normal_bonferroni', [float('nan')]*2)[1]:+.5f}]  "
              f"-> {r.get('verdict')}", flush=True)

    # La reponse : la plus petite bande jugee equivalente, section 12.
    equiv = [n for n, _, _ in BANDES
             if sortie["bandes"][n]["regle"].get("verdict") == VERDICT_EQUIVALENCE]
    incapables = [n for n, _, _ in BANDES
                  if sortie["bandes"][n]["regle"].get(
                      "equivalence_atteignable_a_delta_nul") is False]
    sortie["reponse"] = {
        "plus_petite_bande_equivalente": equiv[0] if equiv else None,
        "bandes_equivalentes": equiv,
        "lecture": (
            f"les deux voies sont jugees equivalentes a partir de la bande "
            f"{equiv[0]}, au sens de la marge pre-enregistree et apres correction "
            f"de multiplicite" if equiv else
            "aucune bande ne satisfait la regle d'equivalence. Ce n'est PAS un "
            "constat de difference : le banc a montre d'avance que la branche "
            "d'equivalence est exigeante et que la branche de difference est "
            "faible a cette taille d'echantillon."),
        "bandes_ou_l_equivalence_etait_inatteignable": incapables,
        "mise_en_garde_centrale": (
            f"les bandes {', '.join(incapables)} ne pouvaient pas etre jugees "
            f"equivalentes sous AUCUN delta : leur intervalle corrige est plus large "
            f"que la marge. Le seuil rendu par la regle marque donc d'abord l'endroit "
            f"ou la mesure devient assez precise, et non l'endroit ou les deux voies "
            f"deviennent equivalentes. A 60 genes par bande, la regle mesure autant la "
            f"precision que l'accord." if incapables else
            "toutes les bandes pouvaient etre jugees equivalentes a delta nul."),
        "ce_que_ca_ne_dit_pas": [
            "pas un seuil fin : la reponse est une bande, large de 25 a 100 "
            "orthologues, et sa frontiere n'est pas un resultat",
            "pas laquelle des deux voies a raison : une equivalence d'AUROC dit que "
            "les deux classent aussi bien, pas qu'elles classent juste",
            "pas un effet causal du nombre d'orthologues : les genes a peu "
            "d'orthologues different des autres par bien plus que ce nombre",
            "pas une propriete de toute la bande : 60 genes tires dans une bande qui "
            "en compte jusqu'a 3 327, et les genes sans variant evalue ne sont pas "
            "tirables",
            "rien sur cons_entropie ni cons_freq_mutant, hors de la regle",
            "pas l'endroit ou les voies deviennent equivalentes, mais l'endroit ou "
            "l'intervalle devient plus etroit que la marge : voir "
            "mise_en_garde_centrale",
        ],
    }
    (RESULTS / "convergence_voies07.json").write_text(
        json.dumps(sortie, indent=1, ensure_ascii=True), encoding="utf-8")
    print(f"\nreponse : {sortie['reponse']['lecture']}")
    print(f"\n{RESULTS / 'convergence_voies07.json'}")


if __name__ == "__main__":
    main()
