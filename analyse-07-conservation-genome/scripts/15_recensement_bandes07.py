"""Recensement des bandes intermediaires d'orthologues, et loi d'echelle de la precision.

Met en oeuvre QUESTION-07.md section 13, commitee en fe0642c AVANT ce script. Cette
section acte un RENONCEMENT : le banc (5bd9593) a declare mortes les deux branches
decisives de la regle d'equivalence sous la dispersion reellement sondee, et elargir
l'echantillon ne la rendra decisive a aucune taille accessible. La regle est donc
calculee et publiee ici pour continuite avec la section 12, jamais comme mesure
primaire, et son indetermination NE VAUT PAS accord.

CE QUI EST MESURE
=================
1. LE RECENSEMENT. Pour B2 (75-99 orthologues) et B3 (100-137), tous les genes
   eligibles - un gene de la bande portant au moins un variant evalue a la profondeur
   20. Les quantites descriptives y sont donc des COMPTES COMPLETS, pas des
   estimations. B4 (138-199) reste un tirage de 600 genes sur 1 887, graine 0.
2. LA LOI D'ECHELLE DE LA PRECISION, mesuree et non supposee : l'ecart-type de grappe
   a plusieurs tailles de sous-echantillon emboitees, avec replicats, jusqu'a la
   taille complete de la bande. Si la precision s'achetait en ajoutant des genes,
   se x racine(K) serait constant. La sonde preliminaire, qui ne depassait pas 59
   genes, le voyait MONTER. Aucun seuil n'est pre-enregistre et aucun verdict n'en
   depend.

La voie REST est reimplementee via 12_accord_plancher07.py et son autotest sans reseau
sur les 1 967 variants du panel doit passer avant toute mesure. L'appariement par
bande et son bilan viennent de 14_convergence_voies07.py.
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
RESULTS = ICI.parent / "results"


def _charge(nom, fichier):
    spec = importlib.util.spec_from_file_location(nom, ICI / fichier)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


AC = _charge("acc12", "12_accord_plancher07.py")
EV = _charge("ev07", "04_evaluate07.py")
CV = _charge("cv14", "14_convergence_voies07.py")

# --- Constantes de la section 13. Aucune n'est rechoisie ici. ---
BANDES = [("B2", 75, 99, None), ("B3", 100, 137, None), ("B4", 138, 199, 600)]
GRAINE = 0
N_BOOTSTRAP = 10_000
N_BOOTSTRAP_ECHELLE = 800     # la courbe d'echelle en demande beaucoup : moins par point
N_REPLICATS_ECHELLE = 6
MARGE = EV.MARGE
N_BANDES = len(BANDES)
Z_BONF = float(norm.ppf(1 - 0.025 / N_BANDES))
PLAFOND_SE = MARGE / Z_BONF

REGLE_ABANDONNEE = (
    "la regle d'equivalence n'est PAS la mesure primaire de cette section : le banc "
    "13_banc_seuils07.py (commit 5bd9593) a declare ses deux branches decisives mortes "
    "sous la dispersion reellement sondee, et la section 13 l'a abandonnee pour ces "
    "bandes avant toute mesure. Elle est calculee ici pour continuite avec la section "
    "12. Un verdict indetermine NE VAUT PAS un accord des deux voies.")


def selection():
    """Les trois bandes : recensement complet pour B2 et B3, tirage pour B4."""
    ortho, par_gene, _ = CV.selection()
    eligibles = sorted(g for g in ortho if par_gene.get(g))
    bandes, vus = {}, {}
    for nom, bas, haut, tirage in BANDES:
        dans = sorted(g for g in eligibles if bas <= ortho[g] <= haut)
        if tirage is None:
            pris, mode = dans, "recensement complet de la bande"
        else:
            if len(dans) < tirage:
                sys.exit(f"ARRET : la bande {nom} ne compte que {len(dans)} genes "
                         f"eligibles, moins que les {tirage} que la section 13 declare "
                         f"tirer. La grille annoncee ne peut pas etre honoree.")
            pris = sorted(np.random.default_rng(GRAINE).choice(
                dans, size=tirage, replace=False).tolist())
            mode = f"tirage sans remise de {tirage} genes, graine {GRAINE}"
        for g in pris:
            if g in vus:
                sys.exit(f"ARRET : le gene {g} tombe dans {vus[g]} et {nom}. Les "
                         f"bandes doivent etre disjointes.")
            vus[g] = nom
        bandes[nom] = {"bornes_declarees": [bas, haut], "mode": mode,
                       "n_genes_eligibles": len(dans), "genes": pris}
    return ortho, par_gene, bandes


def _se_de_grappe(lignes, n_tirages, graine):
    """Ecart-type de grappe du delta d'AUROC, et part de tirages finis."""
    y = np.array([l["label"] for l in lignes], dtype=np.int64)
    if y.sum() < 3 or (len(y) - y.sum()) < 3:
        return None
    a = np.array([l["rest"] for l in lignes])
    b = np.array([l["masse"] for l in lignes])
    gu, gi = np.unique([l["gene"] for l in lignes], return_inverse=True)
    K = len(gu)
    fa, fb = EV.AurocPondere(a, y), EV.AurocPondere(b, y)
    rng = np.random.default_rng(graine)
    tir = np.empty(n_tirages)
    for t in range(n_tirages):
        w = np.bincount(rng.integers(0, K, K), minlength=K).astype(float)[gi]
        tir[t] = fa(w) - fb(w)
    fin = tir[np.isfinite(tir)]
    if fin.size < 0.9 * n_tirages:
        return None
    un = np.ones(len(y))
    return {"delta": float(fa(un) - fb(un)), "se": float(fin.std(ddof=1)),
            "n_genes": int(K), "n_variants": int(len(y)),
            "n_pathogenes": int(y.sum()),
            "part_tirages_finis": float(fin.size / n_tirages)}


def loi_d_echelle(lignes):
    """se a plusieurs tailles de sous-echantillon de GENES, avec replicats.

    Descriptif : aucun seuil pre-enregistre. Si la precision s'achetait en ajoutant
    des genes, se x racine(K) serait constant.
    """
    par_g = {}
    for l in lignes:
        par_g.setdefault(l["gene"], []).append(l)
    gu = sorted(par_g)
    tailles = [k for k in (25, 50, 100, 200, 400, len(gu)) if k <= len(gu)]
    if tailles[-1] != len(gu):
        tailles.append(len(gu))
    points = []
    for K in sorted(set(tailles)):
        ses = []
        nrep = 1 if K == len(gu) else N_REPLICATS_ECHELLE
        for rep in range(nrep):
            sous = np.random.default_rng(1000 + rep).choice(gu, size=K, replace=False)
            sl = [l for g in sous for l in par_g[g]]
            r = _se_de_grappe(sl, N_BOOTSTRAP_ECHELLE, GRAINE)
            if r:
                ses.append(r["se"])
        if ses:
            m = float(np.mean(ses))
            points.append({"K": int(K), "n_replicats": len(ses),
                           "se_moyen": m, "se_median": float(np.median(ses)),
                           "se_fois_racine_K": m * float(np.sqrt(K))})
    # Constante de la loi, estimee par la MEDIANE des se x racine(K) et non leur
    # moyenne : un seul point aberrant - il y en a un sur B2 - deplacerait la moyenne.
    # Si la loi en 1/racine(K) tient, cette constante resume toute la courbe, et le
    # nombre de genes qu'il faudrait pour descendre sous le plafond d'atteignabilite
    # s'en deduit. C'est une EXTRAPOLATION, declaree telle : elle suppose que la loi
    # continue de tenir au-dela du dernier point mesure.
    out = {
        "avertissement": "descriptif : aucun seuil n'est pre-enregistre et aucun "
                         "verdict n'en depend. La section 13 interdit d'y lire une "
                         "regle apres coup.",
        "lecture": "si la precision s'achetait en ajoutant des genes, se x racine(K) "
                   "serait constant d'un point a l'autre.",
        "points": points,
    }
    if points:
        c = float(np.median([p["se_fois_racine_K"] for p in points]))
        k_needed = int(np.ceil((c / PLAFOND_SE) ** 2))
        out["constante_se_fois_racine_K_mediane"] = c
        out["ecart_relatif_max_a_la_constante"] = float(max(
            abs(p["se_fois_racine_K"] - c) for p in points) / c)
        out["n_genes_pour_atteindre_le_plafond"] = k_needed
        out["extrapolation"] = (
            "nombre de genes qu'il faudrait pour que l'ecart-type de grappe passe "
            "sous le plafond d'atteignabilite, SI la loi en 1/racine(K) continue de "
            "tenir au-dela du dernier point mesure. Ce n'est pas une mesure et "
            "aucun verdict n'en depend.")
    return out


def main():
    auto = AC.autotest_panel()
    print(f"autotest de la voie REST : {auto['n_variants_rejoues']} variants du panel "
          f"rejoues a l'identique\n", flush=True)

    ortho, par_gene, bandes = selection()
    for nom, b in bandes.items():
        print(f"  {nom} {b['bornes_declarees']} : {len(b['genes'])} genes pris sur "
              f"{b['n_genes_eligibles']} eligibles — {b['mode']}")

    info, soft = AC.appelle("/info/data"), AC.appelle("/info/software")
    releases = info.get("releases") or []
    if list(releases) != [AC.RELEASE_EXIGEE]:
        sys.exit(f"ARRET : REST annonce {releases}, et non [{AC.RELEASE_EXIGEE}] — "
                 f"celle des dumps et celle interrogee par l'analyse 05. Un ecart "
                 f"entre les deux voies ne serait plus attribuable a la methode. La "
                 f"mesure est abandonnee, comme le pre-enregistrement l'exige.")
    print(f"\nrelease : {releases} / REST {soft.get('release')} — conforme", flush=True)

    tous = sorted({g for b in bandes.values() for g in b["genes"]})
    manquants = [g for g in tous if not (AC.CACHE / f"{g}.json.gz").exists()]
    print(f"{len(manquants)} genes a telecharger sur {len(tous)} "
          f"({len(tous) - len(manquants)} deja en cache)", flush=True)
    t0 = time.perf_counter()
    for k, g in enumerate(manquants, 1):
        t = time.perf_counter()
        d = AC.appelle(f"/homology/symbol/human/{g}?type=orthologues"
                       "&sequence=protein&format=full")
        homs = d["data"][0]["homologies"] if d.get("data") else []
        d["_provenance"] = {
            "n_homologies": len(homs),
            "n_especes": len({h["target"]["species"] for h in homs}),
            "proteines_source": sorted({h["source"]["protein_id"] for h in homs}),
            "horodatage_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "duree_s": round(time.perf_counter() - t, 2)}
        with gzip.open(AC.CACHE / f"{g}.json.gz", "wt", encoding="utf-8") as fh:
            json.dump(d, fh)
        if k % 100 == 0 or k == len(manquants):
            reste = (len(manquants) - k) * (time.perf_counter() - t0) / k
            print(f"  {k}/{len(manquants)}  (reste ~{reste / 60:.0f} min)", flush=True)
        time.sleep(AC.PAUSE)

    sortie = {
        "question": "quelle part du desaccord des deux voies les bandes intermediaires "
                    "portent-elles, et la precision s'achete-t-elle en ajoutant des "
                    "genes ?",
        "pre_enregistrement": "QUESTION-07.md section 13, commit fe0642c, ecrite avant "
                              "ce script",
        "banc_d_essai": "13_banc_seuils07.py, commit 5bd9593 : la regle d'equivalence "
                        "elargie a ses deux branches decisives MORTES, et la section 13 "
                        "l'a abandonnee pour ces bandes",
        "statut": "descriptif. Deux mesures, toutes deux sans regle de decision : un "
                  "recensement et une loi d'echelle. Aucun verdict de l'analyse 07 "
                  "n'en depend.",
        "regle_equivalence_abandonnee": REGLE_ABANDONNEE,
        "score": "cons_jsd", "profondeur": int(AC.PROFONDEUR),
        "marge_equivalence": MARGE, "z_bonferroni": Z_BONF,
        "ecart_type_de_grappe_maximal_pour_une_equivalence": PLAFOND_SE,
        "release_exigee": AC.RELEASE_EXIGEE,
        "provenance_rest": {"source": "Ensembl Compara, /homology/symbol/human/{gene}",
                            "releases": list(releases),
                            "rest_version": soft.get("release"), "agent": AC.AGENT,
                            "n_genes": len(tous)},
        "autotest_voie_rest": auto,
        "bandes": {},
    }
    exclus_csv = ["bande,gene,motif"]

    for nom, bas, haut, _ in BANDES:
        b = bandes[nom]
        print(f"\n--- {nom} ---", flush=True)
        lignes, rejets, exclus, total = CV.apparie(b["genes"], par_gene)
        for g in sorted(exclus):
            exclus_csv.append(f"{nom},{g},{exclus[g]}")
        ort = [ortho[g] for g in b["genes"]]
        bloc = {
            "bornes_declarees": b["bornes_declarees"], "mode": b["mode"],
            "n_genes_eligibles_dans_la_bande": b["n_genes_eligibles"],
            "n_genes_pris": len(b["genes"]),
            "recensement_complet": b["mode"].startswith("recensement"),
            "orthologues_retenus": {"min": int(min(ort)),
                                    "median": float(np.median(ort)),
                                    "max": int(max(ort))},
            "bilan": {"n_variants_dans_la_selection": total,
                      "n_variants_apparies": len(lignes),
                      "n_genes_exclus": len(exclus),
                      "rejets_par_motif": rejets,
                      "detail_genes_exclus": "results/exclus_recensement07.csv"},
        }
        if lignes:
            a = np.array([l["rest"] for l in lignes])
            m = np.array([l["masse"] for l in lignes])
            par_g = {}
            for l in lignes:
                par_g.setdefault(l["gene"], []).append(l["rest"] == l["masse"])
            ident = int(np.sum(a == m))
            prof = int(np.sum([l["prof_rest"] == l["prof_masse"] for l in lignes]))
            bloc["recensement"] = {
                "n_variants_apparies": len(lignes),
                "n_variants_au_score_identique": ident,
                "part_variants_au_score_identique": ident / len(lignes),
                "n_variants_a_profondeur_identique": prof,
                "part_variants_a_profondeur_identique": prof / len(lignes),
                "n_genes_apparies": len(par_g),
                "n_genes_sans_aucune_divergence": sum(1 for v in par_g.values()
                                                      if all(v)),
                "part_genes_sans_aucune_divergence":
                    sum(1 for v in par_g.values() if all(v)) / len(par_g),
                "ecart_maximum": float(np.max(np.abs(a - m))),
                "spearman_rho": float(spearmanr(a, m).statistic),
            }
            r = _se_de_grappe(lignes, N_BOOTSTRAP, GRAINE)
            if r:
                lo, hi = r["delta"] - Z_BONF * r["se"], r["delta"] + Z_BONF * r["se"]
                r.update({
                    "ic_normal_bonferroni": [float(lo), float(hi)],
                    "equivalence_atteignable_a_delta_nul": bool(
                        Z_BONF * r["se"] <= MARGE),
                    "verdict_pour_continuite": EV.verdict(lo, hi, MARGE),
                    "avertissement": REGLE_ABANDONNEE})
            bloc["regle_pour_continuite"] = r
            print(f"  variants {len(lignes)}  identiques "
                  f"{bloc['recensement']['part_variants_au_score_identique']:.4f}  "
                  f"rho {bloc['recensement']['spearman_rho']:.4f}", flush=True)
            bloc["loi_d_echelle"] = loi_d_echelle(lignes)
            kn = bloc["loi_d_echelle"].get("n_genes_pour_atteindre_le_plafond")
            if kn is not None:
                el = bloc["n_genes_eligibles_dans_la_bande"]
                bloc["loi_d_echelle"]["la_bande_contient_assez_de_genes"] = bool(kn <= el)
                bloc["loi_d_echelle"]["n_genes_eligibles_dans_la_bande"] = el
                bloc["loi_d_echelle"]["lecture_du_deficit"] = (
                    f"la bande compte {el} genes eligibles et il en faudrait {kn} : "
                    f"{'elle en contient assez' if kn <= el else 'elle n en contient PAS assez, si bien quun recensement complet ne suffit pas'}")
            for p in bloc["loi_d_echelle"]["points"]:
                print(f"    K={p['K']:>4} se={p['se_moyen']:.5f} "
                      f"se*racine(K)={p['se_fois_racine_K']:.5f}", flush=True)
        sortie["bandes"][nom] = bloc

    # Les genes exclus vont en CSV, pas dans le JSON : meme raison mesuree qu'en
    # f7f5412 et b909a14. Un recensement complet peut en exclure plusieurs centaines,
    # et leurs symboles n'ont rien a faire dans un fichier que le verificateur indexe.
    (RESULTS / "exclus_recensement07.csv").write_text(
        "\n".join(exclus_csv) + "\n", encoding="utf-8")

    (RESULTS / "recensement_bandes07.json").write_text(
        json.dumps(sortie, indent=1, ensure_ascii=True), encoding="utf-8")
    print(f"\n{RESULTS / 'recensement_bandes07.json'}")
    print(f"{RESULTS / 'exclus_recensement07.csv'} ({len(exclus_csv) - 1} genes exclus)")


if __name__ == "__main__":
    main()
