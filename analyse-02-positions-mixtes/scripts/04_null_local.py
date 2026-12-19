"""Nul C : permutation des etiquettes confinee a des fenetres de W residus.

Voir QUESTION.md section 8 (amendement commite AVANT ce calcul).

Le nul B permute sur tout le gene et confond donc regroupement au residu et
segregation regionale. Le nul C conditionne sur la composition locale en etiquettes :
en balayant W, on situe l'echelle spatiale a laquelle le deficit cesse d'etre surprenant.
"""
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import PROCESSED, PROTEOME, RESULTS  # noqa: E402

SEED = 0
N_PERM = 10_000
FENETRES = [5, 10, 25, 50, 100, 200, 500]
TIERS = ["tier2_au_moins_2_etoiles", "tier1_au_moins_1_etoile", "tier3_au_moins_3_etoiles"]

with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
    LONGUEURS = {g: len(s) for g, s in json.load(fh).items()}
census = json.loads((RESULTS / "census.json").read_text())
nulls = json.loads((RESULTS / "nulls.json").read_text())

sortie = {"seed": SEED, "n_permutations": N_PERM, "fenetres_W": FENETRES, "tiers": {}}

for tier in TIERS:
    with gzip.open(PROCESSED / f"variants_{tier}.json.gz", "rt", encoding="utf-8") as fh:
        par_gene = json.load(fh)
    genes = sorted(par_gene)
    gi = {g: i for i, g in enumerate(genes)}
    gene_idx = np.fromiter((gi[g] for g in genes for _ in par_gene[g]), dtype=np.int64)
    pos = np.fromiter((p for g in genes for (p, _) in par_gene[g]), dtype=np.int64)
    lab = np.fromiter((l for g in genes for (_, l) in par_gene[g]), dtype=np.int64)
    L_max = max(LONGUEURS[g] for g in genes)
    ECH = L_max + 2
    cle_pos = gene_idx * ECH + pos

    cles_u, inv_pos, n_par_pos = np.unique(cle_pos, return_inverse=True, return_counts=True)
    mixtes_obs = census[tier]["n_positions_mixtes"]
    multi = n_par_pos >= 2
    cles_multi = cles_u[multi]

    res_tier = {"observe_positions_mixtes": mixtes_obs,
                "n_positions_a_2_variants_ou_plus": int(multi.sum()),
                "par_fenetre": {}}
    print(f"\n=== {tier} : {mixtes_obs} mixtes observees, "
          f"{int(multi.sum()):,} positions a >= 2 variants ===")
    print(f"{'W':>6s} {'bins':>8s} {'variants':>9s} {'attendu':>9s} {'ecart-type':>10s} "
          f"{'obs/att':>8s} {'p':>8s}")

    for W in FENETRES:
        t0 = time.time()
        bin_local = (pos - 1) // W
        n_bin_max = L_max // W + 2
        cle_bin = gene_idx * n_bin_max + bin_local

        # Un bin sans position a >= 2 variants ne peut produire aucune mixte, sous
        # aucune permutation interne au bin : l'ecarter est exact.
        bins_utiles = np.unique(cle_bin[np.isin(cle_pos, cles_multi)])
        garde = np.isin(cle_bin, bins_utiles)
        cb, cp, lb = cle_bin[garde], cle_pos[garde], lab[garde]
        # un bin ou toutes les etiquettes sont identiques ne peut rien produire non plus
        _, inv_b = np.unique(cb, return_inverse=True)
        n_b_bin = np.bincount(inv_b)
        n_p_bin = np.bincount(inv_b, weights=lb.astype(np.float64))
        bins_melanges = (n_p_bin > 0) & (n_p_bin < n_b_bin)
        garde2 = bins_melanges[inv_b]
        cb, cp, lb = cb[garde2], cp[garde2], lb[garde2]

        if cb.size == 0:
            res_tier["par_fenetre"][str(W)] = {
                "n_bins_actifs": 0, "n_variants_permutes": 0, "attendu_mixtes": 0.0,
                "ecart_type": 0.0, "ratio_observe_sur_attendu": None, "p_unilateral": None,
                "intervalle_95": [0.0, 0.0],
                "note": "aucun bin ne contient les deux classes a cette echelle",
            }
            print(f"{W:6d} {0:8d} {0:9d}  (aucun bin mixte a cette echelle)")
            continue

        base_bin = np.unique(cb, return_inverse=True)[1].astype(np.float64)
        est_multi = np.isin(cp, cles_multi)
        _, inv_m = np.unique(cp[est_multi], return_inverse=True)
        tot_m = np.bincount(inv_m)
        n_pos_m = tot_m.size

        rng = np.random.default_rng(SEED)
        sim = np.empty(N_PERM, dtype=np.int64)
        for d in range(N_PERM):
            perm = np.argsort(base_bin + rng.random(base_bin.size), kind="stable")
            lp = lb[perm][est_multi].astype(np.float64)
            npos = np.bincount(inv_m, weights=lp, minlength=n_pos_m)
            sim[d] = int(np.count_nonzero((npos > 0) & (npos < tot_m)))

        # Les positions mixtes situees dans un bin ecarte sont deja impossibles sous le
        # nul : l'observe comparable est l'observe complet, et les bins ecartes
        # contribuent 0 a l'attendu comme a l'observe. Verification :
        # Toute position mixte observee a, par definition, >= 2 variants des deux
        # classes dans un meme bin : elle survit donc forcement aux deux filtres.
        # On le verifie plutot que de le raisonner.
        cles_mixtes_obs = np.intersect1d(np.unique(cle_pos[lab == 1]),
                                         np.unique(cle_pos[lab == 0]),
                                         assume_unique=True)
        assert cles_mixtes_obs.size == mixtes_obs
        assert np.isin(cles_mixtes_obs, cp[est_multi]).all(), (
            f"W={W}: des positions mixtes observees tombent dans un bin ecarte")
        att = float(sim.mean())
        p = float((np.count_nonzero(sim <= mixtes_obs) + 1) / (N_PERM + 1))
        res_tier["par_fenetre"][str(W)] = {
            "n_bins_actifs": int(np.unique(cb).size),
            "n_variants_permutes": int(cb.size),
            "n_positions_testees": int(n_pos_m),
            "attendu_mixtes": att,
            "ecart_type": float(sim.std(ddof=1)),
            "ratio_observe_sur_attendu": mixtes_obs / att if att > 0 else None,
            "intervalle_95": [float(np.percentile(sim, 2.5)),
                              float(np.percentile(sim, 97.5))],
            "p_unilateral": p,
            "secondes": round(time.time() - t0, 1),
        }
        r = res_tier["par_fenetre"][str(W)]
        print(f"{W:6d} {r['n_bins_actifs']:8,d} {r['n_variants_permutes']:9,d} "
              f"{att:9.2f} {r['ecart_type']:10.2f} "
              f"{r['ratio_observe_sur_attendu']:8.3f} {p:8.4f}")
        np.save(RESULTS / f"nulC_{tier}_W{W}.npy", sim)

    # le gene entier ferme la courbe : c'est exactement le nul B
    nb = nulls["tiers"][tier]["nul_B"]
    res_tier["gene_entier_nul_B"] = {
        "attendu_mixtes": nb["attendu_mixtes"],
        "ratio_observe_sur_attendu": nb["ratio_observe_sur_attendu"],
        "p_unilateral": nb["p_unilateral"],
    }
    print(f"{'gene':>6s} {'-':>8s} {'-':>9s} {nb['attendu_mixtes']:9.2f} {'-':>10s} "
          f"{nb['ratio_observe_sur_attendu']:8.3f} {nb['p_unilateral']:8.4f}   (= nul B)")
    sortie["tiers"][tier] = res_tier

(RESULTS / "null_local.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False))
print("\nresults/null_local.json")
