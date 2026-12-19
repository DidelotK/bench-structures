"""Attendu de la composition sous permutation des etiquettes a positions fixees.

Nul B : permutation a l'interieur du gene (nul B de l'analyse 02, generalise a 5 classes).
Nul C : meme permutation confinee a des fenetres de 25 residus (controle regional).
10 000 permutations, seed 0.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import PROCESSED, RESULTS  # noqa: E402

SEED, N_PERM, W_LOCAL = 0, 10_000, 25
CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
CL = {c: i for i, c in enumerate(CLASSES)}
IP, NC = CL["P"], len(CLASSES)
VUS = [CL["VUS_incertain"], CL["VUS_conflit"], CL["VUS_absent"]]

d = np.load(PROCESSED / "variants03.npz")
gene, pos, st, cl = (d["gene"].astype(np.int64), d["pos"].astype(np.int64),
                     d["etoiles"], d["classe"].astype(np.int64))
ECH = int(pos.max()) + 2
obs_json = json.loads((RESULTS / "composition.json").read_text())
sortie = {"seed": SEED, "n_permutations": N_PERM, "W_local": W_LOCAL, "tiers": {}}


def statistique(cl_perm, inv_m, n_multi, masque_multi):
    """Composition des << autres >> aux positions portant >= 1 P (une ancre retiree)."""
    cnt = np.bincount(inv_m * NC + cl_perm[masque_multi],
                      minlength=n_multi * NC).reshape(n_multi, NC)
    elig = cnt[:, IP] >= 1
    tot = cnt[elig].sum(axis=0).astype(np.float64)
    tot[IP] -= elig.sum()                      # on retire une ancre pathogene par position
    return tot, int(elig.sum())


for nom, mini in [("tier2_au_moins_2_etoiles", 2), ("tier1_au_moins_1_etoile", 1)]:
    t0 = time.time()
    m = st >= mini
    g, p, c = gene[m], pos[m], cl[m]
    cle = g * ECH + p
    u, inv, nb = np.unique(cle, return_inverse=True, return_counts=True)
    multi = nb >= 2
    genes_utiles = np.unique(u[multi] // ECH)
    garde = np.isin(g, genes_utiles)            # exact : les autres genes ne contribuent jamais
    g, p, c, inv = g[garde], p[garde], c[garde], inv[garde]

    cles_multi = u[multi]
    masque_multi = np.isin(cle[garde], cles_multi)
    _, inv_m = np.unique(inv[masque_multi], return_inverse=True)
    n_multi = int(multi.sum())

    obs_tot, n_elig = statistique(c, inv_m, n_multi, masque_multi)
    ref = obs_json["tiers"][nom]
    assert int(obs_tot.sum()) == ref["n_autres"], (obs_tot.sum(), ref["n_autres"])
    assert n_elig == ref["n_positions_avec_P_et_2_variants"]

    res = {"observe": {CLASSES[k]: int(obs_tot[k]) for k in range(NC)}, "nuls": {}}
    for nul, base_grp in [("nul_B_gene_entier", g.astype(np.float64)),
                          (f"nul_C_fenetre_{W_LOCAL}",
                           np.unique(g * (int(p.max()) // W_LOCAL + 2)
                                     + (p - 1) // W_LOCAL,
                                     return_inverse=True)[1].astype(np.float64))]:
        rng = np.random.default_rng(SEED)
        sims = np.empty((N_PERM, NC), dtype=np.float64)
        for i in range(N_PERM):
            perm = np.argsort(base_grp + rng.random(base_grp.size), kind="stable")
            sims[i], _ = statistique(c[perm], inv_m, n_multi, masque_multi)
        att = sims.mean(axis=0)
        tot_obs, tot_att = obs_tot.sum(), att.sum()
        part_obs = {CLASSES[k]: obs_tot[k] / tot_obs for k in range(NC)}
        part_att = {CLASSES[k]: att[k] / tot_att for k in range(NC)}
        parts_sim = sims / sims.sum(axis=1, keepdims=True)
        vus_obs = sum(part_obs[CLASSES[k]] for k in VUS)
        vus_sim = parts_sim[:, VUS].sum(axis=1)
        res["nuls"][nul] = {
            "attendu": {CLASSES[k]: float(att[k]) for k in range(NC)},
            "part_observee": part_obs,
            "part_attendue": part_att,
            "ratio_part_VUS": float(vus_obs / vus_sim.mean()),
            "ratio_part_P": float(part_obs["P"] / part_att["P"]) if part_att["P"] else None,
            "ratio_part_B": float(part_obs["B"] / part_att["B"]) if part_att["B"] else None,
            "ic95_part_VUS_simulee": [float(np.percentile(vus_sim, 2.5)),
                                      float(np.percentile(vus_sim, 97.5))],
            "part_VUS_observee": float(vus_obs),
            "p_unilateral_VUS_sup": float((np.count_nonzero(vus_sim >= vus_obs) + 1)
                                          / (N_PERM + 1)),
            "p_unilateral_P_sup": float(
                (np.count_nonzero(parts_sim[:, IP] >= part_obs["P"]) + 1) / (N_PERM + 1)),
        }
        np.save(RESULTS / f"sims_{nom}_{nul}.npy", sims)
        r = res["nuls"][nul]
        print(f"\n--- {nom} / {nul} ---")
        for k in range(NC):
            if obs_tot[k] or att[k] >= 0.5:
                print(f"    {CLASSES[k]:16s} obs {part_obs[CLASSES[k]]:7.2%}  "
                      f"att {part_att[CLASSES[k]]:7.2%}")
        print(f"    part VUS  obs {vus_obs:.2%} / att {vus_sim.mean():.2%} "
              f"= {r['ratio_part_VUS']:.3f}   p = {r['p_unilateral_VUS_sup']:.4f}")
        print(f"    part P    ratio {r['ratio_part_P']:.3f}   "
              f"part B ratio {r['ratio_part_B']:.3f}")
    res["secondes"] = round(time.time() - t0, 1)
    sortie["tiers"][nom] = res
    print(f"  ({res['secondes']} s)")

(RESULTS / "nulls03.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False))
print("\nresults/nulls03.json")
