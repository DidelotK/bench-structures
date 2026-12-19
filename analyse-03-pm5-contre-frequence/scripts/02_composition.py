"""Composition observee aux positions porteuses d'un pathogene, et signatures PM5.

H1/H2 : composition des << autres >> substitutions (l'attendu arrive avec 03_nulls03.py).
H3/H4/H5 : les pathogenes << seconds >> a un residu reposent-ils sur moins de preuve ?
Intervalles par bootstrap groupe par position (seed 0) : deux variants au meme residu ne
sont pas independants.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
CL = {c: i for i, c in enumerate(CLASSES)}

d = np.load(PROCESSED / "variants03.npz", allow_pickle=False)
gene, pos, st, cl, sp, ns = (d["gene"].astype(np.int64), d["pos"].astype(np.int64),
                             d["etoiles"], d["classe"], d["sous_p"], d["soumetteurs"])
ECH = int(pos.max()) + 2
sortie = {"seed": SEED, "n_bootstrap": N_BOOT, "tiers": {}}

for nom, mini in [("tier1_au_moins_1_etoile", 1), ("tier2_au_moins_2_etoiles", 2)]:
    m = st >= mini
    g, p, c, s, n = gene[m], pos[m], cl[m], sp[m], ns[m]
    cle = g * ECH + p
    _, inv, nb = np.unique(cle, return_inverse=True, return_counts=True)
    n_pos = nb.size

    # ---- composition observee des << autres >> aux positions portant au moins un P ----
    par_pos = np.zeros((n_pos, len(CLASSES)), dtype=np.int64)
    for k in range(len(CLASSES)):
        par_pos[:, k] = np.bincount(inv[c == k], minlength=n_pos)
    eligible = (par_pos[:, CL["P"]] >= 1) & (nb >= 2)
    autres = par_pos[eligible].copy()
    autres[:, CL["P"]] -= 1                      # on retire une ancre pathogene par position
    assert (autres >= 0).all()
    tot = int(autres.sum())
    comp = {c2: int(autres[:, CL[c2]].sum()) for c2 in CLASSES}
    parts = {c2: comp[c2] / tot for c2 in CLASSES} if tot else None

    # contraste descriptif demande : positions SANS aucun pathogene
    sans_p = (par_pos[:, CL["P"]] == 0) & (nb >= 2)
    comp_sans = {c2: int(par_pos[sans_p][:, CL[c2]].sum()) for c2 in CLASSES}
    tot_sans = sum(comp_sans.values())

    # ---- H3/H4/H5 : pathogenes seconds contre pathogenes seuls ----
    est_p = c == CL["P"]
    np_par_pos = par_pos[:, CL["P"]]
    second = est_p & (np_par_pos[inv] >= 2)      # un autre P au meme residu
    seul = est_p & (np_par_pos[inv] == 1)

    def mesures(masque):
        duo = masque & np.isin(s, [0, 1])        # Pathogenic ou Likely pathogenic exacts
        return {
            "n": int(masque.sum()),
            "n_P_ou_LP_exacts": int(duo.sum()),
            "part_likely_pathogenic": float((s[duo] == 1).mean()) if duo.any() else None,
            "soumetteurs_median": float(np.median(n[masque])) if masque.any() else None,
            "soumetteurs_moyen": float(n[masque].mean()) if masque.any() else None,
            "part_au_moins_2_etoiles": float((st[m][masque] >= 2).mean())
            if masque.any() else None,
        }

    ms, mu = mesures(second), mesures(seul)

    def ratio(a, b):
        return a / b if (a is not None and b not in (None, 0)) else None

    # ---- bootstrap groupe par position, sur les positions portant un P ----
    rng = np.random.default_rng(SEED)
    pos_avec_p = np.flatnonzero(np_par_pos >= 1)
    ordre = np.argsort(inv, kind="stable")
    bornes = np.searchsorted(inv[ordre], np.arange(n_pos + 1))
    boot = {"H3": [], "H4": [], "H5": []}
    for _ in range(N_BOOT):
        tirage = rng.integers(0, pos_avec_p.size, pos_avec_p.size)
        choisies = pos_avec_p[tirage]
        idx = np.concatenate([ordre[bornes[q]:bornes[q + 1]] for q in choisies])
        c_b, s_b, n_b = c[idx], s[idx], n[idx]
        st_b = st[m][idx]
        npp = np_par_pos[inv[idx]]
        p_b = c_b == CL["P"]
        sec, se = p_b & (npp >= 2), p_b & (npp == 1)
        d1, d2 = sec & np.isin(s_b, [0, 1]), se & np.isin(s_b, [0, 1])
        boot["H3"].append(ratio(float((s_b[d1] == 1).mean()) if d1.any() else None,
                                float((s_b[d2] == 1).mean()) if d2.any() else None))
        boot["H4"].append(ratio(float(np.median(n_b[sec])) if sec.any() else None,
                                float(np.median(n_b[se])) if se.any() else None))
        boot["H5"].append(ratio(float((st_b[sec] >= 2).mean()) if sec.any() else None,
                                float((st_b[se] >= 2).mean()) if se.any() else None))

    def ic(v):
        a = np.array([x for x in v if x is not None], dtype=np.float64)
        return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] \
            if a.size else None

    sortie["tiers"][nom] = {
        "n_positions": n_pos,
        "n_positions_avec_P_et_2_variants": int(eligible.sum()),
        "n_autres": tot,
        "composition_autres": comp,
        "parts_autres": parts,
        "n_positions_sans_P_et_2_variants": int(sans_p.sum()),
        "composition_positions_sans_P": comp_sans,
        "parts_positions_sans_P": {c2: comp_sans[c2] / tot_sans for c2 in CLASSES}
        if tot_sans else None,
        "pathogenes_seconds": ms,
        "pathogenes_seuls": mu,
        "H3_ratio_part_likely_pathogenic": ratio(ms["part_likely_pathogenic"],
                                                 mu["part_likely_pathogenic"]),
        "H3_ic95": ic(boot["H3"]),
        "H4_ratio_soumetteurs_median": ratio(ms["soumetteurs_median"],
                                             mu["soumetteurs_median"]),
        "H4_ic95": ic(boot["H4"]),
        "H5_ratio_part_2_etoiles": ratio(ms["part_au_moins_2_etoiles"],
                                         mu["part_au_moins_2_etoiles"]),
        "H5_ic95": ic(boot["H5"]),
    }
    o = sortie["tiers"][nom]
    print(f"\n=== {nom} ===")
    print(f"  {int(eligible.sum()):,} positions portent un P et >= 2 variants, "
          f"{tot:,} << autres >> substitutions")
    for c2 in CLASSES:
        if comp[c2]:
            print(f"    {c2:16s} {comp[c2]:>9,}  {parts[c2]:6.2%}   "
                  f"(positions sans P : {comp_sans[c2] / tot_sans:6.2%})")
    print(f"  H3 part Likely pathogenic  seconds {ms['part_likely_pathogenic']:.4f} "
          f"/ seuls {mu['part_likely_pathogenic']:.4f} = "
          f"{o['H3_ratio_part_likely_pathogenic']:.3f}  IC {o['H3_ic95']}")
    print(f"  H4 soumetteurs medians     seconds {ms['soumetteurs_median']:.1f} "
          f"/ seuls {mu['soumetteurs_median']:.1f} = "
          f"{o['H4_ratio_soumetteurs_median']:.3f}  IC {o['H4_ic95']}")
    print(f"  H5 part >= 2 etoiles       seconds {ms['part_au_moins_2_etoiles']:.4f} "
          f"/ seuls {mu['part_au_moins_2_etoiles']:.4f} = "
          f"{o['H5_ratio_part_2_etoiles']:.3f}  IC {o['H5_ic95']}")
    print(f"     (n : {ms['n']:,} seconds, {mu['n']:,} seuls)")

(RESULTS / "composition.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False))
print("\nresults/composition.json")
