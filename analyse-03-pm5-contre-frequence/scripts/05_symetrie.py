"""Descriptif post-hoc : le regroupement par residu est-il symetrique ?

PM5 ne vaut que dans le sens pathogene - aucun critere ACMG n'offre d'analogue
<< un faux-sens benin au meme residu soutient benin >>. Une contrainte biologique, elle,
serait symetrique : un residu tolerant tolere plusieurs substitutions.

ATTENTION, declare d'emblee : cette mesure ne discrimine PAS les deux explications.
Une asymetrie est aussi predite par l'explication 2, ou l'etiquette benigne depend de la
frequence allelique du variant - une propriete de la substitution, pas du residu. Mesure
rapportee comme descriptive, sans verdict.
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

d = np.load(PROCESSED / "variants03.npz")
gene, pos, st, cl, ns = (d["gene"].astype(np.int64), d["pos"].astype(np.int64),
                         d["etoiles"], d["classe"].astype(np.int64),
                         d["soumetteurs"].astype(np.int64))
cle = gene * (int(pos.max()) + 2) + pos
_, inv, nb = np.unique(cle, return_inverse=True, return_counts=True)
n_pos = nb.size
minimal = (ns == 1) & (st == 1)
res = {"seed": SEED, "n_bootstrap": N_BOOT,
       "avertissement": "descriptif post-hoc, ne discrimine pas les deux explications",
       "contrastes": {}}

for nom, cible in [("P_voisin_P", CL["P"]), ("B_voisin_B", CL["B"])]:
    n_cible_pos = np.bincount(inv[cl == cible], minlength=n_pos)
    autre = n_cible_pos[inv] - (cl == cible).astype(np.int64) >= 1
    testable = minimal & np.isin(cl, [cible, CL["VUS_incertain"]]) & (nb[inv] >= 2)
    idx = np.flatnonzero(testable)
    est = (cl[idx] == cible).astype(np.float64)
    av = autre[idx].astype(np.float64)
    sa = 1.0 - av
    p_av = float(est @ av / av.sum()) if av.sum() else None
    p_sa = float(est @ sa / sa.sum()) if sa.sum() else None

    rng = np.random.default_rng(SEED)
    _, grappe = np.unique(inv[idx], return_inverse=True)
    K = int(grappe.max()) + 1
    r = np.empty(N_BOOT); ok = np.zeros(N_BOOT, dtype=bool)
    for i in range(N_BOOT):
        w = rng.multinomial(K, np.full(K, 1.0 / K)).astype(np.float64)[grappe]
        da, ds = w @ av, w @ sa
        if da > 0 and ds > 0:
            ns_ = (w * est) @ sa
            if ns_ > 0:
                r[i] = ((w * est) @ av / da) / (ns_ / ds); ok[i] = True
    r = r[ok]
    res["contrastes"][nom] = {
        "n_testables": int(idx.size), "n_grappes": K,
        "n_avec_voisin": int(av.sum()), "n_sans_voisin": int(sa.sum()),
        "part_avec_voisin": p_av, "part_sans_voisin": p_sa,
        "ratio": p_av / p_sa if (p_av and p_sa) else None,
        "ic95": [float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))]
        if r.size else None,
    }
    c = res["contrastes"][nom]
    print(f"{nom:12s} avec voisin {p_av:8.4%} (n={int(av.sum()):>7,})  "
          f"sans {p_sa:7.4%} (n={int(sa.sum()):>8,})  ratio {c['ratio']:7.2f}  "
          f"IC [{c['ic95'][0]:.2f}, {c['ic95'][1]:.2f}]")

rp = res["contrastes"]["P_voisin_P"]["ratio"]
rb = res["contrastes"]["B_voisin_B"]["ratio"]
res["asymetrie_P_sur_B"] = rp / rb if rb else None
print(f"\nasymetrie (ratio P / ratio B) = {res['asymetrie_P_sur_B']:.2f}")
(RESULTS / "symetrie.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
print("results/symetrie.json")
