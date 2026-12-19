"""H7 : appariement sur l'attention clinique (QUESTION.md section 8).

On se restreint aux variants de preuve minimale - exactement 1 soumetteur et
exactement 1 etoile - ou l'attention clinique est tenue a peu pres constante, et on
demande si un variant a plus de chances d'etre classe P quand un AUTRE variant du meme
residu est deja P.

Le confondant << residu critique >> demeure : H7 atteinte n'etablirait pas PM5.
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
ECH = int(pos.max()) + 2
cle = gene * ECH + pos
_, inv, nb = np.unique(cle, return_inverse=True, return_counts=True)
n_pos = nb.size

# n_P par position, calcule sur TOUS les variants (le voisinage ne depend pas du filtre
# de preuve applique au variant teste : un pathogene a 3 etoiles compte comme voisin).
n_P_pos = np.bincount(inv[cl == CL["P"]], minlength=n_pos)
# << un AUTRE variant du meme residu est P >> : on retire le variant lui-meme
autre_P = n_P_pos[inv] - (cl == CL["P"]).astype(np.int64) >= 1

minimal = (ns == 1) & (st == 1)
testable = minimal & np.isin(cl, [CL["P"], CL["VUS_incertain"]]) & (nb[inv] >= 2)
print(f"variants a preuve minimale (1 soumetteur, 1 etoile) : {minimal.sum():,}")
print(f"  dont P ou VUS_incertain a une position a >= 2 variants : {testable.sum():,}")

res = {"seed": SEED, "n_bootstrap": N_BOOT,
       "n_variants_preuve_minimale": int(minimal.sum()),
       "n_testables": int(testable.sum())}

for groupe, masque in [("avec_autre_P", testable & autre_P),
                       ("sans_autre_P", testable & ~autre_P)]:
    n_tot = int(masque.sum())
    n_p = int((cl[masque] == CL["P"]).sum())
    res[groupe] = {"n": n_tot, "n_classes_P": n_p,
                   "part_P": n_p / n_tot if n_tot else None}
    print(f"  {groupe:14s} n={n_tot:>8,}  classes P : {n_p:>7,}  "
          f"part {n_p / n_tot:.4%}" if n_tot else f"  {groupe}: vide")

a, b = res["avec_autre_P"]["part_P"], res["sans_autre_P"]["part_P"]
res["H7_ratio"] = a / b if (a is not None and b) else None

# Bootstrap groupe par position : deux variants du meme residu ne sont pas
# independants. Implemente par poids multinomiaux plutot qu'en materialisant les
# indices - meme loi, mais O(n) par tirage au lieu d'une boucle Python sur les grappes.
rng = np.random.default_rng(SEED)
idx_test = np.flatnonzero(testable)
_, grappe = np.unique(inv[idx_test], return_inverse=True)
K = int(grappe.max()) + 1
est_P = (cl[idx_test] == CL["P"]).astype(np.float64)
ap = autre_P[idx_test].astype(np.float64)
sans = 1.0 - ap
ratios = np.empty(N_BOOT, dtype=np.float64)
valides = np.zeros(N_BOOT, dtype=bool)
for i in range(N_BOOT):
    w = rng.multinomial(K, np.full(K, 1.0 / K)).astype(np.float64)[grappe]
    d_av, d_sa = w @ ap, w @ sans
    if d_av > 0 and d_sa > 0:
        n_sa = (w * est_P) @ sans
        if n_sa > 0:
            ratios[i] = ((w * est_P) @ ap / d_av) / (n_sa / d_sa)
            valides[i] = True
ratios = ratios[valides]
res["H7_ic95"] = [float(np.percentile(ratios, 2.5)),
                  float(np.percentile(ratios, 97.5))] if ratios.size else None
res["H7_n_bootstrap_valides"] = int(ratios.size)
res["H7_n_grappes"] = K
res["H7_seuil"] = 1.50
res["H7_atteinte"] = bool(res["H7_ratio"] is not None and res["H7_ratio"] >= 1.50)

print(f"\nH7 ratio = {res['H7_ratio']:.3f}  IC95 {res['H7_ic95']}  "
      f"(seuil >= 1,50 -> {'ATTEINTE' if res['H7_atteinte'] else 'REJETEE'})")
(RESULTS / "h7_appariement.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
print("results/h7_appariement.json")
