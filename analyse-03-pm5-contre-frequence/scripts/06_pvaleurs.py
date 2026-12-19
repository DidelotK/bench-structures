"""p-valeurs des deux cotes, par classe, a partir des tirages sauvegardes.

03_nulls03.py n'a calcule qu'un seul cote (observe >= simule). L'observe se revele du
cote oppose pour les VUS et pour B, donc ce cote-la ne dit rien. Ce script relit les
tirages bruts et donne, pour chaque classe, les deux p-valeurs unilaterales.
Aucun recalcul de permutation : les tirages sont ceux de seed 0 deja produits.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import RESULTS  # noqa: E402

CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
VUS = [2, 3, 4]
nulls = json.loads((RESULTS / "nulls03.json").read_text())
N = nulls["n_permutations"]
sortie = {"n_permutations": N, "lecture":
          "p_inf = part(simule <= observe), p_sup = part(simule >= observe), "
          "correction +1 usuelle", "tiers": {}}

for tier, bloc in nulls["tiers"].items():
    sortie["tiers"][tier] = {}
    for nul in bloc["nuls"]:
        sims = np.load(RESULTS / f"sims_{tier}_{nul}.npy")
        parts = sims / sims.sum(axis=1, keepdims=True)
        obs = bloc["nuls"][nul]["part_observee"]
        d = {}
        for k, c in enumerate(CLASSES):
            o = obs[c]
            d[c] = {
                "part_observee": o,
                "part_attendue": float(parts[:, k].mean()),
                "ratio": float(o / parts[:, k].mean()) if parts[:, k].mean() else None,
                "ic95_simulee": [float(np.percentile(parts[:, k], 2.5)),
                                 float(np.percentile(parts[:, k], 97.5))],
                "p_inf": float((np.count_nonzero(parts[:, k] <= o) + 1) / (N + 1)),
                "p_sup": float((np.count_nonzero(parts[:, k] >= o) + 1) / (N + 1)),
            }
        pv = parts[:, VUS].sum(axis=1)
        ov = sum(obs[CLASSES[k]] for k in VUS)
        d["VUS_total"] = {
            "part_observee": float(ov), "part_attendue": float(pv.mean()),
            "ratio": float(ov / pv.mean()),
            "ic95_simulee": [float(np.percentile(pv, 2.5)),
                             float(np.percentile(pv, 97.5))],
            "p_inf": float((np.count_nonzero(pv <= ov) + 1) / (N + 1)),
            "p_sup": float((np.count_nonzero(pv >= ov) + 1) / (N + 1)),
        }
        sortie["tiers"][tier][nul] = d
        print(f"\n--- {tier} / {nul} ---")
        for c in CLASSES + ["VUS_total"]:
            x = d[c]
            if x["part_observee"] or x["part_attendue"] > 1e-6:
                print(f"  {c:16s} obs {x['part_observee']:7.2%}  att {x['part_attendue']:7.2%}"
                      f"  ratio {x['ratio']:6.3f}  p_inf {x['p_inf']:.4f}  "
                      f"p_sup {x['p_sup']:.4f}")

(RESULTS / "pvaleurs.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False))
print("\nresults/pvaleurs.json")
