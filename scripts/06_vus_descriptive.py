"""Analyse descriptive des VUS. Aucune metrique de performance ici.

Un VUS n'a pas d'etiquette de verite : on ne peut pas calculer d'AUROC dessus. Ce
script se contente de situer la distribution de leurs scores par rapport aux
pathogenes et aux benins. C'est descriptif, et cela ne permet en aucun cas de
reclasser un variant : aucun seuil n'est propose ni valide ici.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from genes import GENES  # noqa: E402

from paths import PROCESSED, RESULTS  # noqa: E402

out = {}
for path in sorted(PROCESSED.glob("final_*_labeled.csv")):
    short = path.name.split("final_")[1].rsplit("_labeled.csv")[0]
    lab = pd.read_csv(path)
    vus = pd.read_csv(PROCESSED / f"final_{short}_vus.csv")
    b = lab[lab.label == 0]["esm_logodds"].to_numpy()
    p = lab[lab.label == 1]["esm_logodds"].to_numpy()
    u = vus["esm_logodds"].to_numpy()

    def q(a):
        return {"n": int(len(a)), "mediane": float(np.median(a)),
                "q1": float(np.percentile(a, 25)), "q3": float(np.percentile(a, 75)),
                "moyenne": float(np.mean(a))}

    # fraction des VUS au-dela de la mediane de chaque classe etiquetee
    frac_sous_med_patho = float((u <= np.median(p)).mean())
    frac_au_dessus_med_benin = float((u >= np.median(b)).mean())

    per_gene = {}
    for g in sorted(set(vus["gene"].unique()) | set(lab["gene"].unique())):
        gu = vus[vus.gene == g]["esm_logodds"].to_numpy()
        gl = lab[lab.gene == g]
        if len(gu) < 20 or len(gl) == 0:
            continue
        per_gene[g] = {
            "n_vus": int(len(gu)),
            "mediane_vus": float(np.median(gu)),
            "mediane_patho": (float(np.median(gl[gl.label == 1]["esm_logodds"]))
                              if (gl.label == 1).any() else None),
            "mediane_benin": (float(np.median(gl[gl.label == 0]["esm_logodds"]))
                              if (gl.label == 0).any() else None),
        }

    out[short] = {
        "benin": q(b), "pathogene": q(p), "vus": q(u),
        "fraction_vus_sous_mediane_pathogene": frac_sous_med_patho,
        "fraction_vus_au_dessus_mediane_benin": frac_au_dessus_med_benin,
        "par_gene": per_gene,
        "avertissement": "descriptif uniquement : aucun seuil de reclassement n'est "
                         "propose ni valide, et ceci n'est pas un avis clinique",
    }
    print(f"=== {short} ===")
    print(f"  benin     n={len(b):5d}  mediane {np.median(b):7.2f}  "
          f"[q1 {np.percentile(b,25):6.2f}, q3 {np.percentile(b,75):6.2f}]")
    print(f"  pathogene n={len(p):5d}  mediane {np.median(p):7.2f}  "
          f"[q1 {np.percentile(p,25):6.2f}, q3 {np.percentile(p,75):6.2f}]")
    print(f"  VUS       n={len(u):5d}  mediane {np.median(u):7.2f}  "
          f"[q1 {np.percentile(u,25):6.2f}, q3 {np.percentile(u,75):6.2f}]")
    print(f"  {frac_sous_med_patho:.1%} des VUS ont un score <= la mediane des pathogenes")
    print(f"  {frac_au_dessus_med_benin:.1%} des VUS ont un score >= la mediane des benins")

(RESULTS / "vus_descriptive.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
print("\nresults/vus_descriptive.json")
