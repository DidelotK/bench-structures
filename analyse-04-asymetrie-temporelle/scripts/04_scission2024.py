"""H5 : la scission germinal / somatique de 2024 simule-t-elle des pertes d'etiquette ?

QUESTION.md section 4. Mesure, a la frontiere 2023 -> 2024, la part des faux-sens
etiquetes pathogenes en 2023 qui n'ont plus aucune etiquette germinale de la taxonomie en
2024 ALORS QUE leur champ Oncogenicity est non vide.

Regle d'arret figee : < 2 % -> plage complete conservee ; >= 2 % -> plage primaire
restreinte a 2016-2023.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import PROCESSED, RESULTS  # noqa: E402

SEUIL = 0.02
CL_P = 0


def charge(an):
    d = np.load(PROCESSED / f"snap_{an}.npz")
    cle = ((d["gene"].astype(np.int64) * 100_000 + d["pos"]) * 1024
           + d["wt"].astype(np.int64) * 32 + d["mut"])
    return cle, d["classe"], d["etoiles"], d["oncogenicity"]


c23, cl23, st23, _ = charge("2023")
c24, cl24, st24, on24 = charge("2024")

p23 = (cl23 == CL_P) & (st23 >= 1)
cles_p = c23[p23]
pos = np.searchsorted(c24, cles_p)
pos_ok = np.clip(pos, 0, c24.size - 1)
trouve = c24[pos_ok] == cles_p

n_p23 = int(cles_p.size)
n_absent24 = int((~trouve).sum())
idx = pos_ok[trouve]
perd = cl24[idx] < 0                       # plus d'etiquette germinale de la taxonomie
perd_avec_onco = perd & on24[idx]
perd_sans_onco = perd & ~on24[idx]

res = {
    "seuil_H5": SEUIL,
    "n_pathogenes_2023": n_p23,
    "n_absents_du_recensement_2024": n_absent24,
    "n_presents_2024": int(trouve.sum()),
    "n_perdent_etiquette_germinale": int(perd.sum()),
    "n_perdent_avec_oncogenicity_non_vide": int(perd_avec_onco.sum()),
    "n_perdent_sans_oncogenicity": int(perd_sans_onco.sum()),
    "part_H5": float(perd_avec_onco.sum() / n_p23),
    "part_perdent_toute_cause": float(perd.sum() / n_p23),
}
res["H5_atteinte"] = bool(res["part_H5"] < SEUIL)
res["plage_primaire"] = "2016-2026" if res["H5_atteinte"] else "2016-2023"

print(f"Pathogenes a >= 1 etoile en 2023 : {n_p23:,}")
print(f"  absents du recensement 2024          : {n_absent24:,}")
print(f"  perdent leur etiquette germinale     : {int(perd.sum()):,} "
      f"({res['part_perdent_toute_cause']:.4%})")
print(f"    dont Oncogenicity non vide         : {int(perd_avec_onco.sum()):,} "
      f"({res['part_H5']:.4%})  <- H5")
print(f"    dont Oncogenicity vide             : {int(perd_sans_onco.sum()):,}")
print(f"\nH5 {'ATTEINTE' if res['H5_atteinte'] else 'REJETEE'} "
      f"(seuil < {SEUIL:.0%})  ->  plage primaire {res['plage_primaire']}")
(RESULTS / "scission2024.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
print("results/scission2024.json")
