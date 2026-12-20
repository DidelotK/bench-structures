"""H5 : le signal positionnel d'ESM-2 est-il redondant avec la conservation ?

QUESTION-05.md paragraphe 5. Spearman entre l'entropie de position d'ESM-2 et l'entropie
de colonne, poolee puis par gene. Seuils pre-enregistres : >= 0,70 redondance large,
<= 0,40 mesures differentes, entre les deux partielle.

Le pre-enregistrement exige qu'un nul d'etendue accompagne la version par gene - la lecon
de H2 du rapport 01, dont le seuil sur une etendue n'etait pas calibre. Le nul simule ici
des genes qui partagent le MEME Spearman, chacun avec sa propre variance
d'echantillonnage, et rend la distribution de l'etendue sous cette hypothese.

Egalement : l'AUROC intra-gene des deux familles sur les 6 genes evaluables.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths05 import PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT, N_SIM = 0, 10_000, 10_000
SEUIL_PRIMAIRE = 20
MIN_PAR_CLASSE = 20
SEUIL_REDONDANCE_LARGE, SEUIL_DIFFERENT = 0.70, 0.40


def rangs(x):
    o = np.argsort(x, kind="stable")
    sv = x[o]
    gid = np.cumsum(np.r_[True, sv[1:] != sv[:-1]]) - 1
    cnt = np.bincount(gid)
    debut = np.cumsum(np.r_[0, cnt[:-1]])
    moy = debut + (cnt - 1) / 2.0 + 1.0
    r = np.empty(x.size, dtype=np.float64)
    r[o] = moy[gid]
    return r


def spearman(a, b):
    ra, rb = rangs(a), rangs(b)
    ra -= ra.mean(); rb -= rb.mean()
    d = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / d) if d > 0 else np.nan


def auroc(s, y):
    n1 = float(y.sum()); n0 = float(y.size - n1)
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rangs(s)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


L = json.loads(gzip.open(PROCESSED / "conservation.json.gz", "rt",
                         encoding="utf-8").read())[str(SEUIL_PRIMAIRE)]
genes = np.array([x["gene"] for x in L])
y = np.array([x["label"] for x in L], dtype=np.int64)
esm_pos = np.array([x["score_pos_entropy"] for x in L])
col_ent = np.array([x["cons_entropie"] for x in L])
rng = np.random.default_rng(SEED)

# --- Spearman poolee, IC par grappe de gene ---
noms = sorted(set(genes))
rho = spearman(esm_pos, col_ent)
tir = np.empty(N_BOOT)
for b in range(N_BOOT):
    tires = rng.choice(noms, len(noms), replace=True)
    idx = np.concatenate([np.flatnonzero(genes == g) for g in tires])
    tir[b] = spearman(esm_pos[idx], col_ent[idx])
tir = tir[~np.isnan(tir)]
ic = [float(np.percentile(tir, 2.5)), float(np.percentile(tir, 97.5))]
lecture = ("redondance large" if rho >= SEUIL_REDONDANCE_LARGE
           else "mesures differentes" if rho <= SEUIL_DIFFERENT else "partielle")
print(f"H5 poolee : Spearman = {rho:.4f}  IC grappe [{ic[0]:.4f} ; {ic[1]:.4f}]"
      f"  -> {lecture.upper()}")

# --- par gene, avec nul d'etendue ---
par_gene, var = [], []
for g in noms:
    m = genes == g
    r = spearman(esm_pos[m], col_ent[m])
    i = np.flatnonzero(m)
    d = np.array([spearman(esm_pos[s], col_ent[s])
                  for s in (rng.choice(i, i.size, replace=True) for _ in range(500))])
    d = d[~np.isnan(d)]
    par_gene.append({"gene": g, "spearman": r, "n": int(m.sum()),
                     "ecart_type": float(np.std(d, ddof=1))})
    var.append(float(np.var(d, ddof=1)))
th = np.array([x["spearman"] for x in par_gene])
var = np.array(var)
etendue = float(th.max() - th.min())
w = 1.0 / var
commun = float((w * th).sum() / w.sum())
sim = rng.normal(commun, np.sqrt(var)[None, :], size=(N_SIM, th.size))
nul = sim.max(axis=1) - sim.min(axis=1)
p_etendue = float((nul >= etendue).mean())
print(f"   par gene : etendue {etendue:.4f}  nul median {np.median(nul):.4f}  "
      f"p = {p_etendue:.4f}")

# --- AUROC intra-gene, 6 genes evaluables ---
evaluables = sorted(g for g in noms
                    if (y[genes == g] == 1).sum() >= MIN_PAR_CLASSE
                    and (y[genes == g] == 0).sum() >= MIN_PAR_CLASSE)
champs = ["score_esm", "score_pos_entropy", "cons_jsd", "cons_entropie",
          "cons_freq_mutant"]
sc = {c: np.array([x[c] for x in L], dtype=np.float64) for c in champs}
intra = {}
for c in champs:
    v = {g: auroc(sc[c][genes == g], y[genes == g]) for g in evaluables}
    vals = np.array(list(v.values()))
    intra[c] = {"par_gene": v, "mediane": float(np.median(vals)),
                "min": float(vals.min()), "max": float(vals.max()),
                "etendue": float(vals.max() - vals.min())}
print(f"\nintra-gene sur {len(evaluables)} genes evaluables : {evaluables}")
for c in champs:
    print(f"   {c:20s} mediane {intra[c]['mediane']:.4f}  "
          f"etendue {intra[c]['etendue']:.4f}")

(RESULTS / "redondance05.json").write_text(json.dumps({
    "seed": SEED, "seuil_profondeur": SEUIL_PRIMAIRE,
    "seuils_pre_enregistres": {"redondance_large": SEUIL_REDONDANCE_LARGE,
                               "mesures_differentes": SEUIL_DIFFERENT},
    "H5_poolee": {"spearman": rho, "ic95_grappe_gene": ic, "lecture": lecture},
    "H5_par_gene": {"valeurs": par_gene, "etendue": etendue,
                    "spearman_commun_pondere": commun,
                    "etendue_nulle_mediane": float(np.median(nul)),
                    "etendue_nulle_ic95": [float(np.percentile(nul, 2.5)),
                                           float(np.percentile(nul, 97.5))],
                    "p_etendue": p_etendue},
    "intra_gene": {"genes_evaluables": evaluables, "predicteurs": intra},
}, indent=2, ensure_ascii=False), encoding="utf-8")
print("\nresults/redondance05.json")
