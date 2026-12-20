"""Tests d'equivalence : ESM-2 contre la conservation par orthologues.

QUESTION-05.md paragraphe 5. Comparaisons appariees, IC par bootstrap GROUPE PAR GENE
(10 000 tirages, seed 0) - la lecon de la section 8bis du rapport 01, appliquee d'emblee.

Lecture d'equivalence, avec la marge derivee par 00_marge.py :
  IC entier dans [-marge ; +marge]  -> equivalence
  IC entier au-dessus de +marge     -> le premier terme apporte
  IC entier sous -marge             -> le second terme apporte
  sinon                             -> indetermine, et on le dit
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths05 import PROCESSED, RESULTS, SENSIBILITES_COLONNE  # noqa: E402

SEED, N_BOOT = 0, 10_000
SEUIL_PRIMAIRE = 20
MARGE = json.loads((RESULTS / "marge_equivalence.json").read_text(
    encoding="utf-8"))["MARGE_EQUIVALENCE_AUROC"]

COMPARAISONS = [
    ("H1", "score_esm", "cons_jsd",
     "ESM-2 log-odds contre conservation positionnelle (JSD)"),
    ("H2", "score_pos_entropy", "cons_entropie",
     "entropie de position ESM-2 contre entropie de colonne"),
    ("H3", "cons_freq_mutant", "cons_jsd",
     "substitution contre position, sur comparateur NON emboite"),
    ("H4a", "score_esm", "score_gene_null", "ESM-2 contre null d'identite de gene"),
    ("H4b", "cons_jsd", "score_gene_null", "conservation contre null d'identite de gene"),
]


class AurocPondere:
    """AUROC ponderee, ordre de tri precalcule : O(n) par tirage."""

    def __init__(self, s, y):
        o = np.argsort(s, kind="stable")
        self.o = o
        sv = s[o]
        self.gid = np.cumsum(np.r_[True, sv[1:] != sv[:-1]]) - 1
        self.ng = int(self.gid[-1]) + 1
        self.pos = (y[o] == 1)

    def __call__(self, w):
        wo = w[self.o]
        wp, wn = wo * self.pos, wo * ~self.pos
        Wp, Wn = wp.sum(), wn.sum()
        if Wp <= 0 or Wn <= 0:
            return np.nan
        egal = np.bincount(self.gid, weights=wn, minlength=self.ng)
        dessous = np.cumsum(egal) - egal
        return float(wp @ (dessous[self.gid] + 0.5 * egal[self.gid]) / (Wp * Wn))


def verdict(lo, hi, marge):
    if lo >= -marge and hi <= marge:
        return "equivalence"
    if lo > marge:
        return "le premier apporte"
    if hi < -marge:
        return "le second apporte"
    return "indetermine"


donnees = json.loads(gzip.open(PROCESSED / "conservation.json.gz", "rt",
                               encoding="utf-8").read())
res = {"seed": SEED, "n_bootstrap": N_BOOT, "marge_equivalence": MARGE,
       "seuil_profondeur_primaire": SEUIL_PRIMAIRE,
       "n_comparaisons": len(COMPARAISONS), "seuils": {}}

for seuil in SENSIBILITES_COLONNE:
    L = donnees[str(seuil)]
    genes = np.array([x["gene"] for x in L])
    y = np.array([x["label"] for x in L], dtype=np.int64)
    noms = sorted(set(genes))
    gi = np.searchsorted(noms, genes)
    K = len(noms)
    champs = ["score_esm", "score_pos_entropy", "score_gene_null",
              "cons_jsd", "cons_entropie", "cons_freq_mutant"]
    sc = {c: np.array([x[c] for x in L], dtype=np.float64) for c in champs}
    calc = {c: AurocPondere(sc[c], y) for c in champs}
    un = np.ones(y.size)
    point = {c: calc[c](un) for c in champs}

    rng = np.random.default_rng(SEED)
    tir = {c: np.empty(N_BOOT) for c in champs}
    for b in range(N_BOOT):
        w = np.bincount(rng.integers(0, K, K), minlength=K).astype(np.float64)[gi]
        for c in champs:
            tir[c][b] = calc[c](w)

    bloc = {"n_variants": int(y.size), "n_pathogene": int(y.sum()),
            "n_benin": int(y.size - y.sum()), "n_genes": K, "genes": noms,
            "auroc": point, "comparaisons": {}}
    for nom, a, b_, libelle in COMPARAISONS:
        d = tir[a] - tir[b_]
        d = d[~np.isnan(d)]
        lo, hi = float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))
        v = verdict(lo, hi, MARGE)
        bloc["comparaisons"][nom] = {
            "libelle": libelle, "premier": a, "second": b_,
            "delta": point[a] - point[b_], "ic95_grappe_gene": [lo, hi],
            "marge": MARGE, "verdict": v,
            "part_tirages_positifs": float((d > 0).mean())}
        if seuil == SEUIL_PRIMAIRE:
            print(f"{nom:4s} {libelle:58s}")
            print(f"     delta {point[a] - point[b_]:+.4f}  "
                  f"IC [{lo:+.4f} ; {hi:+.4f}]  marge +-{MARGE:.4f}  -> {v.upper()}")
    res["seuils"][str(seuil)] = bloc
    if seuil == SEUIL_PRIMAIRE:
        print(f"\n     AUROC : " + "  ".join(
            f"{c}={point[c]:.4f}" for c in champs) + "\n")

(RESULTS / "comparaison05.json").write_text(
    json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
print("results/comparaison05.json")
