"""Lignes de base naives, sans aucun modele appris, plus le null d'identite de gene.

Convention de signe, valable partout ensuite : **un score eleve = plus pathogene**.
Le log-odds d'ESM-2 est negatif pour les variants deleteres, on prend donc son oppose.
Sans cette convention les AUROC sortiraient inversees (0,2 au lieu de 0,8).

Lignes de base :
  blosum62   -- oppose du score BLOSUM62 de la substitution. N'utilise ni la position
                ni la proteine : seulement « ces deux acides amines se remplacent-ils
                souvent dans les alignements ? ». C'est le plancher absolu.
  grantham   -- distance de Grantham (1974) : difference physico-chimique entre les
                deux acides amines (composition, polarite, volume). Idem, sans position.
  hydropathy -- variation absolue d'hydrophobicite (Kyte-Doolittle).
  pos_entropy-- oppose de l'entropie de la distribution d'ESM-2 a la position masquee.
                Ce n'est PAS une ligne de base naive mais une ablation : elle mesure
                « cette position est-elle contrainte ? » sans tenir compte de quelle
                substitution est en jeu. Elle isole la part purement positionnelle.
  gene_null  -- fraction de variants pathogenes du gene, en validation croisee a
                10 plis (seed 0). N'utilise AUCUNE information sur le variant, juste
                son gene. C'est l'instrument de mesure du preprint d'aout 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Ni biopython ni scikit-learn ici : sur cette machine le controle d'application de
# Windows bloque l'import de leurs extensions compilees (voir SETUP.md). BLOSUM62 est
# une matrice publiee et figee, on l'ecrit donc en clair, avec des assertions contre
# des valeurs connues. La validation croisee du null tient en dix lignes de numpy.

ROOT = Path(__file__).resolve().parent.parent
PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"

SEED = 0
AA20 = "ACDEFGHIKLMNPQRSTVWY"

# --- Grantham 1974 : reconstruit depuis la formule, pas depuis une table recopiee ---
# proprietes (composition, polarite, volume molaire)
GRANTHAM_PROPS = {
    "A": (0.00, 8.1, 31.0),  "R": (0.65, 10.5, 124.0), "N": (1.33, 11.6, 56.0),
    "D": (1.38, 13.0, 54.0), "C": (2.75, 5.5, 55.0),   "Q": (0.89, 10.5, 85.0),
    "E": (0.92, 12.3, 83.0), "G": (0.74, 9.0, 3.0),    "H": (0.58, 10.4, 96.0),
    "I": (0.00, 5.2, 111.0), "L": (0.00, 4.9, 111.0),  "K": (0.33, 11.3, 119.0),
    "M": (0.00, 5.7, 105.0), "F": (0.00, 5.2, 132.0),  "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32.0),  "T": (0.71, 8.6, 61.0),   "W": (0.13, 5.4, 170.0),
    "Y": (0.20, 6.2, 136.0), "V": (0.00, 5.9, 84.0),
}
ALPHA, BETA, GAMMA, RHO = 1.833, 0.1018, 0.000399, 50.723

def grantham(a: str, b: str) -> float:
    ca, pa, va = GRANTHAM_PROPS[a]
    cb, pb, vb = GRANTHAM_PROPS[b]
    return RHO * ((ALPHA * (ca - cb) ** 2
                   + BETA * (pa - pb) ** 2
                   + GAMMA * (va - vb) ** 2) ** 0.5)

# Kyte-Doolittle
HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# --- BLOSUM62 (NCBI), ordre canonique ARNDCQEGHILKMFPSTWYV ---
_B62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
BLOSUM62 = {}
for _i, _line in enumerate(_B62_ROWS.strip().splitlines()):
    for _j, _v in enumerate(_line.split()):
        BLOSUM62[(_B62_ORDER[_i], _B62_ORDER[_j])] = int(_v)


def check_blosum() -> dict:
    """Symetrie + valeurs publiees connues. Une faute de frappe dans la matrice
    fausserait silencieusement la principale ligne de base."""
    assert len(BLOSUM62) == 400, f"matrice incomplete : {len(BLOSUM62)} entrees"
    for a in _B62_ORDER:
        for b in _B62_ORDER:
            assert BLOSUM62[(a, b)] == BLOSUM62[(b, a)], f"asymetrie en {a}{b}"
    known = {("W", "W"): 11, ("C", "C"): 9, ("P", "P"): 7, ("H", "Y"): 2,
             ("R", "K"): 2, ("G", "W"): -2, ("I", "V"): 3, ("F", "Y"): 3,
             ("D", "E"): 2, ("A", "A"): 4}
    rep = {}
    for (a, b), exp in known.items():
        got = BLOSUM62[(a, b)]
        assert got == exp, f"BLOSUM62[{a},{b}] = {got}, attendu {exp}"
        rep[f"{a}{b}"] = got
    return {"n_entrees": len(BLOSUM62), "symetrique": True, "valeurs_verifiees": rep}


def check_grantham() -> dict:
    """Verifie la formule contre des valeurs publiees connues de Grantham 1974."""
    known = {("L", "I"): 5, ("I", "V"): 29, ("S", "R"): 110, ("G", "W"): 184,
             ("C", "W"): 215, ("A", "G"): 60}
    report = {}
    for (a, b), expected in known.items():
        got = round(grantham(a, b))
        report[f"{a}->{b}"] = {"attendu": expected, "obtenu": got,
                               "ecart": abs(got - expected)}
    return report


def gene_null(df: pd.DataFrame, n_splits: int = 10) -> np.ndarray:
    """Null d'identite de gene, en validation croisee.

    Pour chaque pli, le score d'un variant est la fraction de pathogenes de son gene
    **calculee sur les plis d'entrainement uniquement**. Sans cette validation croisee
    le null serait trivialement parfait (il lirait l'etiquette qu'il doit predire).
    Un gene absent de l'entrainement recoit 0.5 (aucune information).
    """
    y = df["label"].to_numpy()
    genes = df["gene"].to_numpy()
    scores = np.full(len(df), np.nan)
    # Validation croisee stratifiee sur (gene, etiquette), en numpy : chaque pli
    # recoit une part de chaque combinaison gene x classe, pour qu'un gene du test
    # soit presque toujours vu a l'entrainement.
    rng = np.random.default_rng(SEED)
    fold = np.empty(len(df), dtype=int)
    strata = [f"{g}_{l}" for g, l in zip(genes, y)]
    for s_val in sorted(set(strata)):
        idx = np.flatnonzero(np.array(strata) == s_val)
        rng.shuffle(idx)
        # repartition tournante : les strates de taille < n_splits sont dispersees
        fold[idx] = np.arange(len(idx)) % n_splits
    for k in range(n_splits):
        te = np.flatnonzero(fold == k)
        tr = np.flatnonzero(fold != k)
        if len(te) == 0:
            continue
        rates = (pd.DataFrame({"gene": genes[tr], "label": y[tr]})
                 .groupby("gene")["label"].mean())
        scores[te] = [rates.get(g, 0.5) for g in genes[te]]
    assert not np.isnan(scores).any()
    return scores


def add_baselines(df: pd.DataFrame, with_null: bool) -> pd.DataFrame:
    out = df.copy()
    out["score_blosum62"] = [-float(BLOSUM62[(r.wt, r.mut)]) for r in df.itertuples()]
    out["score_grantham"] = [grantham(r.wt, r.mut) for r in df.itertuples()]
    out["score_hydropathy"] = [abs(HYDROPATHY[r.wt] - HYDROPATHY[r.mut])
                               for r in df.itertuples()]
    out["score_esm"] = -out["esm_logodds"]          # eleve = pathogene
    out["score_pos_entropy"] = -out["esm_pos_entropy"]  # faible entropie = contraint
    if with_null:
        out["score_gene_null"] = gene_null(df)
    return out


def main() -> None:
    bcheck = check_blosum()
    print("=== Verification de BLOSUM62 ===")
    print(f"  {bcheck['n_entrees']} entrees, symetrique, valeurs connues OK : "
          f"{bcheck['valeurs_verifiees']}")

    gcheck = check_grantham()
    print("=== Verification de la formule de Grantham ===")
    for pair, v in gcheck.items():
        flag = "OK" if v["ecart"] <= 2 else "ECART"
        print(f"  {pair:8s} attendu {v['attendu']:4d}  obtenu {v['obtenu']:4d}  [{flag}]")
    if max(v["ecart"] for v in gcheck.values()) > 2:
        sys.exit("Formule de Grantham incorrecte : arret.")

    models = sorted(p.name.split("scores_")[1].rsplit("_labeled.csv")[0]
                    for p in PROCESSED.glob("scores_*_labeled.csv"))
    print(f"\nModeles trouves : {models}")

    for short in models:
        lab = pd.read_csv(PROCESSED / f"scores_{short}_labeled.csv")
        vus = pd.read_csv(PROCESSED / f"scores_{short}_vus.csv")
        lab = add_baselines(lab, with_null=True)
        vus = add_baselines(vus, with_null=False)
        lab.to_csv(PROCESSED / f"final_{short}_labeled.csv", index=False)
        vus.to_csv(PROCESSED / f"final_{short}_vus.csv", index=False)
        print(f"  {short}: {len(lab):,} etiquetes + {len(vus):,} VUS, "
              f"colonnes de score {[c for c in lab.columns if c.startswith('score_')]}")

    (RESULTS / "baselines_check.json").write_text(json.dumps(
        {"grantham_formule": gcheck, "blosum62": bcheck, "seed": SEED,
         "blosum_source": "matrice NCBI ecrite en clair dans 04_baselines.py, "
                          "verifiee par symetrie et valeurs publiees",
         "convention": "score eleve = plus pathogene"}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
