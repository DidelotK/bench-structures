"""Test decisif pour H5 : isoler le signal de SUBSTITUTION du signal de POSITION.

Pourquoi ce script existe. L'ablation de H5 compare le log-odds complet a l'entropie de
la position masquee. Mais les deux sortent de **la meme distribution** : c'est une
ablation emboitee, pas une ligne de base independante. Une position tres contrainte
produit mecaniquement un log-odds eleve pour n'importe quelle substitution. Le « 95,2 % »
de H5 ne se lit donc pas comme une decomposition propre du signal.

La mesure qui tranche. On se restreint aux **positions portant a la fois un variant
pathogene et un variant benin** etiquetes. Sur ces positions, l'information positionnelle
est **constante par construction** : meme residu sauvage, meme contexte, meme entropie.
Tout pouvoir discriminant qui subsiste est donc du **signal de substitution pur** —
exactement la question clinique (« ce changement-ci est-il delétère ? »).

Deux estimateurs :
  - AUROC **intra-position** (stratifiee) : on ne compare que des paires pathogene/benin
    de la MEME position, puis on agrege. L'entropie y vaut 0,5 exactement, par
    construction, ce qui sert de controle de coherence du code.
  - AUROC poolee sur le meme sous-ensemble, donnee a titre indicatif : une partie de
    l'information positionnelle y subsiste, puisque l'entropie varie d'une position a
    l'autre.

Analyse **descriptive et post-hoc**, ajoutee apres avoir vu les resultats de H5. Elle ne
modifie aucun seuil pre-enregistre et n'est le test d'aucune hypothese pre-enregistree :
elle est rapportee comme telle.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from genes import GENES  # noqa: E402
from metrics import auroc_cpu  # noqa: E402
from paths import PROCESSED, RESULTS  # noqa: E402


def stratified_auroc(df: pd.DataFrame, score_col: str,
                     strata=("gene", "pos")) -> dict:
    """AUROC intra-strate : fraction de paires (pathogene, benin) de la MEME strate
    que le score ordonne correctement. Les ex aequo comptent pour 1/2, comme dans
    la statistique U de Mann-Whitney."""
    conc = ties = total = 0.0
    used = 0
    for _, g in df.groupby(list(strata)):
        p = g.loc[g.label == 1, score_col].to_numpy(float)
        n = g.loc[g.label == 0, score_col].to_numpy(float)
        if len(p) == 0 or len(n) == 0:
            continue
        used += 1
        diff = p[:, None] - n[None, :]
        conc += float((diff > 0).sum())
        ties += float((diff == 0).sum())
        total += float(diff.size)
    if total == 0:
        return {"auroc": float("nan"), "n_strates": 0, "n_paires": 0}
    return {"auroc": (conc + 0.5 * ties) / total,
            "n_strates": used, "n_paires": int(total)}


out = {}
for path in sorted(PROCESSED.glob("final_*_labeled.csv")):
    short = path.name.split("final_")[1].rsplit("_labeled.csv")[0]
    df = pd.read_csv(path)

    # positions portant les DEUX classes
    g = df.groupby(["gene", "pos"])["label"].agg(["sum", "count"])
    both = g[(g["sum"] > 0) & (g["sum"] < g["count"])].index
    sub = df.set_index(["gene", "pos"]).loc[both].reset_index()

    n_pos_tot = int(len(g))
    n_pos_both = int(len(both))

    res = {
        "n_positions_etiquetees": n_pos_tot,
        "n_positions_deux_classes": n_pos_both,
        "fraction_positions_deux_classes": round(n_pos_both / n_pos_tot, 4),
        "n_variants_sur_ces_positions": int(len(sub)),
        "fraction_variants": round(len(sub) / len(df), 4),
        "par_gene": {},
        "intra_position": {},
        "poolee_sur_sous_ensemble": {},
    }
    for gene in sorted(g.index.get_level_values(0).unique()):
        gg = g[g.index.get_level_values(0) == gene]
        bb = [i for i in both if i[0] == gene]
        if len(gg):
            res["par_gene"][gene] = {
                "n_positions": int(len(gg)),
                "n_positions_deux_classes": len(bb),
            }

    rng = np.random.default_rng(0)
    pos_list = list(both)
    for col in ("score_esm", "score_pos_entropy", "score_blosum62",
                "score_grantham", "score_hydropathy"):
        base = stratified_auroc(sub, col)
        # Bootstrap en reechantillonnant les POSITIONS (l'unite independante ici).
        # Avec une dizaine de positions, l'IC est enorme : c'est le point, et il doit
        # apparaitre plutot que d'etre masque par un point estime flatteur.
        draws = []
        idx = sub.set_index(["gene", "pos"])
        for _ in range(2000):
            pick = [pos_list[i] for i in rng.integers(0, len(pos_list), len(pos_list))]
            parts = []
            for k, key_ in enumerate(pick):
                d = idx.loc[[key_]].reset_index()
                d["pos"] = f"{d['pos'].iloc[0]}_{k}"  # strates distinctes si tirage repete
                parts.append(d)
            r = stratified_auroc(pd.concat(parts, ignore_index=True), col)
            if not np.isnan(r["auroc"]):
                draws.append(r["auroc"])
        base["ci_low"] = float(np.percentile(draws, 2.5)) if draws else float("nan")
        base["ci_high"] = float(np.percentile(draws, 97.5)) if draws else float("nan")
        base["n_boot"] = len(draws)
        res["intra_position"][col] = base
        y = sub["label"].to_numpy(float)
        res["poolee_sur_sous_ensemble"][col] = {
            "auroc": auroc_cpu(sub[col].to_numpy(float), y),
            "n": int(len(sub)),
        }
    out[short] = res

    print(f"\n===== {short} =====")
    print(f"  positions etiquetees           : {n_pos_tot}")
    print(f"  dont portant les DEUX classes  : {n_pos_both} "
          f"({n_pos_both/n_pos_tot:.1%})")
    print(f"  variants sur ces positions     : {len(sub)} / {len(df)} "
          f"({len(sub)/len(df):.1%})")
    ip = res["intra_position"]["score_esm"]
    print(f"  paires pathogene/benin intra-position : {ip['n_paires']} "
          f"sur {ip['n_strates']} positions")
    print(f"\n  {'predicteur':26s} {'intra-position':>14s} {'IC 95 %':>18s} "
          f"{'poolee':>8s}")
    for col in ("score_esm", "score_pos_entropy", "score_blosum62",
                "score_grantham", "score_hydropathy"):
        d = res["intra_position"][col]
        b = res["poolee_sur_sous_ensemble"][col]["auroc"]
        print(f"  {col:26s} {d['auroc']:14.3f} "
              f"[{d['ci_low']:.3f}, {d['ci_high']:.3f}]".ljust(62)
              + f"{b:8.3f}")

(RESULTS / "substitution_signal.json").write_text(
    json.dumps(out, indent=2, ensure_ascii=False))
print("\nresults/substitution_signal.json")
print("\nControle de coherence : l'entropie de position doit valoir exactement 0,500")
print("en intra-position (elle est constante dans chaque strate).")
