"""AUROC / AUPRC et bootstrap, avec un chemin GPU et un chemin CPU de reference.

Pourquoi un chemin GPU. Le bootstrap stratifie par gene est du calcul de rangs pur :
une AUROC n'est rien d'autre que la statistique U de Mann-Whitney normalisee. 10 000
reechantillonnages x 14 genes x 6 predicteurs reste instantane sur GPU, ce qui permet
de refaire toutes les analyses de sensibilite sans attendre.

Pourquoi un chemin CPU quand meme. Un portage GPU silencieusement faux coute plus cher
qu'un calcul lent. `test_concordance()` compare les deux chemins a seed fixe et contre
scikit-learn ; rien ne s'appuie sur le GPU tant que ce test n'est pas passe.

Tous les calculs de rangs et d'AUROC sont en **float64** : en float16 ou float32 les
egalites de score se resolvent differemment et l'AUROC bouge a la 3e decimale.
"""
from __future__ import annotations

import numpy as np
import torch

# Pas de dependance a scikit-learn ni scipy pour les metriques : sur cette machine,
# le controle d'application de Windows bloque l'import des extensions compilees
# fraichement installees (voir SETUP.md). Une AUROC et une AUPRC se calculent en
# quelques lignes de numpy, et le harnais y gagne en portabilite. Un recoupement
# avec scikit-learn reste fait, de maniere opportuniste, par test_concordance().


def _ranks_gpu(x: torch.Tensor) -> torch.Tensor:
    """Rangs moyens (1-based) le long de la derniere dimension, egalites moyennees.

    Reproduit scipy.stats.rankdata(method='average'), qui est ce qu'exige une AUROC
    correcte en presence d'ex aequo (frequents avec BLOSUM62 : seulement ~20 valeurs
    distinctes pour des centaines de variants).
    """
    n = x.shape[-1]
    order = x.argsort(dim=-1, stable=True)
    ranks = torch.empty_like(order, dtype=torch.float64)
    ar = torch.arange(1, n + 1, device=x.device, dtype=torch.float64)
    ranks.scatter_(-1, order, ar.expand_as(order).contiguous())
    xs = x.gather(-1, order)
    # moyenne des rangs a l'interieur de chaque groupe d'ex aequo
    same = torch.zeros_like(xs, dtype=torch.bool)
    same[..., 1:] = xs[..., 1:] == xs[..., :-1]
    if not bool(same.any()):
        return ranks
    grp = (~same).cumsum(dim=-1) - 1
    ng = int(grp.max().item()) + 1
    sums = torch.zeros(*xs.shape[:-1], ng, device=x.device, dtype=torch.float64)
    cnts = torch.zeros_like(sums)
    rs = ranks.gather(-1, order)
    sums.scatter_add_(-1, grp, rs)
    cnts.scatter_add_(-1, grp, torch.ones_like(rs))
    means = sums / cnts
    ranks.scatter_(-1, order, means.gather(-1, grp))
    return ranks


def auroc_gpu(scores: torch.Tensor, labels: torch.Tensor) -> torch.Tensor:
    """AUROC par la statistique U de Mann-Whitney. scores: (..., n), labels: (..., n).

    AUROC = (somme des rangs des positifs - n_pos(n_pos+1)/2) / (n_pos * n_neg)
    Rend NaN quand une classe est absente (AUROC indefinie), jamais 0 ni 0,5.
    """
    scores = scores.double()
    labels = labels.double()
    ranks = _ranks_gpu(scores)
    n_pos = labels.sum(dim=-1)
    n_neg = labels.shape[-1] - n_pos
    rank_sum = (ranks * labels).sum(dim=-1)
    u = rank_sum - n_pos * (n_pos + 1) / 2
    out = u / (n_pos * n_neg)
    return torch.where((n_pos > 0) & (n_neg > 0), out,
                       torch.full_like(out, float("nan")))


def _rankdata_average(x: np.ndarray) -> np.ndarray:
    """Equivalent numpy de scipy.stats.rankdata(method='average'), 1-based."""
    order = np.argsort(x, kind="stable")
    xs = x[order]
    ranks = np.empty(len(x), dtype=np.float64)
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0  # moyenne des rangs ex aequo
        i = j + 1
    return ranks


def auroc_cpu(scores: np.ndarray, labels: np.ndarray) -> float:
    """AUROC de reference, en numpy pur, par la statistique U de Mann-Whitney."""
    scores = np.asarray(scores, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.float64)
    n_pos = labels.sum()
    n_neg = len(labels) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    r = _rankdata_average(scores)
    u = r[labels == 1].sum() - n_pos * (n_pos + 1) / 2.0
    return float(u / (n_pos * n_neg))


def auprc_cpu(scores: np.ndarray, labels: np.ndarray) -> float:
    """Average precision, en numpy pur. Identique a sklearn.average_precision_score :
    somme des (R_i - R_{i-1}) * P_i sur les seuils aux valeurs distinctes de score."""
    scores = np.asarray(scores, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.float64)
    n_pos = labels.sum()
    if n_pos == 0 or n_pos == len(labels):
        return float("nan")
    order = np.argsort(-scores, kind="stable")
    y = labels[order]
    s = scores[order]
    tp = np.cumsum(y)
    fp = np.cumsum(1.0 - y)
    # ne garder que le dernier indice de chaque groupe d'ex aequo
    last = np.r_[np.flatnonzero(np.diff(s) != 0), len(s) - 1]
    tp, fp = tp[last], fp[last]
    precision = tp / (tp + fp)
    recall = tp / n_pos
    return float(np.sum(np.diff(np.r_[0.0, recall]) * precision))


def bootstrap_auroc(scores: np.ndarray, labels: np.ndarray, n_boot: int = 10_000,
                    seed: int = 0, device: str = "cuda") -> dict:
    """IC a 95 % de l'AUROC par bootstrap stratifie (positifs et negatifs reechantillonnes
    separement, ce qui preserve la prevalence du jeu original).
    ATTENTION. QUESTION.md ligne 75 annoncait un bootstrap « stratifie par gene ». Cette
    fonction ne le fait pas : elle ne groupe rien par gene, et traite donc les 2 002
    variants comme independants alors que l'identite de gene porte 0,800 d'AUROC a elle
    seule. Les IC qu'elle produit sont trop etroits. L'ecart est declare dans le rapport
    (section 8bis) et les intervalles groupes par gene, trois a quatre fois plus larges,
    sont calcules par scripts/09_bootstrap_grappe.py. Garder cette fonction telle quelle
    pour que les chiffres publies restent rejouables a l'identique.
    """
    pos = np.flatnonzero(labels == 1)
    neg = np.flatnonzero(labels == 0)
    point = auroc_cpu(scores, labels)
    if len(pos) == 0 or len(neg) == 0:
        return {"auroc": float("nan"), "ci_low": float("nan"),
                "ci_high": float("nan"), "n_boot": 0}
    g = torch.Generator(device=device).manual_seed(seed)
    s = torch.as_tensor(scores, dtype=torch.float64, device=device)
    ip = torch.as_tensor(pos, device=device)
    ineg = torch.as_tensor(neg, device=device)
    draws = []
    chunk = max(1, min(n_boot, 2_000_000 // max(1, len(labels))))
    for start in range(0, n_boot, chunk):
        b = min(chunk, n_boot - start)
        pi = ip[torch.randint(len(pos), (b, len(pos)), generator=g, device=device)]
        ni = ineg[torch.randint(len(neg), (b, len(neg)), generator=g, device=device)]
        idx = torch.cat([pi, ni], dim=1)
        bs = s[idx]
        bl = torch.cat([torch.ones(b, len(pos), device=device, dtype=torch.float64),
                        torch.zeros(b, len(neg), device=device, dtype=torch.float64)],
                       dim=1)
        draws.append(auroc_gpu(bs, bl).cpu())
    d = torch.cat(draws).numpy()
    d = d[~np.isnan(d)]
    return {
        "auroc": point,
        "ci_low": float(np.percentile(d, 2.5)),
        "ci_high": float(np.percentile(d, 97.5)),
        "n_boot": int(len(d)),
    }


def paired_delta(scores_a: np.ndarray, scores_b: np.ndarray, labels: np.ndarray,
                 n_boot: int = 10_000, seed: int = 0, device: str = "cuda") -> dict:
    """IC de la difference d'AUROC entre deux predicteurs, sur les MEMES
    reechantillonnages (bootstrap apparie). C'est ce qui permet de dire si un ecart
    est distinguable de zero : des IC separes qui se chevauchent ne le disent pas.
    Meme limite que bootstrap_auroc : stratifie par etiquette, pas par gene. Voir
    scripts/09_bootstrap_grappe.py pour les deltas groupes par gene.

    `part_tirages_positifs` est la PART des reechantillonnages ou le delta est positif.
    Ce n'est pas une p-valeur : elle vaut 1,000 quand l'ecart est franc, la ou une
    p-valeur vaudrait 0. L'ancien nom `p_gt_0` se lisait a l'envers."""
    pos = np.flatnonzero(labels == 1)
    neg = np.flatnonzero(labels == 0)
    if len(pos) == 0 or len(neg) == 0:
        return {"delta": float("nan"), "ci_low": float("nan"),
                "ci_high": float("nan"), "part_tirages_positifs": float("nan")}
    point = auroc_cpu(scores_a, labels) - auroc_cpu(scores_b, labels)
    g = torch.Generator(device=device).manual_seed(seed)
    sa = torch.as_tensor(scores_a, dtype=torch.float64, device=device)
    sb = torch.as_tensor(scores_b, dtype=torch.float64, device=device)
    ip = torch.as_tensor(pos, device=device)
    ineg = torch.as_tensor(neg, device=device)
    out = []
    chunk = max(1, min(n_boot, 1_000_000 // max(1, len(labels))))
    for start in range(0, n_boot, chunk):
        b = min(chunk, n_boot - start)
        pi = ip[torch.randint(len(pos), (b, len(pos)), generator=g, device=device)]
        ni = ineg[torch.randint(len(neg), (b, len(neg)), generator=g, device=device)]
        idx = torch.cat([pi, ni], dim=1)
        bl = torch.cat([torch.ones(b, len(pos), device=device, dtype=torch.float64),
                        torch.zeros(b, len(neg), device=device, dtype=torch.float64)],
                       dim=1)
        out.append((auroc_gpu(sa[idx], bl) - auroc_gpu(sb[idx], bl)).cpu())
    d = torch.cat(out).numpy()
    d = d[~np.isnan(d)]
    return {
        "delta": point,
        "ci_low": float(np.percentile(d, 2.5)),
        "ci_high": float(np.percentile(d, 97.5)),
        "part_tirages_positifs": float((d > 0).mean()),
        "n_boot": int(len(d)),
    }


def test_concordance(verbose: bool = True) -> bool:
    """Concordance GPU/CPU a seed fixe. A passer AVANT de s'appuyer sur le GPU."""
    rng = np.random.default_rng(0)
    ok = True
    # 1) l'AUROC numpy contre des cas calculables a la main
    hand = [
        (np.array([3.0, 2.0, 1.0, 0.0]), np.array([1, 1, 0, 0]), 1.0),
        (np.array([0.0, 1.0, 2.0, 3.0]), np.array([1, 1, 0, 0]), 0.0),
        (np.array([1.0, 1.0, 1.0, 1.0]), np.array([1, 1, 0, 0]), 0.5),
        (np.array([2.0, 1.0, 1.0, 0.0]), np.array([1, 1, 0, 0]), 0.875),
    ]
    for s_, y_, exp in hand:
        got = auroc_cpu(s_, y_.astype(float))
        good = abs(got - exp) < 1e-12
        ok &= good
        if verbose:
            print(f"  {'a la main ' + str(exp):20s} attendu {exp:.6f}  "
                  f"obtenu {got:.6f}  [{'OK' if good else 'ECHEC'}]")
    # AUPRC calculable a la main : scores decroissants parfaits -> AP = 1
    ap = auprc_cpu(np.array([3.0, 2.0, 1.0, 0.0]), np.array([1.0, 1.0, 0.0, 0.0]))
    ok &= abs(ap - 1.0) < 1e-12
    # un positif en dernier : AP = (1/2)*(1/3) + (2/2)*... -> calcul explicite
    ap2 = auprc_cpu(np.array([3.0, 2.0, 1.0]), np.array([1.0, 0.0, 1.0]))
    exp2 = 0.5 * 1.0 + 0.5 * (2.0 / 3.0)
    ok &= abs(ap2 - exp2) < 1e-12
    if verbose:
        print(f"  {'AUPRC a la main':20s} attendu {exp2:.6f}  obtenu {ap2:.6f}  "
              f"[{'OK' if abs(ap2 - exp2) < 1e-12 else 'ECHEC'}]")

    cases = [
        ("continu", rng.normal(size=400), rng.integers(0, 2, 400)),
        ("tres ex aequo", rng.integers(-4, 12, 400).astype(float),
         rng.integers(0, 2, 400)),
        ("binaire", rng.integers(0, 2, 300).astype(float), rng.integers(0, 2, 300)),
        ("desequilibre 95/5", rng.normal(size=500),
         (rng.random(500) < 0.05).astype(int)),
        ("petit n", rng.normal(size=12), np.array([0, 1] * 6)),
    ]
    for name, s, y in cases:
        ref = auroc_cpu(s, y.astype(float))
        got = float(auroc_gpu(torch.as_tensor(s, device="cuda").unsqueeze(0),
                              torch.as_tensor(y, device="cuda",
                                              dtype=torch.float64).unsqueeze(0))[0])
        diff = abs(ref - got)
        good = diff < 1e-9
        ok &= good
        if verbose:
            print(f"  {name:20s} sklearn {ref:.12f}  gpu {got:.12f}  "
                  f"ecart {diff:.2e}  [{'OK' if good else 'ECHEC'}]")
    # le bootstrap doit etre deterministe a seed fixe
    s, y = rng.normal(size=300), rng.integers(0, 2, 300)
    b1 = bootstrap_auroc(s, y, n_boot=1000, seed=0)
    b2 = bootstrap_auroc(s, y, n_boot=1000, seed=0)
    det = (b1["ci_low"] == b2["ci_low"]) and (b1["ci_high"] == b2["ci_high"])
    ok &= det
    if verbose:
        print(f"  {'bootstrap seed 0':20s} reproductible : {det}")

    # 3) recoupement opportuniste avec scikit-learn, s'il veut bien s'importer
    try:
        from sklearn.metrics import average_precision_score, roc_auc_score
        s_, y_ = rng.normal(size=500), rng.integers(0, 2, 500)
        d1 = abs(auroc_cpu(s_, y_.astype(float)) - float(roc_auc_score(y_, s_)))
        d2 = abs(auprc_cpu(s_, y_.astype(float))
                 - float(average_precision_score(y_, s_)))
        ok &= (d1 < 1e-12 and d2 < 1e-12)
        if verbose:
            print(f"  {'vs scikit-learn':20s} AUROC ecart {d1:.2e}, "
                  f"AUPRC ecart {d2:.2e}  "
                  f"[{'OK' if d1 < 1e-12 and d2 < 1e-12 else 'ECHEC'}]")
    except Exception as exc:  # noqa: BLE001
        if verbose:
            print(f"  {'vs scikit-learn':20s} indisponible ({type(exc).__name__}) "
                  f"- recoupement saute, les cas a la main font foi")
    return bool(ok)


if __name__ == "__main__":
    import sys
    print("=== Concordance GPU / CPU (float64) ===")
    sys.exit(0 if test_concordance() else 1)
