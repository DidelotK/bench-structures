"""H2 revisitee : l'etendue de l'AUROC par gene est-elle petite, ou le jeu est-il petit ?

Correction post-hoc, declenchee par une relecture adverse externe. Le seuil pre-enregistre
de H2 portait sur l'ETENDUE (max - min) de l'AUROC par gene, statistique qui n'a ni
esperance nulle connue ni distribution tabulee, et qui croit avec le nombre de genes.
Trois predicteurs naifs sur cinq franchissent ce seuil sur le meme jeu : il n'etait donc
pas calibre.

Ce script fournit ce qui manquait :
  1. une DISTRIBUTION NULLE de l'etendue sous homogeneite, par simulation, en respectant
     l'effectif et la prevalence de chaque gene ;
  2. un vrai test d'heterogeneite (Q de Cochran, I2), avec p par Monte-Carlo plutot que
     par une loi tabulee - aucune dependance a scipy.

Aucun seuil pre-enregistre n'est deplace. Les verdicts d'origine restent rapportes.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import PROCESSED, RESULTS  # noqa: E402

SEED, N_SIM, N_BOOT = 0, 10_000, 10_000
SEUIL_H2 = 0.15
MIN_PAR_CLASSE = 20
PREDICTEURS = ["score_esm", "score_pos_entropy", "score_blosum62", "score_grantham",
               "score_hydropathy"]
MODELES = {"esm2_t33_650M_UR50D": "650M", "esm2_t36_3B_UR50D": "3B"}


def auroc(s, y):
    """AUROC par les rangs, en float64, ex aequo traites par rang moyen."""
    n1 = float(y.sum()); n0 = float(y.size - n1)
    if n1 == 0 or n0 == 0:
        return np.nan
    o = np.argsort(s, kind="stable")
    sv = s[o]
    r = np.empty(s.size, dtype=np.float64)
    i = 0
    while i < sv.size:
        j = i
        while j + 1 < sv.size and sv[j + 1] == sv[i]:
            j += 1
        r[o[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def charge(modele):
    f = PROCESSED / f"final_{modele}_labeled.csv"
    lignes = list(csv.DictReader(open(f, encoding="utf-8")))
    genes = np.array([x["gene"] for x in lignes])
    y = np.array([int(x["label"]) for x in lignes], dtype=np.int64)
    sc = {p: np.array([float(x[p]) for x in lignes]) for p in PREDICTEURS}
    return genes, y, sc


res = {"seed": SEED, "n_simulations": N_SIM, "n_bootstrap": N_BOOT,
       "seuil_H2_pre_enregistre": SEUIL_H2,
       "statut": "correction post-hoc ; aucun seuil pre-enregistre n'est deplace",
       "modeles": {}}

for modele, court in MODELES.items():
    genes, y, sc = charge(modele)
    evaluables = sorted({g for g in set(genes)
                         if (y[genes == g] == 1).sum() >= MIN_PAR_CLASSE
                         and (y[genes == g] == 0).sum() >= MIN_PAR_CLASSE})
    bloc = {"genes_evaluables": evaluables, "predicteurs": {}}
    rng = np.random.default_rng(SEED)
    for p in PREDICTEURS:
        th, var, eff = [], [], []
        for g in evaluables:
            m = genes == g
            s_g, y_g = sc[p][m], y[m]
            a = auroc(s_g, y_g)
            # variance de l'AUROC du gene, par bootstrap stratifie sur ses propres classes
            ip = np.flatnonzero(y_g == 1); ineg = np.flatnonzero(y_g == 0)
            d = np.empty(N_BOOT)
            for b in range(N_BOOT):
                idx = np.concatenate([rng.choice(ip, ip.size, replace=True),
                                      rng.choice(ineg, ineg.size, replace=True)])
                d[b] = auroc(s_g[idx], y_g[idx])
            th.append(a); var.append(float(np.nanvar(d, ddof=1)))
            eff.append({"gene": g, "auroc": a, "ecart_type": float(np.sqrt(var[-1])),
                        "n_pathogene": int(ip.size), "n_benin": int(ineg.size)})
        th = np.array(th); var = np.array(var)
        etendue = float(th.max() - th.min())

        # --- Q de Cochran et I2, p par Monte-Carlo ---
        w = 1.0 / var
        theta_bar = float((w * th).sum() / w.sum())
        Q = float((w * (th - theta_bar) ** 2).sum())
        k = th.size
        I2 = float(max(0.0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0

        # --- distribution nulle de l'etendue ET de Q, sous homogeneite ---
        # chaque gene tire autour de la MEME valeur commune, avec SA propre variance :
        # c'est exactement l'hypothese nulle « les genes ne different pas ».
        sim = rng.normal(theta_bar, np.sqrt(var)[None, :], size=(N_SIM, k))
        etendues_nulles = sim.max(axis=1) - sim.min(axis=1)
        Q_nuls = (w[None, :] * (sim - (w[None, :] * sim).sum(axis=1, keepdims=True)
                                / w.sum()) ** 2).sum(axis=1)
        bloc["predicteurs"][p] = {
            "etendue_observee": etendue,
            "franchit_le_seuil_pre_enregistre": bool(etendue > SEUIL_H2),
            "etendue_nulle_mediane": float(np.median(etendues_nulles)),
            "etendue_nulle_ic95": [float(np.percentile(etendues_nulles, 2.5)),
                                   float(np.percentile(etendues_nulles, 97.5))],
            "p_etendue_superieure_au_nul": float((etendues_nulles >= etendue).mean()),
            "Q_cochran": Q, "ddl": k - 1, "I2": I2,
            "p_Q_monte_carlo": float((Q_nuls >= Q).mean()),
            "auroc_commune_ponderee": theta_bar,
            "par_gene": eff,
        }
        print(f"{court:5s} {p:20s} etendue {etendue:.4f}  "
              f"nul median {np.median(etendues_nulles):.4f}  "
              f"p={float((etendues_nulles >= etendue).mean()):.4f}  "
              f"I2={I2:.3f}  p_Q={float((Q_nuls >= Q).mean()):.4f}")
    res["modeles"][court] = bloc

(RESULTS / "heterogeneite.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
print("\nresults/heterogeneite.json")
