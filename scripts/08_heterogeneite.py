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


# Un modele absent ne doit pas faire perdre le travail de l'autre : si le 3B n'a pas
# tourne (OOM, coupure, poids non telecharges), on traite ce qui est la et on le DIT,
# au lieu de planter et de jeter les 650M deja scores.
def modeles_disponibles():
    dispo, manquants = {}, []
    for m, court in MODELES.items():
        if (PROCESSED / f"final_{m}_labeled.csv").exists():
            dispo[m] = court
        else:
            manquants.append(court)
    if manquants:
        print(f"ATTENTION : modele(s) absent(s), ignore(s) : {', '.join(manquants)}")
    if not dispo:
        raise SystemExit("aucun modele score : lancer d'abord 03_score_esm.py")
    return dispo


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

for modele, court in modeles_disponibles().items():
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
        # Un gene parfaitement separe a une AUROC de 1,0 dans TOUS les tirages, donc une
        # variance bootstrap exactement nulle, donc un poids infini. Sans ce garde-fou :
        # theta_bar = NaN, Q = NaN, et comme « if Q > 0 » est FAUX pour NaN on tombe dans
        # le else et I2 = 0,0 ; pire, (NaN >= x).mean() vaut 0, donc les deux p-valeurs
        # ressortent a 0,0000. Le tableau publierait « heterogeneite nulle, p maximalement
        # significatif », les deux fabriques, avec un simple RuntimeWarning. A 6 genes ce
        # cas ne s'est jamais presente ; a plusieurs centaines il est quasi certain.
        degeneres = [eff[i]["gene"] for i in np.flatnonzero(~(var > 0))]
        garde = var > 0
        if degeneres:
            print(f"    {len(degeneres)} gene(s) a variance nulle ecarte(s) : "
                  f"{', '.join(degeneres)}")
        th, var = th[garde], var[garde]
        if th.size < 2:
            raise SystemExit(
                f"{modele}/{p} : moins de 2 genes a variance non nulle, le test "
                f"d'heterogeneite n'a pas de sens ({len(degeneres)} ecarte(s))")
        # Ecarter les variances EXACTEMENT nulles ne suffit pas : un gene presque
        # parfaitement separe garde une variance minuscule (1e-8), survit au
        # garde-fou, et son poids 1/var ecrase tous les autres : theta_bar
        # s'effondre sur son AUROC et le verdict bascule. Le garde-fou precedent
        # DEPLACAIT le defaut au lieu de le fermer.
        plancher = float(np.median(var)) * 1e-3
        n_bornes = int((var < plancher).sum())
        if n_bornes:
            print(f'    {n_bornes} gene(s) a variance sous le plancher, bornee(s)')
        var = np.maximum(var, plancher)
        w = 1.0 / var
        theta_bar = float((w * th).sum() / w.sum())
        Q = float((w * (th - theta_bar) ** 2).sum())
        k = th.size
        # Exigence explicite : si un NaN ou un inf apparait malgre tout, on plante.
        if not (np.isfinite(theta_bar) and np.isfinite(Q) and np.all(np.isfinite(w))):
            raise AssertionError(
                f"{modele}/{p} : valeur non finie dans le test d'heterogeneite "
                f"(theta_bar={theta_bar}, Q={Q}). Refus de publier un I2 ou une p-valeur "
                f"fabriques.")
        I2 = float(max(0.0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0

        # --- distribution nulle de l'etendue ET de Q, sous homogeneite ---
        # chaque gene tire autour de la MEME valeur commune, avec SA propre variance :
        # c'est exactement l'hypothese nulle « les genes ne different pas ».
        sim = rng.normal(theta_bar, np.sqrt(var)[None, :], size=(N_SIM, k))
        etendues_nulles = sim.max(axis=1) - sim.min(axis=1)
        Q_nuls = (w[None, :] * (sim - (w[None, :] * sim).sum(axis=1, keepdims=True)
                                / w.sum()) ** 2).sum(axis=1)
        if not np.all(np.isfinite(etendues_nulles)) or not np.all(np.isfinite(Q_nuls)):
            raise AssertionError(
                f"{modele}/{p} : distribution nulle non finie. Refus de publier une "
                f"p-valeur fabriquee.")
        bloc["predicteurs"][p] = {
            "etendue_observee": etendue,
            "n_genes_variance_nulle_ecartes": len(degeneres),
            "genes_variance_nulle_ecartes": degeneres,
            "n_genes_retenus_pour_Q": int(k),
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
