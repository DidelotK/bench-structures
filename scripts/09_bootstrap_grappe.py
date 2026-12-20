"""Bootstrap groupe PAR GENE, comme QUESTION.md ligne 75 l'annoncait.

Ecart au pre-enregistrement decouvert par une relecture adverse externe : le bootstrap
livre dans scripts/metrics.py reechantillonne les positifs et les negatifs separement -
il est stratifie par ETIQUETTE, pas par gene. Il traite donc 2 002 variants comme
independants, alors que ce travail etablit lui-meme que l'identite de gene porte a elle
seule 0,800 d'AUROC : la grappe de gene sous-estime la variance.

Ce script refait les IC en reechantillonnant les GENES avec remise. Les IC sont plus
larges, et c'est le resultat.

Methode : les valeurs ne changeant pas d'un tirage a l'autre, l'ordre de tri est calcule
une fois ; chaque tirage n'est plus qu'une somme cumulee ponderee par la multiplicite du
gene. L'AUROC ponderee traite les ex aequo par demi-poids.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
PREDICTEURS = ["score_esm", "score_pos_entropy", "score_blosum62", "score_grantham",
               "score_hydropathy", "score_gene_null"]
MODELES = {"esm2_t33_650M_UR50D": "650M", "esm2_t36_3B_UR50D": "3B"}


class AurocPondere:
    """AUROC ponderee, ordre de tri precalcule : O(n) par tirage."""

    def __init__(self, s, y):
        self.y = y
        o = np.argsort(s, kind="stable")
        self.o = o
        sv = s[o]
        debut = np.r_[True, sv[1:] != sv[:-1]]
        self.gid = np.cumsum(debut) - 1
        self.ng = int(self.gid[-1]) + 1
        self.pos = (y[o] == 1)

    def __call__(self, w):
        wo = w[self.o]
        wp = wo * self.pos
        wn = wo * ~self.pos
        Wp, Wn = wp.sum(), wn.sum()
        if Wp <= 0 or Wn <= 0:
            return np.nan
        egal = np.bincount(self.gid, weights=wn, minlength=self.ng)
        cum = np.cumsum(egal)
        dessous = cum - egal                      # poids negatifs strictement inferieurs
        contrib = dessous[self.gid] + 0.5 * egal[self.gid]
        return float(wp @ contrib / (Wp * Wn))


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
    lignes = list(csv.DictReader(
        open(PROCESSED / f"final_{modele}_labeled.csv", encoding="utf-8")))
    genes = np.array([x["gene"] for x in lignes])
    y = np.array([int(x["label"]) for x in lignes], dtype=np.int64)
    sc = {p: np.array([float(x[p]) for x in lignes]) for p in PREDICTEURS}
    return genes, y, sc


res = {"seed": SEED, "n_bootstrap": N_BOOT,
       "statut": "ecart au pre-enregistrement, corrige ; QUESTION.md ligne 75 annoncait "
                 "un bootstrap stratifie par gene, l'implementation livree stratifiait "
                 "par etiquette",
       "modeles": {}}

for modele, court in modeles_disponibles().items():
    genes, y, sc = charge(modele)
    noms = sorted(set(genes))
    gi = np.searchsorted(noms, genes)
    K = len(noms)
    calc = {p: AurocPondere(sc[p], y) for p in PREDICTEURS}
    un = np.ones(y.size)
    points = {p: calc[p](un) for p in PREDICTEURS}

    rng = np.random.default_rng(SEED)
    tirages = {p: np.empty(N_BOOT) for p in PREDICTEURS}
    for b in range(N_BOOT):
        m = np.bincount(rng.integers(0, K, K), minlength=K).astype(np.float64)
        w = m[gi]
        for p in PREDICTEURS:
            tirages[p][b] = calc[p](w)

    bloc = {"n_genes_reechantillonnes": K, "genes": noms, "predicteurs": {}, "deltas": {}}
    for p in PREDICTEURS:
        d = tirages[p][~np.isnan(tirages[p])]
        bloc["predicteurs"][p] = {
            "auroc": points[p],
            "ic95_grappe_gene": [float(np.percentile(d, 2.5)),
                                 float(np.percentile(d, 97.5))],
            "n_tirages_valides": int(d.size)}

    # deltas apparies sur les MEMES tirages de genes
    bases = ["score_blosum62", "score_grantham", "score_hydropathy"]
    meilleure_base = max(bases, key=lambda p: points[p])
    for nom, a, b_ in (("H3_esm_moins_meilleure_base", "score_esm", meilleure_base),
                       ("H4_esm_moins_null_identite_gene", "score_esm",
                        "score_gene_null"),
                       ("H5_esm_moins_entropie_position", "score_esm",
                        "score_pos_entropy")):
        dd = tirages[a] - tirages[b_]
        dd = dd[~np.isnan(dd)]
        bloc["deltas"][nom] = {
            "comparateur": b_,
            "delta": points[a] - points[b_],
            "ic95_grappe_gene": [float(np.percentile(dd, 2.5)),
                                 float(np.percentile(dd, 97.5))],
            "part_tirages_positifs": float((dd > 0).mean()),
            "ic_exclut_zero": bool(np.percentile(dd, 2.5) > 0)}
        print(f"{court:5s} {nom:34s} delta {points[a] - points[b_]:+.4f}  "
              f"IC grappe [{np.percentile(dd, 2.5):+.4f} ; "
              f"{np.percentile(dd, 97.5):+.4f}]")
    bloc["meilleure_base_naive"] = meilleure_base
    print(f"{court:5s} AUROC poolee ESM {points['score_esm']:.4f}  IC grappe "
          f"[{bloc['predicteurs']['score_esm']['ic95_grappe_gene'][0]:.4f} ; "
          f"{bloc['predicteurs']['score_esm']['ic95_grappe_gene'][1]:.4f}]")
    res["modeles"][court] = bloc

(RESULTS / "bootstrap_grappe.json").write_text(
    json.dumps(res, indent=2, ensure_ascii=False))
print("\nresults/bootstrap_grappe.json")
