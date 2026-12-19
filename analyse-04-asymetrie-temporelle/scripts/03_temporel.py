"""H1 a H4 : asymetrie temporelle dirigee, contre temoin apparie (QUESTION.md 5-6, 9).

Dispositif, tel que fige :
  cas    = residu dont le PREMIER faux-sens de la classe cible apparait a l'instantane T,
           portant au moins un autre faux-sens deja present a T-1 ;
  temoin = residu portant au moins un faux-sens a T-1 et n'acquerant PAS cette classe
           a T ni avant, apparie sur la meme transition T-1 -> T et sur la profondeur.

Mise en commun par l'estimateur de Mantel-Haenszel du rapport de risques, sur les strates
(profondeur a T-1) x (transition T-1 -> T). Bootstrap groupe par residu.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import ANNEES, PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
RATIO_TEMOINS = 20          # temoins echantillonnes par cas (QUESTION.md section 9)
SEUILS = {"H1": 1.50, "H2": 1.00, "H3": 1.50, "H4": 1.25, "H5": 0.02}
CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
CL = {c: i for i, c in enumerate(CLASSES)}
STRATES = [(1, 1, "1"), (2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 6, "5-6"),
           (7, 10**9, "7+")]
ABSENT = -1

print("Chargement des instantanes...")
cles_l, par_an = [], []
for an in ANNEES:
    d = np.load(PROCESSED / f"snap_{an}.npz")
    ok = (d["etoiles"] >= 1) & (d["classe"] >= 0)
    cle = ((d["gene"][ok].astype(np.int64) * 100_000 + d["pos"][ok]) * 1024
           + d["wt"][ok].astype(np.int64) * 32 + d["mut"][ok])
    par_an.append((cle, d["classe"][ok]))
    cles_l.append(cle)
    print(f"  {an} : {cle.size:,} variants a >= 1 etoile")

cles = np.unique(np.concatenate(cles_l))
del cles_l
S = len(ANNEES)
M = np.full((cles.size, S), ABSENT, dtype=np.int8)
for s, (cle, cl) in enumerate(par_an):
    M[np.searchsorted(cles, cle), s] = cl
del par_an
res_u, res_inv = np.unique(cles // 1024, return_inverse=True)
R = res_u.size
present = M != ABSENT
print(f"\n{cles.size:,} variants distincts, {R:,} residus, {S} instantanes")

nV = np.empty((R, S), dtype=np.int32)
for s in range(S):
    nV[:, s] = np.bincount(res_inv, weights=present[:, s], minlength=R)


def premiere(n):
    a = n >= 1
    return np.where(a.any(axis=1), a.argmax(axis=1), -1)


def mh(a, n1, b, n0):
    n = n1 + n0
    ok = n > 0
    num = float(np.sum(a[ok] * n0[ok] / n[ok]))
    den = float(np.sum(b[ok] * n1[ok] / n[ok]))
    return num / den if den > 0 else None


def construire(etiquette, nom):
    """Monte les strates et renvoie, par statistique, les lignes (strate, groupe, residu)."""
    cible = M == etiquette
    nC = np.empty((R, S), dtype=np.int32)
    for s in range(S):
        nC[:, s] = np.bincount(res_inv, weights=cible[:, s], minlength=R)
    T = premiere(nC)
    rng = np.random.default_rng(SEED)
    lignes = {k: {"sg": [], "res": [], "ct": [], "ev": []}
              for k in ("reclassement", "arrivee")}
    detail, sg_id = [], 0
    for lo, hi, lab in STRATES:
        for t in range(1, S):
            dans = (nV[:, t - 1] >= lo) & (nV[:, t - 1] <= hi)
            cas_r = np.flatnonzero(dans & (T == t))
            tem_r = np.flatnonzero(dans & ((T == -1) | (T > t)))
            if cas_r.size == 0 or tem_r.size == 0:
                continue
            n_tem_total = int(tem_r.size)
            if tem_r.size > RATIO_TEMOINS * cas_r.size:
                tem_r = rng.choice(tem_r, RATIO_TEMOINS * cas_r.size, replace=False)
            # variants concernes par chaque statistique
            vb = present[:, t - 1] & ~cible[:, t] & present[:, S - 1]   # reclassement
            va = ~present[:, t] & present[:, S - 1]                     # arrivee apres T
            ligne_detail = {"profondeur": lab,
                            "transition": f"{ANNEES[t - 1]}->{ANNEES[t]}",
                            "n_residus_cas": int(cas_r.size),
                            "n_residus_temoin_disponibles": n_tem_total,
                            "n_residus_temoin_retenus": int(tem_r.size)}
            for k, masque in (("reclassement", vb), ("arrivee", va)):
                ct_tout = np.bincount(res_inv[masque], minlength=R)
                ev_tout = np.bincount(res_inv[masque & cible[:, S - 1]], minlength=R)
                for gr, rr in ((0, cas_r), (1, tem_r)):
                    garde = ct_tout[rr] > 0
                    rr2 = rr[garde]
                    if rr2.size == 0:
                        continue
                    lignes[k]["sg"].append(np.full(rr2.size, sg_id * 2 + gr, np.int64))
                    lignes[k]["res"].append(rr2)
                    lignes[k]["ct"].append(ct_tout[rr2].astype(np.float64))
                    lignes[k]["ev"].append(ev_tout[rr2].astype(np.float64))
                ligne_detail[k] = {
                    "cas_evenement": int(ev_tout[cas_r].sum()),
                    "cas_total": int(ct_tout[cas_r].sum()),
                    "temoin_evenement": int(ev_tout[tem_r].sum()),
                    "temoin_total": int(ct_tout[tem_r].sum())}
            detail.append(ligne_detail)
            sg_id += 1
    for k in lignes:
        for c in lignes[k]:
            lignes[k][c] = (np.concatenate(lignes[k][c]) if lignes[k][c]
                            else np.empty(0, np.int64 if c in ("sg", "res") else float))
    return {"nom": nom, "T": T, "lignes": lignes, "detail": detail, "n_strates": sg_id}


def stat(l, n_sg, w=None):
    if l["sg"].size == 0:
        return None
    wv = 1.0 if w is None else w[l["res_eff"]]
    A = np.bincount(l["sg"], weights=wv * l["ev"], minlength=2 * n_sg)
    N = np.bincount(l["sg"], weights=wv * l["ct"], minlength=2 * n_sg)
    return mh(A[0::2], N[0::2], A[1::2], N[1::2])


res = {"seed": SEED, "n_bootstrap": N_BOOT, "ratio_temoins_par_cas": RATIO_TEMOINS,
       "seuils": SEUILS, "annees": ANNEES, "n_variants": int(cles.size),
       "n_residus": int(R),
       "regle_de_mise_en_commun": "rapport de risques de Mantel-Haenszel sur les strates "
                                  "(profondeur a T-1) x (transition T-1 -> T)"}

for etiquette, nom in ((CL["P"], "pathogene"), (CL["B"], "benin")):
    print(f"\n=== dispositif {nom} ===")
    d = construire(etiquette, nom)
    bloc = {"n_residus_cas_total": int((d["T"] >= 1).sum()),
            "n_residus_jamais": int((d["T"] == -1).sum()),
            "n_strates": d["n_strates"], "strates": d["detail"]}
    # residus effectivement utilises : le bootstrap reechantillonne ceux-la
    tous = np.unique(np.concatenate([d["lignes"][k]["res"] for k in d["lignes"]
                                     if d["lignes"][k]["res"].size]))
    Reff = tous.size
    for k in d["lignes"]:
        if d["lignes"][k]["res"].size:
            d["lignes"][k]["res_eff"] = np.searchsorted(tous, d["lignes"][k]["res"])
    bloc["n_residus_reechantillonnes"] = int(Reff)
    print(f"  {bloc['n_residus_cas_total']:,} residus cas, {d['n_strates']} strates, "
          f"{Reff:,} residus reechantillonnes")
    rng = np.random.default_rng(SEED)
    for k in ("reclassement", "arrivee"):
        l = d["lignes"][k]
        pt = stat(l, d["n_strates"])
        if pt is None:
            bloc[k] = {"rapport_mh": None}
            continue
        A = np.bincount(l["sg"], weights=l["ev"], minlength=2 * d["n_strates"])
        N = np.bincount(l["sg"], weights=l["ct"], minlength=2 * d["n_strates"])
        tir = np.empty(N_BOOT)
        bon = np.zeros(N_BOOT, dtype=bool)
        for i in range(N_BOOT):
            # equivalent a multinomial(Reff, uniforme), nettement plus rapide
            w = np.bincount(rng.integers(0, Reff, Reff),
                            minlength=Reff).astype(np.float64)
            v = stat(l, d["n_strates"], w)
            if v is not None:
                tir[i] = v; bon[i] = True
        bloc[k] = {"rapport_mh": pt,
                   "ic95": [float(np.percentile(tir[bon], 2.5)),
                            float(np.percentile(tir[bon], 97.5))],
                   "taux_cas": float(A[0::2].sum() / N[0::2].sum()),
                   "taux_temoin": float(A[1::2].sum() / N[1::2].sum()),
                   "n_variants_cas": int(N[0::2].sum()),
                   "n_variants_temoin": int(N[1::2].sum())}
        print(f"  {k:13s} MH = {pt:.4f}  IC {bloc[k]['ic95']}  "
              f"(cas {bloc[k]['taux_cas']:.4f} sur {bloc[k]['n_variants_cas']:,} ; "
              f"temoin {bloc[k]['taux_temoin']:.4f} sur {bloc[k]['n_variants_temoin']:,})")
    res[nom] = bloc

res["H1_atteinte"] = bool(res["pathogene"]["reclassement"]["rapport_mh"] >= SEUILS["H1"])
res["H2_atteinte"] = bool(res["pathogene"]["reclassement"]["ic95"][0] > SEUILS["H2"])
res["H3_atteinte"] = bool(res["pathogene"]["arrivee"]["rapport_mh"] >= SEUILS["H3"])
res["H4_atteinte"] = bool(res["benin"]["reclassement"]["rapport_mh"] <= SEUILS["H4"])
(RESULTS / "temporel.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
for h in ("H1", "H2", "H3", "H4"):
    print(f"{h} : {'atteinte' if res[h + '_atteinte'] else 'REJETEE'}")
print("\nresults/temporel.json")
