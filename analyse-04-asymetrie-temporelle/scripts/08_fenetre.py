"""H8, H9 : bras a fenetre appariee (QUESTION.md section 12).

Cas et temoin sont observes sur la MEME fenetre [T-1, T+1]. Le temoin n'a pas recu son
declencheur dedans (T' >= T+2). Les deux groupes ne different donc plus que par une chose :
le declencheur du cas est tombe dans la fenetre, celui du temoin non.

Dans les deux groupes on ecarte le propre declencheur du residu, on ne retient que les
variants presents a T-1 et encore presents a T+1, et l'evenement est « pathogene a T+1 ».
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import ANNEES, PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT, RATIO = 0, 10_000, 20
SEUILS = {"H8": 1.50, "H9": 1.00}
CL_P, CL_B = 0, 1
STRATES = [(1, 1, "1"), (2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 6, "5-6"),
           (7, 10**9, "7+")]
ABSENT = -1

cles_l, par_an = [], []
for an in ANNEES:
    d = np.load(PROCESSED / f"snap_{an}.npz")
    ok = (d["etoiles"] >= 1) & (d["classe"] >= 0)
    cle = ((d["gene"][ok].astype(np.int64) * 100_000 + d["pos"][ok]) * 1024
           + d["wt"][ok].astype(np.int64) * 32 + d["mut"][ok])
    par_an.append((cle, d["classe"][ok])); cles_l.append(cle)
cles = np.unique(np.concatenate(cles_l)); del cles_l
S = len(ANNEES)
M = np.full((cles.size, S), ABSENT, dtype=np.int8)
for s, (cle, cl) in enumerate(par_an):
    M[np.searchsorted(cles, cle), s] = cl
del par_an
res_u, res_inv = np.unique(cles // 1024, return_inverse=True)
R = res_u.size
present = M != ABSENT
nV = np.empty((R, S), dtype=np.int32)
for s in range(S):
    nV[:, s] = np.bincount(res_inv, weights=present[:, s], minlength=R)
print(f"{cles.size:,} variants, {R:,} residus")


def mh(A, N1, B, N0):
    n = N1 + N0
    ok = n > 0
    num = float(np.sum(A[ok] * N0[ok] / n[ok]))
    den = float(np.sum(B[ok] * N1[ok] / n[ok]))
    return num / den if den > 0 else None


def monte(etiquette):
    cible = M == etiquette
    nC = np.empty((R, S), dtype=np.int32)
    for s in range(S):
        nC[:, s] = np.bincount(res_inv, weights=cible[:, s], minlength=R)
    a = nC >= 1
    T = np.where(a.any(axis=1), a.argmax(axis=1), -1)
    tr = T[res_inv]
    declencheur = (tr >= 0) & (np.take_along_axis(
        M, np.clip(tr, 0, None)[:, None], axis=1)[:, 0] == etiquette)
    rng = np.random.default_rng(SEED)
    sg, rs, ct, ev, detail, sgid = [], [], [], [], [], 0
    for lo, hi, lab in STRATES:
        for t in range(1, S - 1):                     # il faut T+1 <= dernier
            dans = (nV[:, t - 1] >= lo) & (nV[:, t - 1] <= hi)
            cas_r = np.flatnonzero(dans & (T == t))
            tem_r = np.flatnonzero(dans & (T >= t + 2))   # declencheur hors fenetre
            if cas_r.size == 0 or tem_r.size == 0:
                continue
            dispo = int(tem_r.size)
            if tem_r.size > RATIO * cas_r.size:
                tem_r = rng.choice(tem_r, RATIO * cas_r.size, replace=False)
            # presents a T-1, encore la a T+1, declencheur du residu ecarte
            vb = present[:, t - 1] & present[:, t + 1] & ~declencheur
            ct_t = np.bincount(res_inv[vb], minlength=R)
            ev_t = np.bincount(res_inv[vb & cible[:, t + 1]], minlength=R)
            for gr, rr in ((0, cas_r), (1, tem_r)):
                rr2 = rr[ct_t[rr] > 0]
                if rr2.size == 0:
                    continue
                sg.append(np.full(rr2.size, sgid * 2 + gr, np.int64)); rs.append(rr2)
                ct.append(ct_t[rr2].astype(np.float64))
                ev.append(ev_t[rr2].astype(np.float64))
            detail.append({"profondeur": lab,
                           "fenetre": f"{ANNEES[t - 1]}->{ANNEES[t + 1]}",
                           "n_residus_cas": int(cas_r.size),
                           "n_residus_temoin_disponibles": dispo,
                           "n_residus_temoin_retenus": int(tem_r.size),
                           "cas_evenement": int(ev_t[cas_r].sum()),
                           "cas_total": int(ct_t[cas_r].sum()),
                           "temoin_evenement": int(ev_t[tem_r].sum()),
                           "temoin_total": int(ct_t[tem_r].sum())})
            sgid += 1
    L = {"sg": np.concatenate(sg), "res": np.concatenate(rs),
         "ct": np.concatenate(ct), "ev": np.concatenate(ev)}
    tous = np.unique(L["res"])
    L["res_eff"] = np.searchsorted(tous, L["res"])
    return L, detail, sgid, tous.size


def stat(L, nsg, w=None):
    wv = 1.0 if w is None else w[L["res_eff"]]
    A = np.bincount(L["sg"], weights=wv * L["ev"], minlength=2 * nsg)
    N = np.bincount(L["sg"], weights=wv * L["ct"], minlength=2 * nsg)
    return mh(A[0::2], N[0::2], A[1::2], N[1::2])


def bras(etiquette, nom):
    L, detail, nsg, Reff = monte(etiquette)
    pt = stat(L, nsg)
    A = np.bincount(L["sg"], weights=L["ev"], minlength=2 * nsg)
    N = np.bincount(L["sg"], weights=L["ct"], minlength=2 * nsg)
    # DEGENERESCENCE STRUCTURELLE : un temoin defini comme « pas de declencheur dans la
    # fenetre » ne peut PAS presenter l'evenement « etre de la classe cible a T+1 »,
    # puisque le declencheur EST la premiere occurrence de cette classe. Le denominateur
    # de Mantel-Haenszel est alors nul par construction, et le bras n'est pas calculable.
    ev_temoin = float(A[1::2].sum())
    if ev_temoin == 0 or pt is None:
        print(f"{nom:28s} NON CALCULABLE : {int(N[1::2].sum()):,} variants temoins, "
              f"{int(ev_temoin)} evenement. Degenerescence structurelle du dispositif.")
        return {"calculable": False,
                "raison": "un temoin sans declencheur dans la fenetre ne peut pas "
                          "presenter l'evenement, qui EST la premiere occurrence de la "
                          "classe cible : le denominateur de Mantel-Haenszel est nul "
                          "par construction",
                "n_variants_cas": int(N[0::2].sum()),
                "n_variants_temoin": int(N[1::2].sum()),
                "evenements_cas": int(A[0::2].sum()),
                "evenements_temoin": int(ev_temoin),
                "n_strates": nsg, "strates": detail}
    rng = np.random.default_rng(SEED)
    tir = np.empty(N_BOOT); bon = np.zeros(N_BOOT, dtype=bool)
    for i in range(N_BOOT):
        w = np.bincount(rng.integers(0, Reff, Reff), minlength=Reff).astype(np.float64)
        v = stat(L, nsg, w)
        if v is not None:
            tir[i] = v; bon[i] = True
    ic = [float(np.percentile(tir[bon], 2.5)), float(np.percentile(tir[bon], 97.5))]
    print(f"{nom:28s} MH = {pt:.4f}  IC [{ic[0]:.4f} ; {ic[1]:.4f}]  "
          f"(cas {A[0::2].sum() / N[0::2].sum():.4%} sur {int(N[0::2].sum()):,} ; "
          f"temoin {A[1::2].sum() / N[1::2].sum():.4%} sur {int(N[1::2].sum()):,})")
    return {"calculable": True, "rapport_mh": pt, "ic95": ic, "n_strates": nsg,
            "n_residus_reechantillonnes": int(Reff),
            "taux_cas": float(A[0::2].sum() / N[0::2].sum()),
            "taux_temoin": float(A[1::2].sum() / N[1::2].sum()),
            "n_variants_cas": int(N[0::2].sum()),
            "n_variants_temoin": int(N[1::2].sum()), "strates": detail}


out = {"seed": SEED, "n_bootstrap": N_BOOT, "ratio_temoins_par_cas": RATIO,
       "seuils": SEUILS, "fenetre": "T-1 a T+1, un instantane apres T"}
out["pathogene"] = bras(CL_P, "pathogene (H8)")
out["benin_post_hoc"] = bras(CL_B, "benin (post-hoc descriptif)")
out["benin_post_hoc"]["statut"] = "post-hoc descriptif, aucun seuil pre-enregistre"
if out["pathogene"].get("calculable"):
    out["H8_atteinte"] = bool(out["pathogene"]["rapport_mh"] >= SEUILS["H8"])
    out["H9_atteinte"] = bool(out["pathogene"]["ic95"][0] > SEUILS["H9"])
    out["benin_egale_ou_depasse_pathogene"] = bool(
        out["benin_post_hoc"]["rapport_mh"] >= out["pathogene"]["rapport_mh"])
else:
    out["H8_atteinte"] = out["H9_atteinte"] = None
    out["verdict"] = ("H8 et H9 ne sont pas rendus : le dispositif de la section 12 est "
                      "structurellement degenere. Voir resultats/fenetre.json.")
(RESULTS / "fenetre.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
if out["H8_atteinte"] is None:
    print("\nH8 et H9 NON RENDUS : dispositif structurellement degenere.")
else:
    print(f"\nH8 {'atteinte' if out['H8_atteinte'] else 'REJETEE'} ; "
          f"H9 {'atteinte' if out['H9_atteinte'] else 'REJETEE'}")
    print(f"benin >= pathogene : {out['benin_egale_ou_depasse_pathogene']}")
print("results/fenetre.json")
