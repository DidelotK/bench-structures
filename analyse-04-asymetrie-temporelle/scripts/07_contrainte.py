"""H6, H7 : cas contre temoin apparie sur la contrainte (QUESTION.md section 10).

Le temoin n'est plus « n'acquiert pas de pathogene » mais « en acquiert un PLUS TARD » :
aussi contraint qu'un cas, et n'en differant que par la date.

Garde-fou contre la divergence de code : ce script recalcule aussi le temoin large de la
section 5 et **verifie** qu'il retrouve exactement le rapport de results/temporel.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import ANNEES, PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
RATIO_TEMOINS = 20
SEUILS = {"H6": 1.50, "H7": 1.00}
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
    par_an.append((cle, d["classe"][ok]))
    cles_l.append(cle)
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
nV = np.empty((R, S), dtype=np.int32)
for s in range(S):
    nV[:, s] = np.bincount(res_inv, weights=present[:, s], minlength=R)


def premiere(etiquette):
    c = M == etiquette
    nC = np.empty((R, S), dtype=np.int32)
    for s in range(S):
        nC[:, s] = np.bincount(res_inv, weights=c[:, s], minlength=R)
    a = nC >= 1
    return c, np.where(a.any(axis=1), a.argmax(axis=1), -1)


cible, T = premiere(CL_P)
cible_courante_P = cible
print(f"{cles.size:,} variants, {R:,} residus")


def mh(A, N1, B, N0):
    n = N1 + N0
    ok = n > 0
    num = float(np.sum(A[ok] * N0[ok] / n[ok]))
    den = float(np.sum(B[ok] * N1[ok] / n[ok]))
    return num / den if den > 0 else None


def monte(definition_temoin, cible, T, exclusion):
    # variant appartenant a un residu et portant la classe cible a la date T de CE residu
    tr = T[res_inv]
    declencheur = (tr >= 0) & (np.take_along_axis(
        M, np.clip(tr, 0, None)[:, None], axis=1)[:, 0] == (
            CL_P if cible is cible_courante_P else CL_B))
    rng = np.random.default_rng(SEED)
    sg, rs, ct, ev, detail, sgid = [], [], [], [], [], 0
    for lo, hi, lab in STRATES:
        for t in range(1, S):
            dans = (nV[:, t - 1] >= lo) & (nV[:, t - 1] <= hi)
            cas_r = np.flatnonzero(dans & (T == t))
            tem_r = np.flatnonzero(dans & definition_temoin(t))
            if cas_r.size == 0 or tem_r.size == 0:
                continue
            dispo = int(tem_r.size)
            if tem_r.size > RATIO_TEMOINS * cas_r.size:
                tem_r = rng.choice(tem_r, RATIO_TEMOINS * cas_r.size, replace=False)
            if exclusion == "cible_a_t":
                # regle litterale de la section 5 : on n'ecarte que les variants de la
                # classe cible a l'instantane t. Pour un temoin dont le declencheur
                # arrive a T' > t, ce declencheur n'est PAS ecarte et compte comme
                # evenement PAR CONSTRUCTION. Conservee pour le garde-fou seulement.
                ecarte = cible[:, t]
            else:
                # regle symetrique : on ecarte, dans chaque residu, le ou les variants
                # qui constituent SON PROPRE premier pathogene, quelle qu'en soit la date.
                ecarte = declencheur
            vb = present[:, t - 1] & ~ecarte & present[:, S - 1]
            ct_t = np.bincount(res_inv[vb], minlength=R)
            ev_t = np.bincount(res_inv[vb & cible[:, S - 1]], minlength=R)
            for gr, rr in ((0, cas_r), (1, tem_r)):
                rr2 = rr[ct_t[rr] > 0]
                if rr2.size == 0:
                    continue
                sg.append(np.full(rr2.size, sgid * 2 + gr, np.int64))
                rs.append(rr2)
                ct.append(ct_t[rr2].astype(np.float64))
                ev.append(ev_t[rr2].astype(np.float64))
            detail.append({"profondeur": lab,
                           "transition": f"{ANNEES[t - 1]}->{ANNEES[t]}",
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


# --- garde-fou : le temoin large doit retrouver H1 de results/temporel.json ---
tp = json.loads((RESULTS / "temporel.json").read_text())
L0, _, nsg0, _ = monte(lambda t: (T == -1) | (T > t), cible, T, "cible_a_t")
h1_recalcule = stat(L0, nsg0)
h1_attendu = tp["pathogene"]["reclassement"]["rapport_mh"]
assert abs(h1_recalcule - h1_attendu) < 1e-9, (
    f"divergence de code : {h1_recalcule} != {h1_attendu}")
print(f"garde-fou : temoin large, regle litterale, recalcule a {h1_recalcule:.6f} "
      f"- identique a H1.")

# le meme temoin large sous la regle symetrique : de combien la regle d'exclusion
# deplace-t-elle H1 a elle seule ?
L1, _, nsg1, _ = monte(lambda t: (T == -1) | (T > t), cible, T, "declencheur")
h1_sym = stat(L1, nsg1)
print(f"           temoin large, regle symetrique     : {h1_sym:.6f}")

# --- le bras apparie sur la contrainte ---
L, detail, nsg, Reff = monte(lambda t: T > t, cible, T, "declencheur")
L_litt, _, nsg_l, _ = monte(lambda t: T > t, cible, T, "cible_a_t")
h6_litteral = stat(L_litt, nsg_l)
pt = stat(L, nsg)
A = np.bincount(L["sg"], weights=L["ev"], minlength=2 * nsg)
N = np.bincount(L["sg"], weights=L["ct"], minlength=2 * nsg)
rng = np.random.default_rng(SEED)
tir = np.empty(N_BOOT); bon = np.zeros(N_BOOT, dtype=bool)
for i in range(N_BOOT):
    w = np.bincount(rng.integers(0, Reff, Reff), minlength=Reff).astype(np.float64)
    v = stat(L, nsg, w)
    if v is not None:
        tir[i] = v; bon[i] = True
ic = [float(np.percentile(tir[bon], 2.5)), float(np.percentile(tir[bon], 97.5))]

out = {"seed": SEED, "n_bootstrap": N_BOOT, "seuils": SEUILS,
       "ratio_temoins_par_cas": RATIO_TEMOINS,
       "garde_fou_temoin_large_recalcule": h1_recalcule,
       "n_strates": nsg, "n_residus_reechantillonnes": int(Reff),
       "H6_rapport_mh": pt, "H6_ic95": ic,
       "taux_cas": float(A[0::2].sum() / N[0::2].sum()),
       "taux_temoin": float(A[1::2].sum() / N[1::2].sum()),
       "n_variants_cas": int(N[0::2].sum()), "n_variants_temoin": int(N[1::2].sum()),
       "H6_atteinte": bool(pt >= SEUILS["H6"]),
       "H7_atteinte": bool(ic[0] > SEUILS["H7"]),
       "H1_pour_comparaison": h1_attendu,
       "H1_regle_symetrique": h1_sym,
       "H6_regle_litterale_contaminee": h6_litteral, "strates": detail}
# --- bras benin, apparie sur la contrainte : POST-HOC DESCRIPTIF ---
# Il n'a pas de seuil pre-enregistre. Son role est interpretatif : chiffrer quelle part
# de H4 (rejetee) tient a la contrainte plutot qu'au temps, exactement comme le bras
# pathogene le fait pour H1.
cible_b, T_b = premiere(CL_B)
cible_courante_P = None  # bascule la classe du declencheur sur le benin
Lb, detail_b, nsgb, Reffb = monte(lambda t: T_b > t, cible_b, T_b,
                                  "declencheur")
ptb = stat(Lb, nsgb)
Ab = np.bincount(Lb["sg"], weights=Lb["ev"], minlength=2 * nsgb)
Nb = np.bincount(Lb["sg"], weights=Lb["ct"], minlength=2 * nsgb)
rngb = np.random.default_rng(SEED)
tirb = np.empty(N_BOOT); bonb = np.zeros(N_BOOT, dtype=bool)
for i in range(N_BOOT):
    w = np.bincount(rngb.integers(0, Reffb, Reffb), minlength=Reffb).astype(np.float64)
    v = stat(Lb, nsgb, w)
    if v is not None:
        tirb[i] = v; bonb[i] = True
icb = [float(np.percentile(tirb[bonb], 2.5)), float(np.percentile(tirb[bonb], 97.5))]
out["benin_post_hoc"] = {
    "statut": "post-hoc descriptif, aucun seuil pre-enregistre",
    "rapport_mh": ptb, "ic95": icb,
    "taux_cas": float(Ab[0::2].sum() / Nb[0::2].sum()),
    "taux_temoin": float(Ab[1::2].sum() / Nb[1::2].sum()),
    "n_variants_cas": int(Nb[0::2].sum()), "n_variants_temoin": int(Nb[1::2].sum()),
    "n_strates": nsgb, "n_residus_reechantillonnes": int(Reffb)}
print(f"\nbras benin apparie sur la contrainte (post-hoc) : "
      f"MH = {ptb:.4f}  IC [{icb[0]:.4f} ; {icb[1]:.4f}]")

(RESULTS / "contrainte.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
print(f"\nH6 rapport MH = {pt:.4f}  IC [{ic[0]:.4f} ; {ic[1]:.4f}]")
print(f"  taux cas {out['taux_cas']:.4%} sur {out['n_variants_cas']:,} variants")
print(f"  taux temoin {out['taux_temoin']:.4%} sur {out['n_variants_temoin']:,} variants")
print(f"  (H1, temoin large, valait {h1_attendu:.4f})")
print(f"H6 {'atteinte' if out['H6_atteinte'] else 'REJETEE'} ; "
      f"H7 {'atteinte' if out['H7_atteinte'] else 'REJETEE'}")
print("results/contrainte.json")
