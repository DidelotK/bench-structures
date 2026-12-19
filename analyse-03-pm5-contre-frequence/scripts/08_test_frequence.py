"""H8, H9, H10 : les VUS des residus porteurs d'un pathogene sont-ils plus rares ?

Perimetre fige en QUESTION.md section 9 : VUS_incertain seuls, >= 1 etoile, positions a
>= 2 variants annotes, strates de profondeur 2 / 3 / 4 / 5-6 / 7+, statistique calculee
DANS la strate puis mise en commun.

Absence et rarete ne sont jamais melangees : H8 et H9 ne portent que sur les variants
ayant une frequence rapportee, et le taux d'absence est rapporte a part.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import PROCESSED, RESULTS  # noqa: E402

SEED, N_BOOT = 0, 10_000
SEUIL_H8, SEUIL_H9, SEUIL_H10 = 0.60, 0.50, 0.10
CL = {c: i for i, c in enumerate(
    ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"])}
STRATES = [(2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 6, "5-6"), (7, 10**9, "7+")]

d = np.load(PROCESSED / "variants03.npz")
f = np.load(PROCESSED / "frequences.npz")
gene, pos, st, cl = (d["gene"].astype(np.int64), d["pos"].astype(np.int64),
                     d["etoiles"], d["classe"].astype(np.int64))
af = f["af_max"]
assert np.array_equal(f["variation_id"], d["variation_id"])

cle = gene * (int(pos.max()) + 2) + pos
_, inv, nb = np.unique(cle, return_inverse=True, return_counts=True)
n_P_pos = np.bincount(inv[cl == CL["P"]], minlength=nb.size)

m = (st >= 1) & (cl == CL["VUS_incertain"]) & (nb[inv] >= 2)
idx = np.flatnonzero(m)
groupeA = n_P_pos[inv[idx]] >= 1          # un pathogene a la meme position
prof = nb[inv[idx]]
afv = af[idx]
a_freq = np.isfinite(afv)

res = {"seed": SEED, "n_bootstrap": N_BOOT,
       "seuils": {"H8": SEUIL_H8, "H9": SEUIL_H9, "H10": SEUIL_H10},
       "n_vus_testables": int(idx.size),
       "n_groupe_A": int(groupeA.sum()), "n_groupe_B": int((~groupeA).sum())}

# ---------- H10 : couverture, et absence rapportee a part ----------
res["H10_part_avec_frequence"] = float(a_freq.mean())
res["H10_atteinte"] = bool(a_freq.mean() >= SEUIL_H10)
res["part_sans_frequence_donc_non_testee"] = float(1.0 - a_freq.mean())
res["absence"] = {
    "part_sans_frequence_groupe_A": float((~a_freq[groupeA]).mean()),
    "part_sans_frequence_groupe_B": float((~a_freq[~groupeA]).mean()),
    "lecture": "descriptif ; une absence peut venir d'un defaut de couverture de "
               "sequencage et n'est jamais utilisee comme preuve de rarete",
}
print(f"VUS testables : {idx.size:,}  (A {groupeA.sum():,} / B {(~groupeA).sum():,})")
print(f"H10 couverture : {a_freq.mean():.2%}  -> "
      f"{'ATTEINTE' if res['H10_atteinte'] else 'NON ATTEINTE'} (seuil {SEUIL_H10:.0%})")
print(f"  sans frequence : A {res['absence']['part_sans_frequence_groupe_A']:.2%}  "
      f"B {res['absence']['part_sans_frequence_groupe_B']:.2%}")
if not res["H10_atteinte"]:
    (RESULTS / "test_frequence.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False))
    sys.exit("Source declaree insuffisante : aucun verdict H8/H9 rendu.")

# ---------- preparation par strate ----------
ok = a_freq
strates = []
exclues = []
for lo, hi, lab in STRATES:
    s = ok & (prof >= lo) & (prof <= hi)
    v, A = afv[s], groupeA[s]
    if s.sum() < 2 or A.sum() == 0 or (~A).sum() == 0:
        exclues.append({
            "profondeur": lab, "n_avec_frequence": int(s.sum()),
            "n_A": int(A.sum()), "n_B": int((~A).sum()),
            "raison": "aucun variant du groupe A n'y porte de frequence"
                      if A.sum() == 0 else
                      ("aucun variant du groupe B" if (~A).sum() == 0
                       else "moins de deux variants")})
        continue
    ordre = np.argsort(v, kind="stable")
    vs, As = v[ordre], A[ordre]
    # groupes de valeurs egales, pour traiter les ex aequo
    bord = np.empty(vs.size, dtype=bool)
    bord[0] = True
    np.not_equal(vs[1:], vs[:-1], out=bord[1:])
    gid = np.cumsum(bord) - 1
    strates.append({"lab": lab, "idx": np.flatnonzero(s)[ordre], "A": As, "v": vs,
                    "gid": gid, "ng": int(gid[-1]) + 1,
                    "nA": int(A.sum()), "nB": int((~A).sum())})


def stat(poids_tries):
    """P(A plus rare que B) stratifiee, et rapport des medianes, pour un jeu de poids."""
    num = den = 0.0
    rapports, poids_strate = [], []
    for s in strates:
        w = poids_tries[s["lab"]]
        wA, wB = w * s["A"], w * (~s["A"])
        WA, WB = wA.sum(), wB.sum()
        if WA <= 0 or WB <= 0:
            continue
        egal = np.bincount(s["gid"], weights=wB, minlength=s["ng"])
        cum = np.cumsum(egal)
        au_dessus = WB - cum                       # poids B strictement superieurs
        contrib = au_dessus[s["gid"]] + 0.5 * egal[s["gid"]]
        num += float(wA @ contrib)
        den += float(WA * WB)
        mA, mB = mediane_ponderee(s["v"], wA), mediane_ponderee(s["v"], wB)
        if mA is not None and mB:
            rapports.append(np.log(mA / mB))
            poids_strate.append(WA + WB)
    p = num / den if den else None
    r = float(np.exp(np.average(rapports, weights=poids_strate))) if rapports else None
    return p, r


def mediane_ponderee(v_tries, w):
    tot = w.sum()
    if tot <= 0:
        return None
    c = np.cumsum(w)
    return float(v_tries[np.searchsorted(c, tot / 2.0)])


# Resolution des cohortes : les frequences rapportees s'accumulent sur peu de valeurs
# distinctes, ce qui produit beaucoup d'ex aequo. H8 les traite explicitement (poids 0,5),
# une mediane non : d'ou l'interet de comparer les deux statistiques.
res["ex_aequo"] = []
for s in strates:
    n_tot = s["v"].size
    res["ex_aequo"].append({
        "profondeur": s["lab"], "n": int(n_tot),
        "n_valeurs_distinctes": int(s["ng"]),
        "part_dans_une_valeur_repetee": float(
            1.0 - np.bincount(s["gid"], minlength=s["ng"]).__eq__(1).sum() / n_tot),
        "valeur_la_plus_frequente": float(
            s["v"][np.argmax(np.bincount(s["gid"], minlength=s["ng"]))[()] == s["gid"]][0])
        if s["ng"] else None,
        "part_a_la_valeur_la_plus_frequente": float(
            np.bincount(s["gid"], minlength=s["ng"]).max() / n_tot),
    })

un = {s["lab"]: np.ones(s["A"].size) for s in strates}
h8, h9 = stat(un)
res["H8_proba_A_plus_rare"] = h8
res["H9_rapport_medianes"] = h9
res["strates_exclues"] = exclues
res["n_avec_frequence_dans_strates_retenues"] = int(
    sum(s["nA"] + s["nB"] for s in strates))
res["n_avec_frequence_total"] = int(ok.sum())
res["par_strate"] = []
for s in strates:
    w = np.ones(s["A"].size)
    wA, wB = w * s["A"], w * (~s["A"])
    res["par_strate"].append({
        "profondeur": s["lab"], "n_A": s["nA"], "n_B": s["nB"],
        "mediane_A": mediane_ponderee(s["v"], wA),
        "mediane_B": mediane_ponderee(s["v"], wB)})

# ---------- bootstrap groupe par position ----------
rng = np.random.default_rng(SEED)
clusters = {s["lab"]: np.unique(inv[idx[s["idx"]]], return_inverse=True)[1]
            for s in strates}
K = {k: int(c.max()) + 1 for k, c in clusters.items()}
b8, b9 = np.empty(N_BOOT), np.empty(N_BOOT)
ok8 = np.zeros(N_BOOT, dtype=bool); ok9 = np.zeros(N_BOOT, dtype=bool)
for i in range(N_BOOT):
    w = {k: rng.multinomial(K[k], np.full(K[k], 1.0 / K[k])).astype(np.float64)[c]
         for k, c in clusters.items()}
    p, r = stat(w)
    if p is not None:
        b8[i] = p; ok8[i] = True
    if r is not None:
        b9[i] = r; ok9[i] = True
res["H8_ic95"] = [float(np.percentile(b8[ok8], 2.5)),
                  float(np.percentile(b8[ok8], 97.5))]
res["H9_ic95"] = [float(np.percentile(b9[ok9], 2.5)),
                  float(np.percentile(b9[ok9], 97.5))]
res["H8_atteinte"] = bool(h8 >= SEUIL_H8)
res["H9_atteinte"] = bool(h9 <= SEUIL_H9)

print(f"\nH8 P(A plus rare que B) = {h8:.4f}  IC {res['H8_ic95']}  "
      f"seuil >= {SEUIL_H8} -> {'ATTEINTE' if res['H8_atteinte'] else 'REJETEE'}")
print(f"H9 rapport des medianes = {h9:.4f}  IC {res['H9_ic95']}  "
      f"seuil <= {SEUIL_H9} -> {'ATTEINTE' if res['H9_atteinte'] else 'REJETEE'}")
print("\nEx aequo (resolution des cohortes) :")
for e in res["ex_aequo"]:
    print(f"  {e['profondeur']:>4s} : {e['n_valeurs_distinctes']:,} valeurs "
          f"distinctes pour {e['n']:,} variants ; "
          f"{e['part_a_la_valeur_la_plus_frequente']:.1%} a la seule valeur "
          f"{e['valeur_la_plus_frequente']:.0e}")
print("\nPar strate de profondeur :")
for s in res["par_strate"]:
    print(f"  {s['profondeur']:>4s} : A n={s['n_A']:>6,} med={s['mediane_A']:.6g}   "
          f"B n={s['n_B']:>7,} med={s['mediane_B']:.6g}")
(RESULTS / "test_frequence.json").write_text(json.dumps(res, indent=2, ensure_ascii=False))
for e in exclues:
    print(f"  strate {e['profondeur']:>4s} ECARTEE : {e['raison']} "
          f"(A {e['n_A']}, B {e['n_B']})")
print(f"  variants a frequence retenus : "
      f"{res['n_avec_frequence_dans_strates_retenues']:,} sur "
      f"{res['n_avec_frequence_total']:,}")
print("\nresults/test_frequence.json")
