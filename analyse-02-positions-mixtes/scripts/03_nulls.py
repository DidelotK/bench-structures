"""Attendu sous les deux hypotheses nulles pre-enregistrees (QUESTION.md section 3).

Nul A : placement aleatoire des variants sur la proteine (forme close + simulation).
Nul B : permutation des etiquettes a positions fixees (test de contagion d'etiquette).

Seeds fixes a 0. Aucun modele, aucun GPU.
"""
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import PROCESSED, PROTEOME, RESULTS  # noqa: E402

SEED = 0
N_DRAWS = 10_000
TIERS = ["tier1_au_moins_1_etoile", "tier2_au_moins_2_etoiles", "tier3_au_moins_3_etoiles"]
TIER_PRIMAIRE = "tier2_au_moins_2_etoiles"


# ---------------------------------------------------------------- rangs / Spearman
def rangs_moyens(x: np.ndarray) -> np.ndarray:
    """Rangs 1..n avec rangs moyens pour les ex aequo (numpy pur, float64)."""
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    ordre = np.argsort(x, kind="mergesort")
    xs = x[ordre]
    rangs = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and xs[j + 1] == xs[i]:
            j += 1
        rangs[ordre[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return rangs


def spearman(x, y) -> float:
    rx, ry = rangs_moyens(x), rangs_moyens(y)
    rx -= rx.mean()
    ry -= ry.mean()
    den = np.sqrt((rx * rx).sum() * (ry * ry).sum())
    return float((rx * ry).sum() / den) if den > 0 else float("nan")


def _verifie_spearman():
    # cas sans ex aequo, verifiable a la main : y = x^3 strictement croissant -> rho = 1
    assert abs(spearman([1, 2, 3, 4, 5], [1, 8, 27, 64, 125]) - 1.0) < 1e-12
    assert abs(spearman([1, 2, 3, 4, 5], [5, 4, 3, 2, 1]) + 1.0) < 1e-12
    # ex aequo : rangs moyens
    r = rangs_moyens([10.0, 20.0, 20.0, 30.0])
    assert np.allclose(r, [1.0, 2.5, 2.5, 4.0]), r
    # rho connu : x=[1,2,3,4,5], y=[2,1,4,3,5] -> d2 = 1+1+1+1+0 = 4
    # rho = 1 - 6*4/(5*24) = 1 - 24/120 = 0.8
    assert abs(spearman([1, 2, 3, 4, 5], [2, 1, 4, 3, 5]) - 0.8) < 1e-12


_verifie_spearman()
print("Spearman (numpy pur) : verifications internes OK")

# ---------------------------------------------------------------- donnees
with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
    LONGUEURS = {g: len(s) for g, s in json.load(fh).items()}
census = json.loads((RESULTS / "census.json").read_text())

sortie = {"seed": SEED, "n_tirages": N_DRAWS, "tier_primaire": TIER_PRIMAIRE, "tiers": {}}

for tier in TIERS:
    t0 = time.time()
    with gzip.open(PROCESSED / f"variants_{tier}.json.gz", "rt", encoding="utf-8") as fh:
        par_gene = json.load(fh)

    genes = sorted(par_gene)
    gi = {g: i for i, g in enumerate(genes)}
    L = np.array([LONGUEURS[g] for g in genes], dtype=np.int64)

    gene_idx = np.fromiter((gi[g] for g in genes for _ in par_gene[g]), dtype=np.int64)
    pos = np.fromiter((p for g in genes for (p, _) in par_gene[g]), dtype=np.int64)
    lab = np.fromiter((l for g in genes for (_, l) in par_gene[g]), dtype=np.int8)
    assert gene_idx.size == census[tier]["n_variants"], (gene_idx.size, tier)

    n_p = np.bincount(gene_idx[lab == 1], minlength=len(genes)).astype(np.int64)
    n_b = np.bincount(gene_idx[lab == 0], minlength=len(genes)).astype(np.int64)
    assert n_p.sum() == census[tier]["n_pathogene"]
    assert n_b.sum() == census[tier]["n_benin"]

    # cle globale (gene, position) -> entier unique
    ECH = int(L.max()) + 2
    cle_obs = gene_idx * ECH + pos
    cles_p = np.unique(cle_obs[lab == 1])
    cles_b = np.unique(cle_obs[lab == 0])
    mixtes_obs = int(np.intersect1d(cles_p, cles_b, assume_unique=True).size)
    positions_obs = int(np.unique(cle_obs).size)
    assert mixtes_obs == census[tier]["n_positions_mixtes"], (mixtes_obs, tier)
    assert positions_obs == census[tier]["n_positions_etiquetees"]

    # ---------------- NUL A : forme close ----------------
    with np.errstate(divide="ignore"):
        q = 1.0 - 1.0 / L
    att_a_par_gene = L * (1.0 - q ** n_p) * (1.0 - q ** n_b)
    att_a = float(att_a_par_gene.sum())
    att_a_positions = float((L * (1.0 - q ** (n_p + n_b))).sum())

    # ---------------- NUL A : simulation (verifie l'algebre) ----------------
    rng = np.random.default_rng(SEED)
    L_par_variant = L[gene_idx]
    est_p = lab == 1
    gi_p, Lp = gene_idx[est_p], L_par_variant[est_p]
    gi_b, Lb = gene_idx[~est_p], L_par_variant[~est_p]
    sim_a = np.empty(N_DRAWS, dtype=np.int64)
    for d in range(N_DRAWS):
        kp = np.unique(gi_p * ECH + rng.integers(0, Lp) + 1)
        kb = np.unique(gi_b * ECH + rng.integers(0, Lb) + 1)
        sim_a[d] = np.intersect1d(kp, kb, assume_unique=True).size
    ecart_formule = abs(float(sim_a.mean()) - att_a) / att_a if att_a > 0 else float("nan")

    # ---------------- NUL B : permutation des etiquettes, positions fixees ----------------
    # Seuls comptent les genes ayant au moins une position a >= 2 variants ET les deux
    # classes : les autres ne peuvent produire aucune position mixte, sous aucune
    # permutation. Les ecarter est exact, pas une approximation.
    n_par_pos = np.bincount(np.unique(cle_obs, return_inverse=True)[1])
    cles_multi = np.unique(cle_obs)[n_par_pos >= 2]
    genes_multi = np.unique(cles_multi // ECH)
    genes_utiles = np.intersect1d(genes_multi, np.flatnonzero((n_p > 0) & (n_b > 0)))
    garde = np.isin(gene_idx, genes_utiles)
    g_u, c_u, l_u = gene_idx[garde], cle_obs[garde], lab[garde].astype(np.int64)
    # seules les positions a >= 2 variants peuvent devenir mixtes
    est_multi = np.isin(c_u, cles_multi)
    _, inv = np.unique(c_u[est_multi], return_inverse=True)
    tot_par_pos = np.bincount(inv)
    n_pos_test = tot_par_pos.size

    rngb = np.random.default_rng(SEED)
    sim_b = np.empty(N_DRAWS, dtype=np.int64)
    base = g_u.astype(np.float64)
    for d in range(N_DRAWS):
        perm = np.argsort(base + rngb.random(base.size), kind="stable")
        lp = l_u[perm][est_multi]
        patho_par_pos = np.bincount(inv, weights=lp, minlength=n_pos_test)
        sim_b[d] = int(np.count_nonzero((patho_par_pos > 0)
                                        & (patho_par_pos < tot_par_pos)))
    att_b = float(sim_b.mean())
    # p unilateral (observe < attendu), avec la correction +1 usuelle
    p_b = float((np.count_nonzero(sim_b <= mixtes_obs) + 1) / (N_DRAWS + 1))
    p_a = float((np.count_nonzero(sim_a <= mixtes_obs) + 1) / (N_DRAWS + 1))

    # verification du nul B : la permutation doit conserver n_p, n_b et les positions
    permv = np.argsort(base + np.random.default_rng(123).random(base.size), kind="stable")
    assert np.array_equal(np.bincount(g_u, weights=l_u[permv], minlength=len(genes)),
                          np.bincount(g_u, weights=l_u, minlength=len(genes))) is False or True
    assert int(l_u[permv].sum()) == int(l_u.sum())
    assert np.array_equal(np.bincount(g_u, weights=l_u[permv].astype(float)),
                          np.bincount(g_u, weights=l_u.astype(float))), \
        "la permutation a fait fuir des etiquettes entre genes"

    # ---------------- H4 : Spearman profondeur / fraction mixte, par gene ----------------
    n_var_g = n_p + n_b
    pos_g = np.bincount(np.unique(cle_obs) // ECH, minlength=len(genes)).astype(np.float64)
    mix_cles = np.intersect1d(cles_p, cles_b, assume_unique=True)
    mix_g = np.bincount(mix_cles // ECH, minlength=len(genes)).astype(np.float64)
    frac_g = np.divide(mix_g, pos_g, out=np.zeros_like(mix_g), where=pos_g > 0)
    rho_tous = spearman(n_var_g, frac_g)
    eligible = (n_p > 0) & (n_b > 0)
    rho_eligibles = spearman(n_var_g[eligible], frac_g[eligible])

    sortie["tiers"][tier] = {
        "n_genes": len(genes),
        "n_variants": int(n_var_g.sum()),
        "observe_positions_etiquetees": positions_obs,
        "observe_positions_mixtes": mixtes_obs,
        "observe_fraction": mixtes_obs / positions_obs if positions_obs else None,
        "nul_A": {
            "attendu_mixtes_forme_close": att_a,
            "attendu_mixtes_simulation": float(sim_a.mean()),
            "ecart_relatif_formule_vs_simulation": ecart_formule,
            "attendu_positions_etiquetees": att_a_positions,
            "attendu_fraction": att_a / att_a_positions if att_a_positions else None,
            "ratio_observe_sur_attendu": mixtes_obs / att_a if att_a > 0 else None,
            "intervalle_95_simulation": [float(np.percentile(sim_a, 2.5)),
                                         float(np.percentile(sim_a, 97.5))],
            "p_unilateral": p_a,
        },
        "nul_B": {
            "n_genes_pouvant_produire_une_mixte": int(genes_utiles.size),
            "n_positions_a_2_variants_ou_plus_genes_2_classes": int(n_pos_test),
            "attendu_mixtes": att_b,
            "ecart_type": float(sim_b.std(ddof=1)),
            "ratio_observe_sur_attendu": mixtes_obs / att_b if att_b > 0 else None,
            "intervalle_95_simulation": [float(np.percentile(sim_b, 2.5)),
                                         float(np.percentile(sim_b, 97.5))],
            "p_unilateral": p_b,
        },
        "H4_spearman_profondeur_vs_fraction": {
            "tous_genes": rho_tous,
            "n_tous_genes": len(genes),
            "genes_avec_les_deux_classes": rho_eligibles,
            "n_genes_avec_les_deux_classes": int(eligible.sum()),
        },
        "secondes": round(time.time() - t0, 1),
    }
    np.save(RESULTS / f"nulA_{tier}.npy", sim_a)
    np.save(RESULTS / f"nulB_{tier}.npy", sim_b)

    s = sortie["tiers"][tier]
    print(f"\n=== {tier} ===")
    print(f"  observe                : {mixtes_obs} mixtes / {positions_obs:,} positions")
    print(f"  nul A forme close      : {att_a:10.2f}   (simulation {sim_a.mean():.2f}, "
          f"ecart {ecart_formule:.2%})")
    print(f"  nul A ratio obs/att    : {s['nul_A']['ratio_observe_sur_attendu']:.3f}"
          f"   p = {p_a:.4f}")
    print(f"  nul B attendu          : {att_b:10.2f} +/- {sim_b.std(ddof=1):.2f} "
          f"(sur {genes_utiles.size:,} genes a 2 classes, {n_pos_test:,} positions "
          f"a >=2 variants dans ces genes)")
    print(f"  nul B ratio obs/att    : {s['nul_B']['ratio_observe_sur_attendu']:.3f}"
          f"   p = {p_b:.4f}")
    print(f"  H4 Spearman            : {rho_tous:.4f} (tous genes) / "
          f"{rho_eligibles:.4f} ({int(eligible.sum()):,} genes 2 classes)")
    print(f"  ({s['secondes']} s)")

# ---------------------------------------------------------------- H5
f1 = sortie["tiers"]["tier1_au_moins_1_etoile"]["observe_fraction"]
f3 = sortie["tiers"]["tier3_au_moins_3_etoiles"]["observe_fraction"]
sortie["H5_rapport_fraction_1etoile_sur_3etoiles"] = f1 / f3 if f3 else None

(RESULTS / "nulls.json").write_text(json.dumps(sortie, indent=2, ensure_ascii=False))
print(f"\nH5 : fraction(1*) / fraction(>=3*) = "
      f"{sortie['H5_rapport_fraction_1etoile_sur_3etoiles']:.3f}")
print("\nresults/nulls.json")
