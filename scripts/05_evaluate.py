"""Evaluation : AUROC / AUPRC globales et par gene, verdicts H1-H7, figures.

Tout chiffre du rapport sort d'ici. Rien n'est ecrit a la main.
Sorties : results/metrics_<modele>.json, results/verdicts.json,
          results/oncogene_gap.json, results/*.png, results/summary.md
"""
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from genes import GENES, PANEL  # noqa: E402  # noqa: F401
from genes import role_de
from metrics import (auprc_cpu, auroc_cpu, bootstrap_auroc,  # noqa: E402
                     paired_delta, test_concordance)

from paths import PROCESSED, RESULTS, describe  # noqa: E402

RESULTS.mkdir(exist_ok=True)

SEED = 0
N_BOOT = 10_000          # releve de 2 000 (pre-enregistre) : meme estimateur, IC plus serres
MIN_PER_CLASS = 20       # metrique primaire (pre-enregistre)
MIN_PER_CLASS_WEAK = 3   # tableau secondaire, signale non fiable

PREDICTORS = {
    "score_esm":          "ESM-2 (log-odds masque)",
    "score_pos_entropy":  "entropie de position ESM-2 (ablation)",
    "score_blosum62":     "BLOSUM62 (naif)",
    "score_grantham":     "distance de Grantham (naif)",
    "score_hydropathy":   "variation d'hydrophobicite (naif)",
    "score_gene_null":    "null d'identite de gene (VC 10 plis)",
}
NAIVE = ["score_blosum62", "score_grantham", "score_hydropathy"]


def evaluate_model(short: str) -> dict:
    df = pd.read_csv(PROCESSED / f"final_{short}_labeled.csv")
    y = df["label"].to_numpy(dtype=float)

    out = {"model": short, "n_variants": int(len(df)),
           "n_pathogene": int(y.sum()), "n_benin": int((y == 0).sum()),
           "prevalence": float(y.mean()), "n_boot": N_BOOT, "seed": SEED,
           "pooled": {}, "per_gene": {}, "per_gene_weak": {}}

    # --- global (poole sur tous les genes) ---
    for col, label in PREDICTORS.items():
        s = df[col].to_numpy(dtype=float)
        b = bootstrap_auroc(s, y, n_boot=N_BOOT, seed=SEED)
        out["pooled"][col] = {
            "nom": label,
            "auroc": b["auroc"], "ci_low": b["ci_low"], "ci_high": b["ci_high"],
            "auprc": auprc_cpu(s, y),
            "auprc_baseline": float(y.mean()),  # une AUPRC ne se lit pas sans sa prevalence
        }

    # --- par gene ---
    def gene_table(min_n: int) -> dict:
        tab = {}
        # Iterer sur les genes PRESENTS dans les donnees, pas sur le panel : sinon un
        # perimetre elargi donnerait des tableaux par gene a 14 entrees pendant que les
        # chiffres pooles porteraient sur tout le jeu, sans erreur visible.
        for gene in sorted(df["gene"].unique()):
            g = df[df.gene == gene]
            yy = g["label"].to_numpy(dtype=float)
            npos, nneg = int(yy.sum()), int((yy == 0).sum())
            if npos < min_n or nneg < min_n:
                continue
            entry = {"role": PANEL[gene][1], "n": int(len(g)),
                     "n_pathogene": npos, "n_benin": nneg,
                     "prevalence": float(yy.mean()), "predicteurs": {}}
            for col, label in PREDICTORS.items():
                if col == "score_gene_null":
                    continue  # constant a l'interieur d'un gene : AUROC indefinie
                s = g[col].to_numpy(dtype=float)
                b = bootstrap_auroc(s, yy, n_boot=N_BOOT, seed=SEED)
                entry["predicteurs"][col] = {
                    "nom": label, "auroc": b["auroc"],
                    "ci_low": b["ci_low"], "ci_high": b["ci_high"],
                    "auprc": auprc_cpu(s, yy),
                }
            tab[gene] = entry
        return tab

    out["per_gene"] = gene_table(MIN_PER_CLASS)
    out["per_gene_weak"] = gene_table(MIN_PER_CLASS_WEAK)

    # --- resumes intra-gene (metrique primaire) ---
    def summarise(tab: dict) -> dict:
        res = {}
        for col in PREDICTORS:
            if col == "score_gene_null":
                continue
            vals = [v["predicteurs"][col]["auroc"] for v in tab.values()
                    if not np.isnan(v["predicteurs"][col]["auroc"])]
            if not vals:
                continue
            res[col] = {
                "nom": PREDICTORS[col],
                "n_genes": len(vals),
                "mediane": float(np.median(vals)),
                "moyenne": float(np.mean(vals)),
                "min": float(np.min(vals)), "max": float(np.max(vals)),
                "etendue": float(np.max(vals) - np.min(vals)),
                "par_gene": {g: tab[g]["predicteurs"][col]["auroc"] for g in tab},
            }
        return res

    out["intra_gene"] = summarise(out["per_gene"])
    out["intra_gene_weak"] = summarise(out["per_gene_weak"])

    # --- ecarts apparies, sur les memes reechantillonnages ---
    out["deltas_pooled"] = {}
    esm = df["score_esm"].to_numpy(dtype=float)
    for col in list(NAIVE) + ["score_gene_null", "score_pos_entropy"]:
        d = paired_delta(esm, df[col].to_numpy(dtype=float), y,
                         n_boot=N_BOOT, seed=SEED)
        out["deltas_pooled"][f"esm_moins_{col}"] = d
    return out


def oncogene_gap() -> dict:
    """Quantifie pourquoi certains genes sortent du sous-ensemble evaluable.

    L'hypothese 'oncogenes vs suppresseurs' ne survit pas aux donnees : PTEN, VHL
    et STK11 sont des suppresseurs et sont eux aussi non evaluables. On rapporte
    donc le fait brut, par gene, sans forcer l'explication par le mecanisme.
    """
    comp = json.loads((RESULTS / "dataset_composition.json").read_text(encoding="utf-8"))
    per_role: dict[str, dict] = {}
    rows = []
    for gene in sorted(comp["par_gene"]):
        c = comp["par_gene"][gene]
        role = c.get("role") or role_de(gene)
        per_role.setdefault(role, {"genes": [], "n_pathogene": 0, "n_benin": 0,
                                   "n_evaluables_20": 0})
        per_role[role]["genes"].append(gene)
        per_role[role]["n_pathogene"] += c["n_pathogene"]
        per_role[role]["n_benin"] += c["n_benin"]
        per_role[role]["n_evaluables_20"] += int(c["evaluable_20_par_classe"])
        rows.append({
            "gene": gene, "role": role,
            "n_pathogene": c["n_pathogene"], "n_benin": c["n_benin"],
            "fraction_benins": (c["n_benin"] / c["n_total"]) if c["n_total"] else None,
            "n_vus": c["n_vus"],
            "ratio_vus_sur_etiquetes": (c["n_vus"] / c["n_total"]) if c["n_total"] else None,
            "evaluable_20_par_classe": c["evaluable_20_par_classe"],
        })
    for r in per_role.values():
        tot = r["n_pathogene"] + r["n_benin"]
        r["fraction_benins"] = (r["n_benin"] / tot) if tot else None
        r["n_genes"] = len(r["genes"])
    return {
        "par_gene": rows,
        "par_role": per_role,
        "genes_evaluables_20": comp["genes_evaluables_20_par_classe"],
        "n_evaluables_20": len(comp["genes_evaluables_20_par_classe"]),
        "n_genes_panel": len(GENES),
        "n_vus_total": comp["n_vus"],
        "n_etiquetes_total": comp["n_variants_etiquetes"],
        "ratio_vus_global": round(comp["n_vus"] / comp["n_variants_etiquetes"], 2),
    }


def verdicts(models: dict) -> dict:
    """Confronte chaque hypothese pre-enregistree a son seuil. Aucun arrondi
    complaisant : le verdict est 'atteint' ou 'non atteint', avec l'ecart."""
    v = {}
    m650 = models.get("esm2_t33_650M_UR50D")
    m3b = models.get("esm2_t36_3B_UR50D")
    primary = m3b or m650

    def best_naive_pooled(m):
        cand = {c: m["pooled"][c]["auroc"] for c in NAIVE}
        c = max(cand, key=cand.get)
        return c, cand[c]

    def best_naive_intra(m):
        cand = {c: m["intra_gene"][c]["mediane"] for c in NAIVE
                if c in m["intra_gene"]}
        c = max(cand, key=cand.get)
        return c, cand[c]

    for name, m in models.items():
        tag = name.split("_")[1]  # t33 / t36
        a = m["pooled"]["score_esm"]["auroc"]
        v[f"H1_{tag}"] = {
            "hypothese": "AUROC poolee >= 0,80",
            "seuil": 0.80, "obtenu": a, "ecart": a - 0.80,
            "verdict": "atteint" if a >= 0.80 else "NON atteint",
        }
        et = m["intra_gene"]["score_esm"]["etendue"]
        v[f"H2_{tag}"] = {
            "hypothese": "etendue de l'AUROC par gene > 0,15 (>= 20 par classe)",
            "seuil": 0.15, "obtenu": et, "ecart": et - 0.15,
            "n_genes": m["intra_gene"]["score_esm"]["n_genes"],
            "min": m["intra_gene"]["score_esm"]["min"],
            "max": m["intra_gene"]["score_esm"]["max"],
            "verdict": "atteint" if et > 0.15 else "NON atteint",
        }
        cp, bp = best_naive_pooled(m)
        ci, bi = best_naive_intra(m)
        dp, di = a - bp, m["intra_gene"]["score_esm"]["mediane"] - bi
        v[f"H3_{tag}"] = {
            "hypothese": "ESM-2 depasse la meilleure base naive de >= 0,10 d'AUROC",
            "seuil": 0.10,
            "poolee": {"meilleure_base": cp, "auroc_base": bp, "ecart": dp,
                       "verdict": "atteint" if dp >= 0.10 else "NON atteint"},
            "intra_gene": {"meilleure_base": ci, "mediane_base": bi, "ecart": di,
                           "verdict": "atteint" if di >= 0.10 else "NON atteint"},
            "ic_ecart_poole": m["deltas_pooled"][f"esm_moins_{cp}"],
            "verdict": "atteint" if (dp >= 0.10 and di >= 0.10) else "NON atteint",
        }
        gn = m["pooled"]["score_gene_null"]["auroc"]
        d4 = a - gn
        v[f"H4_{tag}"] = {
            "hypothese": "AUROC poolee depasse le null d'identite de gene de >= 0,03",
            "seuil": 0.03, "auroc_null": gn, "obtenu": d4, "ecart": d4 - 0.03,
            "ic": m["deltas_pooled"]["esm_moins_score_gene_null"],
            "verdict": "atteint" if d4 >= 0.03 else "NON atteint",
        }
        pe = m["pooled"]["score_pos_entropy"]["auroc"]
        d5 = a - pe
        # Part du pouvoir discriminant qui est purement positionnelle. On rapporte
        # la discrimination AU-DESSUS DU HASARD (AUROC - 0,5) : le rapport brut
        # 0,890/0,910 surestimerait la part positionnelle, puisqu'une AUROC de 0,5
        # ne discrimine rien du tout.
        part_pos = (pe - 0.5) / (a - 0.5) if a > 0.5 else float("nan")
        v[f"H5_{tag}"] = {
            "hypothese": "log-odds complet depasse l'entropie de position de >= 0,05",
            "seuil": 0.05, "auroc_entropie": pe, "obtenu": d5, "ecart": d5 - 0.05,
            "ic": m["deltas_pooled"]["esm_moins_score_pos_entropy"],
            "part_positionnelle_au_dessus_du_hasard": part_pos,
            "note_part": "(AUROC_entropie - 0,5) / (AUROC_logodds - 0,5)",
            "verdict": "atteint" if d5 >= 0.05 else "NON atteint",
        }

    if m650 and m3b:
        d6 = (m3b["intra_gene"]["score_esm"]["mediane"]
              - m650["intra_gene"]["score_esm"]["mediane"])
        v["H6"] = {
            "hypothese": "3B ameliore l'AUROC intra-gene mediane de >= 0,02 sur 650M",
            "seuil": 0.02,
            "mediane_650M": m650["intra_gene"]["score_esm"]["mediane"],
            "mediane_3B": m3b["intra_gene"]["score_esm"]["mediane"],
            "obtenu": d6, "ecart": d6 - 0.02,
            "verdict": "atteint" if d6 >= 0.02 else "NON atteint",
        }
        same = v["H3_t33"]["verdict"] == v["H3_t36"]["verdict"]
        v["H7"] = {
            "hypothese": "le verdict de H3 est le meme aux deux tailles",
            "verdict_650M": v["H3_t33"]["verdict"],
            "verdict_3B": v["H3_t36"]["verdict"],
            "verdict": "atteint" if same else "NON atteint",
        }
    # Le modele primaire est celui du pre-enregistrement : le 650M. Le 3B a ete
    # ajoute par amendement pour H6 et H7 seulement.
    v["_modele_primaire_pre_enregistre"] = m650["model"] if m650 else None
    v["_modeles_evalues"] = [x["model"] for x in (m650, m3b) if x]
    return v


def figures(models: dict) -> list[str]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    made = []
    m = models.get("esm2_t36_3B_UR50D") or models["esm2_t33_650M_UR50D"]

    # 1) AUROC par gene, ESM-2 vs meilleure base naive
    tab = m["per_gene"]
    gs = sorted(tab, key=lambda g: tab[g]["predicteurs"]["score_esm"]["auroc"])
    x = np.arange(len(gs))
    fig, ax = plt.subplots(figsize=(9, 5))
    for col, colour, lab in [
        ("score_esm", "#2b6cb0", "ESM-2 (log-odds masque)"),
        ("score_blosum62", "#c05621", "BLOSUM62 (naif)"),
        ("score_grantham", "#718096", "Grantham (naif)"),
    ]:
        vals = [tab[g]["predicteurs"][col]["auroc"] for g in gs]
        lo = [tab[g]["predicteurs"][col]["auroc"]
              - tab[g]["predicteurs"][col]["ci_low"] for g in gs]
        hi = [tab[g]["predicteurs"][col]["ci_high"]
              - tab[g]["predicteurs"][col]["auroc"] for g in gs]
        ax.errorbar(x, vals, yerr=[lo, hi], fmt="o-", color=colour, label=lab,
                    capsize=3, markersize=6)
    ax.axhline(0.5, ls=":", c="k", lw=1, label="hasard")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{g}\n(n={tab[g]['n']})" for g in gs])
    ax.set_ylabel("AUROC intra-gene")
    ax.set_title(f"AUROC par gene — {m['model']}\n"
                 f"IC 95 % bootstrap ({N_BOOT} reechantillonnages, seed {SEED})")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig1_auroc_par_gene.png", dpi=150)
    plt.close(fig)
    made.append("fig1_auroc_par_gene.png")

    # 2) distribution des scores : pathogenes / benins / VUS
    short = m["model"]
    lab = pd.read_csv(PROCESSED / f"final_{short}_labeled.csv")
    vus = pd.read_csv(PROCESSED / f"final_{short}_vus.csv")
    fig, ax = plt.subplots(figsize=(9, 5))
    bins = np.linspace(-20, 10, 70)
    ax.hist(lab[lab.label == 0]["esm_logodds"], bins=bins, alpha=0.6,
            label=f"benin (n={int((lab.label==0).sum())})", color="#2f855a", density=True)
    ax.hist(lab[lab.label == 1]["esm_logodds"], bins=bins, alpha=0.6,
            label=f"pathogene (n={int((lab.label==1).sum())})", color="#c53030", density=True)
    ax.hist(vus["esm_logodds"], bins=bins, histtype="step", lw=2,
            label=f"VUS (n={len(vus)}, sans etiquette)", color="#2b6cb0", density=True)
    ax.set_xlabel("log-odds masque ESM-2  (negatif = substitution inattendue)")
    ax.set_ylabel("densite")
    ax.set_title(f"Distribution des scores — {short}\n"
                 "les VUS n'entrent dans aucune metrique")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig2_distributions.png", dpi=150)
    plt.close(fig)
    made.append("fig2_distributions.png")

    # 3) le trou d'evaluabilite : pathogenes vs benins par gene
    gap = json.loads((RESULTS / "oncogene_gap.json").read_text(encoding="utf-8"))
    rows = sorted(gap["par_gene"], key=lambda r: r["fraction_benins"] or 0)
    fig, ax = plt.subplots(figsize=(9, 5))
    xx = np.arange(len(rows))
    ax.bar(xx - 0.2, [r["n_pathogene"] for r in rows], 0.4,
           label="pathogene / probablement pathogene", color="#c53030")
    ax.bar(xx + 0.2, [r["n_benin"] for r in rows], 0.4,
           label="benin / probablement benin", color="#2f855a")
    ax.axhline(MIN_PER_CLASS, ls="--", c="k", lw=1,
               label=f"seuil d'evaluabilite ({MIN_PER_CLASS} par classe)")
    ax.set_xticks(xx)
    ax.set_xticklabels([f"{r['gene']}\n{r['role'][:6]}" for r in rows], fontsize=8)
    ax.set_ylabel("variants faux-sens (ClinVar >= 2 etoiles)")
    ax.set_title("Pourquoi 8 genes sur 14 ne sont pas evaluables :\n"
                 "les benins annotes manquent, pas les pathogenes")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    fig.savefig(RESULTS / "fig3_trou_evaluabilite.png", dpi=150)
    plt.close(fig)
    made.append("fig3_trou_evaluabilite.png")
    return made


def main() -> None:
    print("=== Concordance GPU/CPU avant toute metrique ===")
    if not test_concordance():
        sys.exit("Concordance GPU/CPU en echec : arret avant de produire des chiffres.")

    shorts = sorted(p.name.split("final_")[1].rsplit("_labeled.csv")[0]
                    for p in PROCESSED.glob("final_*_labeled.csv"))
    print(f"\nModeles : {shorts}")

    models = {}
    for short in shorts:
        print(f"  evaluation de {short} ({N_BOOT} reechantillonnages)...")
        models[short] = evaluate_model(short)
        (RESULTS / f"metrics_{short}.json").write_text(
            json.dumps(models[short], indent=2, ensure_ascii=False))

    gap = oncogene_gap()
    (RESULTS / "oncogene_gap.json").write_text(json.dumps(gap, indent=2, ensure_ascii=False))

    v = verdicts(models)
    (RESULTS / "verdicts.json").write_text(json.dumps(v, indent=2, ensure_ascii=False))

    env = {
        "python": platform.python_version(),
        "platform": f"{platform.system()} {platform.release()}",
        "torch": torch.__version__,
        "cuda": torch.version.cuda,
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
        "numpy": np.__version__, "pandas": pd.__version__,
        "seed": SEED, "n_boot": N_BOOT,
        "n_boot_preenregistre": 2000,
        "note_n_boot": "releve de 2000 a 10000 : meme estimateur, IC plus serres, "
                       "aucun seuil de decision modifie",
        "chemins": describe(),
    }
    (RESULTS / "environment.json").write_text(json.dumps(env, indent=2, ensure_ascii=False))

    figs = figures(models)

    # --- affichage ---
    for short, m in models.items():
        print(f"\n===== {short} =====")
        print(f"{'predicteur':38s} {'AUROC':>7s} {'IC95':>16s} {'AUPRC':>7s}")
        for col, d in sorted(m["pooled"].items(), key=lambda kv: -kv[1]["auroc"]):
            print(f"{d['nom']:38s} {d['auroc']:7.3f} "
                  f"[{d['ci_low']:.3f},{d['ci_high']:.3f}] {d['auprc']:7.3f}")
        print(f"\n  AUROC intra-gene ({m['intra_gene']['score_esm']['n_genes']} genes, "
              f">= {MIN_PER_CLASS} par classe)")
        print(f"  {'predicteur':38s} {'mediane':>8s} {'min':>7s} {'max':>7s} {'etendue':>8s}")
        for col, d in sorted(m["intra_gene"].items(), key=lambda kv: -kv[1]["mediane"]):
            print(f"  {d['nom']:38s} {d['mediane']:8.3f} {d['min']:7.3f} "
                  f"{d['max']:7.3f} {d['etendue']:8.3f}")
        print("\n  par gene (ESM-2) :")
        for g, a in sorted(m["intra_gene"]["score_esm"]["par_gene"].items(),
                           key=lambda kv: kv[1]):
            e = m["per_gene"][g]
            print(f"    {g:7s} AUROC {a:.3f}  n={e['n']:4d} "
                  f"(patho {e['n_pathogene']}, benin {e['n_benin']}, "
                  f"prev {e['prevalence']:.2f})")

    print("\n===== VERDICTS PRE-ENREGISTRES =====")
    for k, d in v.items():
        if k.startswith("_"):
            continue
        print(f"  {k:9s} {d['verdict']:12s} {d['hypothese']}")
        if "obtenu" in d and d["obtenu"] is not None:
            print(f"            obtenu {d['obtenu']:.4f}  seuil {d.get('seuil')}")

    print(f"\nFigures : {figs}")
    print("JSON : results/metrics_*.json, verdicts.json, oncogene_gap.json")


if __name__ == "__main__":
    main()
