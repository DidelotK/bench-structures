"""Compare ESM-2 et la conservation sur le perimetre etendu, et 650M contre 3B.

Hypotheses, marge, profondeur primaire, bootstrap et regle de decision : amendement du
20 decembre a QUESTION-07.md (commit 21c482e), ecrit AVANT la premiere comparaison de ce
perimetre. Aucune hypothese nouvelle : les cinq comparaisons sont celles de l'analyse 05,
transportees.

L'AUROC ponderee et la fonction de verdict sont reprises telles quelles de
`analyse-05/scripts/03_compare.py` : ce sont celles qui ont ete pre-enregistrees, et les
reecrire introduirait un ecart non declare.

Le bootstrap complet n'est fait qu'a la profondeur PRIMAIRE (20). Les profondeurs 10 et
40 sont rapportees en sensibilite, en estimation ponctuelle, comme l'amendement le prevoit :
10 000 tirages sur 58 000 variants pour cinq comparaisons et trois profondeurs et deux
modeles ne tiendrait pas dans la nuit, et ne changerait aucun verdict.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/04_evaluate07.py
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import PROCESSED, RESULTS  # noqa: E402

DEPOT = Path(__file__).resolve().parent.parent.parent
A05 = DEPOT / "analyse-05-conservation-orthologues"
A06 = DEPOT / "analyse-06-clinvar-complet"

AA = "ACDEFGHIKLMNPQRSTVWY"
SEED, N_BOOT = 0, 10_000
PROFONDEUR_PRIMAIRE = "20"
ALPHA = 5.0
MODELES = {"650M": "esm2_t33_650M_UR50D", "3B": "esm2_t36_3B_UR50D"}
PRIMAIRE = "650M"

MARGE = json.loads((A05 / "results" / "comparaison05.json").read_text(
    encoding="utf-8"))["marge_equivalence"]

COMPARAISONS = [
    ("H1", "ESM-2 log-odds contre conservation positionnelle (JSD)",
     "score_esm", "cons_jsd", False),
    ("H2", "entropie de position ESM-2 contre entropie de colonne",
     "score_pos_entropy", "cons_entropie", False),
    ("H3", "substitution contre position, comparateur NON emboite",
     "cons_freq_mutant", "cons_jsd", False),
    ("H4a", "ESM-2 contre null d'identite de gene",
     "score_esm", "score_gene_null", True),
    ("H4b", "conservation contre null d'identite de gene",
     "cons_jsd", "score_gene_null", True),
]


class AurocPondere:
    """AUROC ponderee, ordre de tri precalcule : O(n) par tirage.

    Reprise telle quelle de analyse-05/scripts/03_compare.py.
    """

    def __init__(self, s, y):
        o = np.argsort(s, kind="stable")
        self.o = o
        sv = s[o]
        self.gid = np.cumsum(np.r_[True, sv[1:] != sv[:-1]]) - 1
        self.ng = int(self.gid[-1]) + 1
        self.pos = (y[o] == 1)

    def __call__(self, w):
        wo = w[self.o]
        wp, wn = wo * self.pos, wo * ~self.pos
        Wp, Wn = wp.sum(), wn.sum()
        if Wp <= 0 or Wn <= 0:
            return np.nan
        egal = np.bincount(self.gid, weights=wn, minlength=self.ng)
        dessous = np.cumsum(egal) - egal
        return float(wp @ (dessous[self.gid] + 0.5 * egal[self.gid]) / (Wp * Wn))


def verdict(lo, hi, marge):
    """Reprise telle quelle de analyse-05/scripts/03_compare.py."""
    if lo >= -marge and hi <= marge:
        return "equivalence"
    if lo > marge:
        return "le premier apporte"
    if hi < -marge:
        return "le second apporte"
    return "indetermine"


def scores_esm(court, cles):
    """Charge les log-probas par le MANIFESTE, jamais par un glob."""
    d = A06.parent / "data" / "analyse06" / "scores" / court
    man = d / "manifeste.json"
    if not man.exists():
        sys.exit(f"ARRET : {man} absent. Relancer 02_score06.py pour {court}.")
    m = json.loads(man.read_text(encoding="utf-8"))
    absents = [n for n in m["lots"] if not (d / n).exists()]
    if absents:
        sys.exit(f"ARRET : {len(absents)} lot(s) du manifeste absents pour {court}.")
    lp = {}
    for n in m["lots"]:
        lp.update(json.loads(gzip.open(d / n, "rt", encoding="utf-8").read()))
    hors = [f.name for f in d.glob("lot_*.json.gz") if f.name not in set(m["lots"])]
    if hors:
        print(f"    {len(hors)} fichier(s) hors manifeste, ignore(s)")
    return lp


def construis(lignes, lp):
    n = len(lignes)
    out = {k: np.full(n, np.nan) for k in ("score_esm", "score_pos_entropy")}
    for i, x in enumerate(lignes):
        e = lp.get(f"{x['gene']}:{x['pos']}")
        if e is None:
            continue
        v = np.asarray(e["lp"], dtype=np.float64)
        wt = AA.index(x["wt"]) if "wt" in x else None
        # ORIENTATION « eleve = pathogene », comme analyse 06. Le log-odds brut est
        # NEGATIF pour un variant deleterie : l'utiliser tel quel inverse le predicteur.
        out["score_esm"][i] = -(v[x["imut"]] - v[x["iwt"]])
        p = np.exp(v - v.max()); p /= p.sum()
        nz = p > 0
        out["score_pos_entropy"][i] = -float(-(p[nz] * np.log2(p[nz])).sum())
    return out


def main():
    cons = json.loads(gzip.open(PROCESSED / "conservation_genome.json.gz",
                                "rt", encoding="utf-8").read())
    # le dataset porte wt/mut en indices, la conservation ne les a pas gardes
    d = np.load(DEPOT / "data" / "analyse06" / "processed" / "dataset06.npz",
                allow_pickle=True)
    iwt = {f"{g}:{int(p)}": (int(w), int(m))
           for g, p, w, m in zip(d["gene"], d["pos"], d["wt"], d["mut"])}

    resultats = {"marge": MARGE, "profondeur_primaire": int(PROFONDEUR_PRIMAIRE),
                 "n_bootstrap": N_BOOT, "seed": SEED, "alpha_lissage": ALPHA,
                 "modele_primaire": PRIMAIRE, "profondeurs": {}}

    for prof, lignes in sorted(cons.items(), key=lambda x: int(x[0])):
        for x in lignes:
            k = f"{x['gene']}:{x['pos']}"
            x["iwt"], x["imut"] = iwt[k]
        gene = np.array([x["gene"] for x in lignes])
        label = np.array([x["label"] for x in lignes], dtype=np.int64)
        gu, gi = np.unique(gene, return_inverse=True)
        K = len(gu)
        print(f"\n{'=' * 72}\nprofondeur de colonne {prof} : {len(lignes)} variants, "
              f"{K} genes")

        # --- null d'identite de gene, laisser-un-dehors lisse, genes a deux classes ---
        somme = np.bincount(gi, weights=label, minlength=K)
        total = np.bincount(gi, minlength=K).astype(np.float64)
        p_global = float(label.mean())
        null = (somme[gi] - label + ALPHA * p_global) / (total[gi] - 1 + ALPHA)
        deux_classes = (somme[gi] > 0) & (somme[gi] < total[gi])
        n_dc = int(deux_classes.sum())
        print(f"  genes a deux classes : {len(np.unique(gi[deux_classes]))} "
              f"({n_dc} variants) ; prevalence globale {p_global:.4f}")

        bloc = {"n_variants": len(lignes), "n_genes": K,
                "n_variants_deux_classes": n_dc,
                "n_genes_deux_classes": int(len(np.unique(gi[deux_classes]))),
                "prevalence_globale": p_global, "modeles": {}}

        for nom, court in MODELES.items():
            print(f"  --- {nom} ---", flush=True)
            lp = scores_esm(court, None)
            s = construis(lignes, lp)
            manquants = int(np.isnan(s["score_esm"]).sum())
            if manquants:
                sys.exit(f"ARRET : {manquants} variant(s) sans score ESM-2 pour {nom}. "
                         f"Refus de publier un perimetre ampute en silence.")
            colonnes = {
                "score_esm": s["score_esm"],
                "score_pos_entropy": s["score_pos_entropy"],
                "cons_jsd": np.array([x["cons_jsd"] for x in lignes]),
                "cons_entropie": np.array([x["cons_entropie"] for x in lignes]),
                "cons_freq_mutant": np.array([x["cons_freq_mutant"] for x in lignes]),
                "score_gene_null": null,
            }
            un = np.ones(len(lignes))
            auroc = {k: AurocPondere(v, label)(un) for k, v in colonnes.items()}
            print("      " + "  ".join(f"{k}={v:.4f}" for k, v in auroc.items()))

            comps = {}
            for cle, libelle, a, b, restreint in COMPARAISONS:
                m = deux_classes if restreint else np.ones(len(lignes), bool)
                ya, ga = label[m], gi[m]
                fa = AurocPondere(colonnes[a][m], ya)
                fb = AurocPondere(colonnes[b][m], ya)
                wun = np.ones(int(m.sum()))
                delta = fa(wun) - fb(wun)
                entree = {"libelle": libelle, "premier": a, "second": b,
                          "restreint_deux_classes": restreint,
                          "n_variants": int(m.sum()), "delta": delta}
                if prof == PROFONDEUR_PRIMAIRE:
                    gum = np.unique(ga)
                    carte = {g: i for i, g in enumerate(gum)}
                    gl = np.array([carte[g] for g in ga])
                    rng = np.random.default_rng(SEED)
                    tirages = np.empty(N_BOOT)
                    for t in range(N_BOOT):
                        w = np.bincount(rng.integers(0, len(gum), len(gum)),
                                        minlength=len(gum)).astype(np.float64)[gl]
                        tirages[t] = fa(w) - fb(w)
                    finis = np.isfinite(tirages)
                    part = float(finis.mean())
                    entree["part_tirages_finis"] = part
                    if part < 0.90:
                        entree["verdict"] = "non evaluable"
                        entree["raison"] = (f"seulement {100 * part:.1f} % de tirages "
                                            f"finis, seuil 90 % (amendement)")
                    else:
                        lo, hi = (float(np.percentile(tirages[finis], 2.5)),
                                  float(np.percentile(tirages[finis], 97.5)))
                        entree["ic95_grappe_gene"] = [lo, hi]
                        entree["verdict"] = verdict(lo, hi, MARGE)
                    print(f"      {cle:4s} {delta:+.4f}  "
                          f"{entree.get('ic95_grappe_gene', ['-', '-'])}  "
                          f"-> {entree['verdict']}", flush=True)
                else:
                    print(f"      {cle:4s} {delta:+.4f}  (sensibilite, sans IC)")
                comps[cle] = entree
            bloc["modeles"][nom] = {"auroc": auroc, "comparaisons": comps}

        # --- accord entre tailles de modele ---
        a, b = bloc["modeles"]["650M"]["comparaisons"], bloc["modeles"]["3B"]["comparaisons"]
        accord = {c: {"verdict_650M": a[c].get("verdict"), "verdict_3B": b[c].get("verdict"),
                      "identiques": a[c].get("verdict") == b[c].get("verdict"),
                      "delta_650M": a[c]["delta"], "delta_3B": b[c]["delta"],
                      "ecart_des_deltas": b[c]["delta"] - a[c]["delta"]}
                  for c in a}
        bloc["accord_tailles"] = accord
        if prof == PROFONDEUR_PRIMAIRE:
            desaccords = [c for c, v in accord.items() if not v["identiques"]]
            print(f"  accord 650M / 3B : "
                  f"{'tous les verdicts identiques' if not desaccords else f'DESACCORD sur {desaccords}'}")
        resultats["profondeurs"][prof] = bloc

    (RESULTS / "evaluation07.json").write_text(
        json.dumps(resultats, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n{RESULTS / 'evaluation07.json'}")


if __name__ == "__main__":
    main()
