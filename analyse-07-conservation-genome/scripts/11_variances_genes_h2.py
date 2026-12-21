"""Les quantites PAR GENE qui entrent dans l'intervalle de H2, ecrites sur disque.

POURQUOI CE SCRIPT EXISTE. `05_ic_tailles07.py` rend pour H2 une difference appariee
3B moins 650M et son intervalle a 95 %, obtenus par bootstrap de grappe sur les genes.
L'intervalle est publie, mais rien de ce qui y entre ne l'est : `ic_tailles07.json` ne
contient que les bornes. Personne — moi compris, dans trois jours — ne peut refaire le
calcul depuis `results/` seuls, ni voir si l'intervalle tient a quelques genes ou a tous.
Un chiffre dont les entrees ne sont pas sur disque n'est pas verifiable, il est a croire.

CE QUE LE SCRIPT ECRIT.

1. **La simplification exacte, verifiee et non supposee.** H2 compare
   `score_pos_entropy` (ESM-2) a `cons_entropie` (conservation). La conservation ne
   depend pas de la taille du modele, donc

       (A_3B - A_cons) - (A_650M - A_cons) = A_3B - A_650M

   et la difference de H2 entre tailles est exactement la difference des AUROC de
   l'entropie de position ESM-2. Le script le VERIFIE contre `ic_tailles07.json` au lieu
   de l'affirmer : si l'egalite est fausse a 1e-12 pres, il s'arrete.

2. **Une ligne par gene**, dans `variances_genes_h2_07.csv` : effectifs, AUROC
   intra-gene aux deux tailles quand le gene porte les deux classes, leur difference, et
   la valeur de la statistique quand ce gene est retire (jackknife laisser-un-gene-dehors).

3. **La variance de grappe** derivee de ces lignes, et l'intervalle normal qu'elle donne,
   dans `variances_genes_h2_07.json`, a cote de l'intervalle par percentiles du bootstrap.

CE QUE CA NE PERMET TOUJOURS PAS. L'intervalle du bootstrap n'est pas RECONSTRUIT a
l'identique : l'AUROC n'est pas une somme sur les genes — elle compare des variants de
genes differents — donc aucune statistique par gene ne la redonne exactement. Ce que le
fichier rend reconstructible, c'est la variance de grappe et l'intervalle normal qui s'en
deduit ; l'ecart entre cet intervalle et celui par percentiles est publie, et c'est une
mesure de ce que l'approximation coute, pas une preuve qu'elle est bonne. Le bootstrap
exact reste rejouable, mais par le script et les scores par variant, pas depuis un
resume. Le script ne change aucun verdict et n'en cree aucun.

Rejouer :
    .venv\\Scripts\\python.exe -I -u analyse-07-conservation-genome/scripts/11_variances_genes_h2.py
"""
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ICI = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI))
from paths07 import PROCESSED, RESULTS  # noqa: E402

TOLERANCE = 1e-12      # l'egalite algebrique doit tenir a la precision machine


def _charge_evaluate():
    """Reprend AurocPondere, construis et scores_esm de 04_evaluate07.py.

    Les reecrire introduirait un ecart non declare entre ce calcul et celui de l'IC
    qu'il decompose. Le nom du module commence par un chiffre, d'ou importlib.
    """
    spec = importlib.util.spec_from_file_location("ev07", ICI / "04_evaluate07.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EV = _charge_evaluate()
PROFONDEUR = EV.PROFONDEUR_PRIMAIRE


def auroc_simple(s, y):
    """AUROC non ponderee d'un gene, egalites par rang moyen ; NaN si une classe manque."""
    n1, n0 = int((y == 1).sum()), int((y == 0).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(s, kind="mergesort")
    sv = s[o]
    rangs = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        rangs[o[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return float((rangs[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def main():
    cons = json.loads(gzip.open(PROCESSED / "conservation_genome.json.gz",
                                "rt", encoding="utf-8").read())
    lignes = cons[PROFONDEUR]
    EV.apparie_variants(lignes)

    gene = np.array([x["gene"] for x in lignes])
    label = np.array([x["label"] for x in lignes], dtype=np.int64)
    gu, gi = np.unique(gene, return_inverse=True)
    K = len(gu)
    print(f"profondeur {PROFONDEUR} : {len(lignes)} variants, {K} genes")

    col = {}
    for nom, court in EV.MODELES.items():
        s = EV.construis(lignes, EV.scores_esm(court, None))
        manquants = int(np.isnan(s["score_pos_entropy"]).sum())
        if manquants:
            sys.exit(f"ARRET : {manquants} variant(s) sans entropie de position pour "
                     f"{nom}. Refus de decomposer un perimetre ampute en silence.")
        col[nom] = s["score_pos_entropy"]
    cons_ent = np.array([x["cons_entropie"] for x in lignes])

    # --- 1. la simplification, VERIFIEE contre le fichier publie ----------------------
    f = {t: EV.AurocPondere(col[t], label) for t in EV.MODELES}
    f_cons = EV.AurocPondere(cons_ent, label)
    un = np.ones(len(lignes))
    a650, a3b, acons = f["650M"](un), f["3B"](un), f_cons(un)
    point = a3b - a650

    ic = json.loads((RESULTS / "ic_tailles07.json").read_text(encoding="utf-8"))
    publie = ic["comparaisons"]["H2"]
    for nom, attendu, obtenu in (("ecart_650M", publie["ecart_650M"], a650 - acons),
                                 ("ecart_3B", publie["ecart_3B"], a3b - acons),
                                 ("difference_3B_moins_650M",
                                  publie["difference_3B_moins_650M"], point)):
        if abs(attendu - obtenu) > TOLERANCE:
            sys.exit(f"ARRET : {nom} recalcule ici ({obtenu!r}) ne redonne pas la valeur "
                     f"publiee dans ic_tailles07.json ({attendu!r}), ecart "
                     f"{abs(attendu - obtenu):.3e} > {TOLERANCE:.0e}. La decomposition "
                     f"ne porte pas sur la meme statistique ; refus de la publier.")
    print(f"  simplification verifiee : difference = {point:+.6f} "
          f"= AUROC(3B) {a3b:.6f} - AUROC(650M) {a650:.6f}")

    # --- 2. une ligne par gene -------------------------------------------------------
    print("  jackknife laisser-un-gene-dehors ...", flush=True)
    jack = np.empty(K)
    auroc_intra = {t: np.full(K, np.nan) for t in EV.MODELES}
    n_var = np.bincount(gi, minlength=K)
    n_path = np.bincount(gi, weights=label, minlength=K).astype(np.int64)
    for k in range(K):
        w = np.ones(len(lignes))
        w[gi == k] = 0.0
        jack[k] = f["3B"](w) - f["650M"](w)
        m = gi == k
        y = label[m]
        for t in EV.MODELES:
            auroc_intra[t][k] = auroc_simple(col[t][m], y)
        if (k + 1) % 1000 == 0:
            print(f"    {k + 1} / {K} genes", flush=True)

    # Pseudo-valeurs de Quenouille-Tukey : K*D - (K-1)*D_(-k). Leur moyenne est
    # l'estimation jackknife, leur variance / K la variance de grappe.
    pseudo = K * point - (K - 1) * jack
    var_jack = (K - 1) / K * float(((jack - jack.mean()) ** 2).sum())
    et = float(np.sqrt(var_jack))
    ic_normal = [point - 1.959963984540054 * et, point + 1.959963984540054 * et]
    ic_boot = publie["ic95_difference"]

    intra = auroc_intra["3B"] - auroc_intra["650M"]
    fini = np.isfinite(intra)

    lignes_csv = ["gene,n_variants,n_pathogenes,n_benins,auroc_intra_650M,auroc_intra_3B,"
                  "difference_intra,jackknife_sans_ce_gene,pseudo_valeur"]
    for k in range(K):
        def nf(x):
            return "" if not np.isfinite(x) else f"{x:.10f}"
        lignes_csv.append(
            f"{gu[k]},{int(n_var[k])},{int(n_path[k])},{int(n_var[k] - n_path[k])},"
            f"{nf(auroc_intra['650M'][k])},{nf(auroc_intra['3B'][k])},{nf(intra[k])},"
            f"{jack[k]:.12f},{pseudo[k]:.12f}")
    (RESULTS / "variances_genes_h2_07.csv").write_text(
        "\n".join(lignes_csv) + "\n", encoding="utf-8")

    # --- 3. le resume, et ce que l'approximation coute --------------------------------
    sortie = {
        "statistique": "H2, difference appariee 3B moins 650M de l'ecart "
                       "score_pos_entropy contre cons_entropie",
        "simplification": "cons_entropie ne depend pas de la taille du modele, donc la "
                          "difference des ecarts EGALE la difference des AUROC de "
                          "l'entropie de position ESM-2. Verifiee contre "
                          "ic_tailles07.json a la precision machine, non supposee.",
        "profondeur": int(PROFONDEUR),
        "n_variants": len(lignes), "n_genes": K,
        "auroc_pos_entropy_650M": a650, "auroc_pos_entropy_3B": a3b,
        "auroc_cons_entropie": acons,
        "difference_3B_moins_650M": point,
        "detail_par_gene": "results/variances_genes_h2_07.csv, une ligne par gene",
        "variance_de_grappe_jackknife": var_jack,
        "ecart_type_de_grappe": et,
        "ic95_normal_depuis_la_variance_de_grappe": ic_normal,
        "ic95_percentiles_du_bootstrap": ic_boot,
        "ecart_des_bornes_normal_moins_bootstrap": [ic_normal[0] - ic_boot[0],
                                                    ic_normal[1] - ic_boot[1]],
        "largeur_normal": ic_normal[1] - ic_normal[0],
        "largeur_bootstrap": ic_boot[1] - ic_boot[0],
        "meme_conclusion_sur_zero": bool((ic_normal[0] <= 0 <= ic_normal[1])
                                         == (ic_boot[0] <= 0 <= ic_boot[1])),
        "genes_a_deux_classes_intra": int(fini.sum()),
        "difference_intra_gene": {
            "moyenne": float(np.mean(intra[fini])),
            "variance": float(np.var(intra[fini], ddof=1)),
            "ecart_type": float(np.std(intra[fini], ddof=1)),
            "mediane": float(np.median(intra[fini])),
            "n_genes_ou_le_3B_fait_mieux": int((intra[fini] > 0).sum()),
            "n_genes_ou_le_650M_fait_mieux": int((intra[fini] < 0).sum()),
            "n_genes_ex_aequo": int((intra[fini] == 0).sum()),
        },
        "ce_que_ca_ne_permet_pas": [
            "Reconstruire a l'identique l'intervalle par percentiles. L'AUROC compare "
            "des variants de genes differents, elle n'est pas une somme sur les genes : "
            "aucune statistique par gene ne la redonne exactement. Le fichier rend "
            "reconstructible la variance de grappe et l'intervalle normal, pas l'autre.",
            "Conclure que l'approximation normale est bonne. L'ecart entre les deux "
            "intervalles est publie ; il mesure ce que l'approximation coute, il ne la "
            "valide pas.",
            "Changer un verdict. H2 reste indetermine a 650M et « le second apporte » a "
            "3B, et la difference entre tailles reste etablie : ce script decompose un "
            "intervalle deja publie, il ne le recalcule pas autrement.",
            "Dire que les genes ou le 3B fait mieux different de ceux ou le 650M fait "
            "mieux pour une raison. Les AUROC intra-gene portent souvent sur quelques "
            "variants ; leur signe est tres bruite et aucun intervalle ne les accompagne.",
        ],
    }
    (RESULTS / "variances_genes_h2_07.json").write_text(
        json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"  variance de grappe {var_jack:.3e}, ecart-type {et:.6f}")
    print(f"  IC normal     [{ic_normal[0]:+.6f} ; {ic_normal[1]:+.6f}] "
          f"largeur {ic_normal[1] - ic_normal[0]:.6f}")
    print(f"  IC bootstrap  [{ic_boot[0]:+.6f} ; {ic_boot[1]:+.6f}] "
          f"largeur {ic_boot[1] - ic_boot[0]:.6f}")
    print(f"\n{RESULTS / 'variances_genes_h2_07.json'}")
    print(f"{RESULTS / 'variances_genes_h2_07.csv'}")


if __name__ == "__main__":
    main()
