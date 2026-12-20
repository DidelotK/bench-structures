"""Defaut 1 : un gene a variance bootstrap nulle fabriquait I2 = 0,0 et p = 0,0000.

Ce test ECHOUE sur le code d'avant et PASSE sur celui d'apres. C'est le seul critere qui
prouve que la correction traite le defaut reel.

Avant : un gene parfaitement separe a une AUROC de 1,0 dans tous les tirages, donc une
variance exactement nulle, donc un poids infini ; theta_bar et Q deviennent NaN, « if
Q > 0 » est faux pour NaN donc I2 = 0,0, et (NaN >= x).mean() vaut 0 donc les deux
p-valeurs ressortent a 0,0000. Le tout avec un simple RuntimeWarning.
"""
import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

RACINE = Path(__file__).resolve().parent.parent
MODELES = ["esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
PRED = ["score_esm", "score_pos_entropy", "score_blosum62", "score_grantham",
        "score_hydropathy"]


def chemin_defaillant():
    """Reproduit EXACTEMENT le calcul d'avant correction, pour montrer ce qu'il produit."""
    th = np.array([1.0, 0.90, 0.85])
    var = np.array([0.0, 1e-3, 2e-3])          # gene 0 parfaitement separe
    with np.errstate(divide="ignore", invalid="ignore"):
        w = 1.0 / var
        theta_bar = float((w * th).sum() / w.sum())
        Q = float((w * (th - theta_bar) ** 2).sum())
        I2 = float(max(0.0, (Q - 2) / Q)) if Q > 0 else 0.0
        rng = np.random.default_rng(0)
        sim = rng.normal(theta_bar, np.sqrt(var)[None, :], size=(1000, 3))
        etendues = sim.max(axis=1) - sim.min(axis=1)
        p = float((etendues >= float(th.max() - th.min())).mean())
    return theta_bar, Q, I2, p


def ecris_jeu(dossier: Path, n_par_classe=25):
    """3 genes, dont UN parfaitement separe (variance bootstrap exactement nulle)."""
    rng = np.random.default_rng(0)
    lignes = []
    for gene, separe in (("GENE_PARFAIT", True), ("GENE_B", False), ("GENE_C", False)):
        for lab in (1, 0):
            for i in range(n_par_classe):
                if separe:
                    base = 10.0 if lab == 1 else -10.0     # separation totale
                else:
                    base = float(rng.normal(0.5 if lab else -0.5, 1.0))
                lignes.append({
                    "gene": gene, "pos": len(lignes) + 1, "wt": "A", "mut": "V",
                    "label": lab,
                    **{c: base + float(rng.normal(0, 0.01)) for c in PRED},
                })
    champs = ["gene", "pos", "wt", "mut", "label"] + PRED
    for m in MODELES:
        f = dossier / "processed" / f"final_{m}_labeled.csv"
        f.parent.mkdir(parents=True, exist_ok=True)
        with open(f, "w", newline="", encoding="utf-8") as fh:
            wri = csv.DictWriter(fh, fieldnames=champs)
            wri.writeheader()
            wri.writerows(lignes)


def main():
    tb, Q, I2, p = chemin_defaillant()
    print("AVANT correction, chemin reproduit a l'identique :")
    print(f"  theta_bar = {tb}   Q = {Q}   I2 = {I2}   p = {p}")
    assert not np.isfinite(tb) and not np.isfinite(Q), \
        "le defaut ne se reproduit pas : theta_bar et Q devraient etre NaN"
    assert I2 == 0.0 and p == 0.0, \
        "le defaut ne se reproduit pas : I2 et p devraient etre fabriques a 0"
    print("  -> I2 et les p-valeurs sont FABRIQUES. C'est le defaut.\n")

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        ecris_jeu(tmp)
        env = dict(os.environ,
                   BENCH_DATA_DIR=str(tmp),
                   BENCH_RESULTS_DIR=str(tmp / "results"))
        (tmp / "results").mkdir(parents=True, exist_ok=True)
        r = subprocess.run(
            [sys.executable, "-I", "-u", str(RACINE / "scripts" / "08_heterogeneite.py")],
            cwd=RACINE, env=env, capture_output=True, text=True, timeout=1800)
        print("APRES correction, le vrai script sur un jeu contenant ce gene :")
        print("  code de retour :", r.returncode)
        for l in (r.stdout + r.stderr).splitlines():
            if "variance nulle" in l or "non finie" in l or "AssertionError" in l:
                print("   ", l.strip())

        if r.returncode != 0:
            assert "non fini" in (r.stdout + r.stderr) or "variance nulle" in (
                r.stdout + r.stderr), \
                f"echec, mais pas pour la bonne raison :\n{r.stdout}\n{r.stderr}"
            print("  -> echec FRANC, et pour la bonne raison. Acceptable.")
            return

        f = tmp / "results" / "heterogeneite.json"
        assert f.exists(), "le script a reussi sans ecrire son resultat"
        d = json.loads(f.read_text(encoding="utf-8"))
        for court, bloc in d["modeles"].items():
            for pred, v in bloc["predicteurs"].items():
                assert np.isfinite(v["I2"]), f"{court}/{pred} : I2 non fini"
                assert np.isfinite(v["p_Q_monte_carlo"]), f"{court}/{pred} : p_Q non fini"
                # le gene degenere doit etre COMPTE, pas silencieusement absorbe
                assert "n_genes_variance_nulle_ecartes" in v, \
                    f"{court}/{pred} : les genes ecartes ne sont pas comptes"
                n = v["n_genes_variance_nulle_ecartes"]
                assert n >= 1, (f"{court}/{pred} : le gene parfaitement separe n'a pas "
                               f"ete ecarte ni compte (n={n})")
                assert "GENE_PARFAIT" in v["genes_variance_nulle_ecartes"], \
                    f"{court}/{pred} : le gene ecarte n'est pas nomme"
        print("  -> resultats FINIS, gene degenere ecarte ET compte ET nomme.")

    print("\nTEST 1 : PASSE")


if __name__ == "__main__":
    main()
