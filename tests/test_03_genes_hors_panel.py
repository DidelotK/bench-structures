"""Defaut 4 : les boucles `for gene in GENES` figeaient des sorties sur le panel de 14.

CE QUE CE TEST COUVRE VRAIMENT, et ce qu'il ne couvre pas. A lire avant de s'y fier.

Une relecture adverse a montre par EXECUTION que la partie comportementale de ce test
passait DEJA sur le code d'avant : `08_heterogeneite.py` n'a jamais ete fige sur le panel,
il construisait deja sa liste de genes depuis les donnees. L'assertion « les 4 genes hors
panel figurent dans la sortie par gene » ne prouve donc rien sur le correctif. Si ce test
echoue sur le code d'avant, c'est seulement parce que `from genes import role_de` leve
ImportError, la fonction n'existant pas encore.

Ce qu'il couvre reellement :
  * que `role_de` / `mecanisme_de` tolerent un gene hors panel, la ou indexer PANEL
    directement leve KeyError (test unitaire, utile mais etroit) ;
  * que `08_heterogeneite.py` traite les genes presents dans les donnees (non-regression,
    pas une preuve de correctif).

Ce qu'il NE couvre PAS : les scripts qui portaient reellement le defaut -
`05_evaluate.py`, `06_vus_descriptive.py`, `07_substitution_signal.py` - ne sont que
GREPES, jamais executes. Et `02_build_dataset.py`, qui etait la vraie racine et qui est
reste casse jusqu'a la phase C, n'etait meme pas dans la liste du grep. C'est
`test_06_composition_hors_panel.py` qui couvre celui-la.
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
sys.path.insert(0, str(RACINE / "scripts"))
from genes import PANEL, mecanisme_de, role_de  # noqa: E402

MODELES = ["esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
PRED = ["score_esm", "score_pos_entropy", "score_blosum62", "score_grantham",
        "score_hydropathy"]
# des genes reels mais ABSENTS du panel de 14
HORS_PANEL = ["GCK", "HNF1A", "WFS1", "CFTR"]


def ecris_jeu(dossier: Path, genes, n_par_classe=30):
    rng = np.random.default_rng(1)
    lignes = []
    for gene in genes:
        for lab in (1, 0):
            for _ in range(n_par_classe):
                base = float(rng.normal(0.6 if lab else -0.6, 1.0))
                lignes.append({
                    "gene": gene, "pos": len(lignes) + 1, "wt": "A", "mut": "V",
                    "label": lab,
                    **{c: base + float(rng.normal(0, 0.3)) for c in PRED},
                })
    champs = ["gene", "pos", "wt", "mut", "label"] + PRED
    for m in MODELES:
        f = dossier / "processed" / f"final_{m}_labeled.csv"
        f.parent.mkdir(parents=True, exist_ok=True)
        with open(f, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=champs)
            w.writeheader()
            w.writerows(lignes)


def main():
    # --- l'acces au role ne doit plus lever sur un gene hors panel ---
    for g in HORS_PANEL:
        assert g not in PANEL, f"{g} est dans le panel, mauvais choix de test"
    try:
        _ = PANEL["GCK"][1]
        raise AssertionError("GCK ne devrait pas etre dans PANEL")
    except KeyError:
        print("AVANT : PANEL['GCK'][1] leve KeyError (acces direct)")
    assert role_de("GCK") == "hors panel", role_de("GCK")
    assert mecanisme_de("GCK") == "non declare"
    assert role_de("TP53") == "suppresseur"
    print("APRES : role_de('GCK') = 'hors panel', role_de('TP53') = 'suppresseur'")

    # --- le vrai script doit voir TOUS les genes du jeu, panel ou non ---
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        ecris_jeu(tmp, HORS_PANEL)
        env = dict(os.environ, BENCH_DATA_DIR=str(tmp),
                   BENCH_RESULTS_DIR=str(tmp / "results"))
        (tmp / "results").mkdir(parents=True, exist_ok=True)
        r = subprocess.run(
            [sys.executable, "-I", "-u",
             str(RACINE / "scripts" / "08_heterogeneite.py")],
            cwd=RACINE, env=env, capture_output=True, text=True, timeout=1800)
        assert r.returncode == 0, f"echec :\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}"
        d = json.loads((tmp / "results" / "heterogeneite.json").read_text(
            encoding="utf-8"))
        for court, bloc in d["modeles"].items():
            vus = set(bloc["genes_evaluables"])
            assert vus == set(HORS_PANEL), (
                f"{court} : genes evaluables {sorted(vus)}, attendus "
                f"{sorted(HORS_PANEL)} — le script reste fige sur le panel")
            for pred, v in bloc["predicteurs"].items():
                noms = {e["gene"] for e in v["par_gene"]}
                assert noms == set(HORS_PANEL), \
                    f"{court}/{pred} : par_gene = {sorted(noms)}"
        print(f"APRES : les {len(HORS_PANEL)} genes hors panel figurent tous dans la "
              f"sortie par gene des deux modeles")

    # --- aucune boucle figee ne subsiste dans les scripts d'analyse ---
    for nom in ("05_evaluate.py", "06_vus_descriptive.py", "07_substitution_signal.py"):
        src = (RACINE / "scripts" / nom).read_text(encoding="utf-8")
        assert "for gene in GENES" not in src and "for g in GENES" not in src, \
            f"{nom} contient encore une boucle figee sur le panel"
    print("APRES : plus aucune boucle `for gene in GENES` dans 05, 06, 07")

    print("\nTEST 3 : PASSE")


if __name__ == "__main__":
    main()
