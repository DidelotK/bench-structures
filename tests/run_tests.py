"""Tests de regression du depot. Lire la docstring de chaque test avant de s'y fier.

L'intention etait que chaque test echoue sur le code d'avant correction et passe sur celui
d'apres. Une relecture adverse a montre que ce n'etait vrai que pour test_01 et test_06.
test_04 et test_05 ont depuis ete repris selon un protocole plus strict, emprunte a une
session voisine :

  1. relire le code d'avant DANS GIT (commit 9503dfc) ;
  2. verifier d'abord qu'il porte les marqueurs du defaut, pour qu'on ne puisse pas
     l'accuser d'avoir ete caricature afin de le faire echouer ;
  3. appliquer LA MEME assertion aux deux versions ;
  4. exiger l'echec d'un cote et le succes de l'autre.

C'est plus fort que « rouge avant, vert apres » : cela prouve en meme temps que le defaut
etait reel, que l'assertion le detecte, et que l'ancien code n'a pas ete truque.

  * test_01 (variance nulle)      : authentique, le defaut se reproduit a l'identique.
  * test_02 (format de sequences) : moitie utile (les deux schemas, le recoupement TP53),
                                    moitie triviale (TypeError est une propriete de Python).
  * test_03 (genes hors panel)    : NON REPRIS. Sa partie comportementale passait DEJA sur
                                    le code d'avant - 08_heterogeneite.py n'a jamais ete
                                    fige sur le panel - donc elle ne prouve pas le
                                    correctif. Gardee en non-regression, pas comme preuve.
  * test_04 (concordance wt)      : test unitaire solide ; le cablage est desormais verifie
                                    sur l'ARBRE SYNTAXIQUE des deux versions, ce qui rejette
                                    un appel commente, sous `if False:`, ou hors boucle.
                                    Reste de l'analyse statique : le scorer n'est pas
                                    execute, le garde-fou etant appele apres le chargement
                                    du modele.
  * test_05 (arret sur echec)     : execute desormais le VRAI run_all.ps1 des deux commits,
                                    interpreteur remplace par un bouchon qui echoue a
                                    l'etape 01. L'ancien enchaine jusqu'a 02, le nouveau
                                    s'arrete. Ne couvre pas run_all.sh, qui avait deja
                                    `set -euo pipefail`.
  * test_06 (composition)         : authentique, couvre une regression introduite par un
                                    correctif.

La vraie couverture fonctionnelle vient de l'essai de bout en bout a echelle reduite
(tests/verrou_phase_b.py), qui a trouve l'inversion de signe d'ESM-2 et deux defauts que
trois relectures avaient manques - dont un dans le verrou lui-meme.
"""
import subprocess
import sys
import time
from pathlib import Path

ICI = Path(__file__).resolve().parent
TESTS = sorted(ICI.glob("test_*.py"))


def main():
    echecs = []
    for t in TESTS:
        print("=" * 72)
        print(f"  {t.name}")
        print("=" * 72)
        t0 = time.perf_counter()
        r = subprocess.run([sys.executable, "-I", "-u", str(t)],
                           cwd=ICI.parent, timeout=3600)
        dt = time.perf_counter() - t0
        if r.returncode != 0:
            echecs.append(t.name)
            print(f"  --> ECHEC ({dt:.1f} s)\n")
        else:
            print(f"  --> ok ({dt:.1f} s)\n")
    print("=" * 72)
    if echecs:
        print(f"{len(echecs)}/{len(TESTS)} EN ECHEC : {', '.join(echecs)}")
        sys.exit(1)
    print(f"{len(TESTS)}/{len(TESTS)} tests passent")


if __name__ == "__main__":
    main()
