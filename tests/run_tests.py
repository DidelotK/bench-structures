"""Tests de regression du depot. Lire la docstring de chaque test avant de s'y fier.

L'intention etait que chaque test echoue sur le code d'avant correction et passe sur celui
d'apres. Une relecture adverse a montre que ce n'est VRAI QUE POUR test_01 et test_06 :

  * test_01 (variance nulle)      : authentique, le defaut se reproduit a l'identique.
  * test_02 (format de sequences) : moitie utile (les deux schemas, le recoupement TP53),
                                    moitie triviale (TypeError est une propriete de Python).
  * test_03 (genes hors panel)    : sa partie comportementale passait DEJA sur le code
                                    d'avant ; elle ne prouve pas le correctif.
  * test_04 (concordance wt)      : test unitaire solide, mais le cablage n'est verifie que
                                    par une regex sur le source.
  * test_05 (arret sur echec)     : extraits PowerShell ecrits sur place, le vrai fichier
                                    n'est jamais execute.
  * test_06 (composition)         : authentique, couvre une regression introduite par un
                                    correctif.

Ils sont gardes pour la non-regression, pas comme preuves. La vraie couverture
fonctionnelle vient de l'essai de bout en bout a echelle reduite (phase B), qui a trouve
l'inversion de signe d'ESM-2 qu'aucun de ces tests n'aurait vue.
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
