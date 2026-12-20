"""Lance tous les tests de regression. Chaque test echoue sur le code d'avant correction
et passe sur celui d'apres : c'est le seul critere qui prouve qu'un correctif traite le
defaut reel. Ecrit apres qu'un correctif livre la veille se soit revele porteur de son
propre defaut silencieux.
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
