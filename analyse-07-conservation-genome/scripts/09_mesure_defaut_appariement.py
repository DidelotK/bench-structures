"""Mesure le defaut d'appariement corrige le 20 decembre, et le persiste.

Le rapport cite deux chiffres sur ce defaut : le nombre de positions portant plusieurs
variants, et le nombre de variants qui recevaient le log-odds d'une autre substitution.
Les ecrire a la main serait exactement ce que le depot s'interdit. Ce script les mesure.

LE DEFAUT. 04_evaluate07.py et 05_ic_tailles07.py reappariaient les lignes de
conservation avec dataset06.npz par la clef `gene:pos`. Plusieurs variants partagent une
position avec des mutants differents : le dictionnaire ne gardait que la DERNIERE
occurrence, et tous les variants de la position recevaient son residu mutant.

CE QUI EST MESURE ICI, sans charger aucun score ESM-2 :
  - positions portant plusieurs variants, et variants concernes ;
  - variants dont le mutant differe de celui que l'ancienne clef leur attribuait, soit
    ceux dont le log-odds etait faux ;
  - verification que l'appariement par ordre est demontrable : le nombre de lignes de
    conservation d'une position doit egaler le nombre de variants du dataset a cette
    position.

Rejouer :
    .venv\\Scripts\\python.exe -I analyse-07-conservation-genome/scripts/09_mesure_defaut_appariement.py
"""
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import PROCESSED, RESULTS  # noqa: E402

DEPOT = Path(__file__).resolve().parent.parent.parent

cons = json.loads(gzip.open(PROCESSED / "conservation_genome.json.gz",
                            "rt", encoding="utf-8").read())
d = np.load(DEPOT / "data" / "analyse06" / "processed" / "dataset06.npz",
            allow_pickle=True)

par_pos = defaultdict(list)
for g, p, w, m in zip(d["gene"], d["pos"], d["wt"], d["mut"]):
    par_pos[(str(g), int(p))].append((int(w), int(m)))

sortie = {
    "defaut": "clef de reappariement `gene:pos`, non unique : le dernier variant d'une "
              "position imposait son residu mutant a tous les autres",
    "corrige_par": "apparie_variants() dans 04_evaluate07.py, appariement par ordre avec "
                   "verification des comptes, et `imut` ecrit par 03_conservation_genome.py",
    "profondeurs": {},
}

for prof, lignes in sorted(cons.items(), key=lambda x: int(x[0])):
    compte = Counter((x["gene"], x["pos"]) for x in lignes)
    desaccord = [k for k, c in compte.items() if len(par_pos[k]) != c]
    mal = 0
    for k, c in compte.items():
        if c > 1:
            dernier = par_pos[k][-1]        # ce que l'ancienne clef renvoyait
            mal += sum(1 for v in par_pos[k] if v != dernier)
    bloc = {
        "n_variants": len(lignes),
        "n_positions_a_plusieurs_variants": sum(1 for c in compte.values() if c > 1),
        "n_variants_sur_ces_positions": sum(c for c in compte.values() if c > 1),
        "n_variants_mal_apparies": mal,
        "part_mal_apparies": mal / len(lignes),
        "n_positions_dont_le_compte_diverge_du_dataset": len(desaccord),
    }
    sortie["profondeurs"][str(prof)] = bloc
    print(f"profondeur {prof:>2} : {bloc['n_variants_mal_apparies']} variants mal "
          f"apparies sur {bloc['n_variants']} "
          f"({100 * bloc['part_mal_apparies']:.1f} %), "
          f"{bloc['n_positions_a_plusieurs_variants']} positions a plusieurs variants")
    if desaccord:
        sys.exit(f"ARRET : {len(desaccord)} position(s) dont le nombre de lignes de "
                 f"conservation differe du dataset. L'appariement par ordre ne serait "
                 f"pas demontrable, et le recalcul publie reposerait sur lui.")

(RESULTS / "defaut_appariement07.json").write_text(
    json.dumps(sortie, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\n{RESULTS / 'defaut_appariement07.json'}")
