"""Assemble le rapport 07 : prose versionnee + tableaux generes, sans recopie a la main.

POURQUOI. Le rapport embarquait une COPIE des tableaux de results/tables07.md, collee une
fois. Deux defauts : regenerer les tableaux ne mettait pas le rapport a jour, et rien
n'empechait une divergence silencieuse entre les deux. La prose vit maintenant dans
`rapport-07-source.md`, ou chaque tableau est un marqueur `<!--TN-->`, et ce script
produit `rapport-07-conservation-genome.md` en y inserant les tableaux courants.

Le rapport final reste versionne : c'est lui qu'on lit et qu'on cite. Mais il est
desormais REPRODUCTIBLE, et un marqueur sans tableau correspondant fait echouer le
script au lieu de laisser un trou.

Rejouer :
    .venv\\Scripts\\python.exe -I analyse-07-conservation-genome/scripts/08_assemble07.py
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths07 import RESULTS  # noqa: E402

DOSSIER = Path(__file__).resolve().parent.parent
SOURCE = DOSSIER / "rapport-07-source.md"
SORTIE = DOSSIER / "rapport-07-conservation-genome.md"

prose = SOURCE.read_text(encoding="utf-8")
tab = (RESULTS / "tables07.md").read_text(encoding="utf-8")

blocs = re.split(r"(?m)^### Tableau (\d+) — ", tab)[1:]
tableaux = {}
for i in range(0, len(blocs), 2):
    titre, corps = blocs[i + 1].rstrip().split("\n", 1)
    tableaux[blocs[i]] = f"### Tableau {blocs[i]} — {titre}\n{corps}"

demandes = re.findall(r"<!--T(\d+)-->", prose)
manquants = [d for d in demandes if d not in tableaux]
if manquants:
    sys.exit(f"ARRET : la prose demande le(s) tableau(x) {manquants}, absent(s) de "
             f"tables07.md. Relancer 06_tables07.py.")
inutilises = [t for t in tableaux if t not in demandes]
if inutilises:
    # Un tableau genere que la prose n'appelle pas est une omission probable, pas un
    # detail : on refuse de publier plutot que de le laisser invisible.
    sys.exit(f"ARRET : le(s) tableau(x) {inutilises} sont generes mais absents du "
             f"rapport. Les citer dans rapport-07-source.md, ou cesser de les generer.")

for num, bloc in tableaux.items():
    prose = prose.replace(f"<!--T{num}-->", bloc)
SORTIE.write_text(prose, encoding="utf-8")
print(f"{SORTIE.name} : {len(tableaux)} tableaux inseres")
