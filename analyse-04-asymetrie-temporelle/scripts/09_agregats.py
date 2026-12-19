"""Agrege les resultats deja stockes, pour que le formateur n'invente aucun nombre.

Tout chiffre du rapport doit sortir d'un script et se retrouver dans results/*.json. Les
sommes par transition et les tailles en Mo etaient jusqu'ici calculees dans le script de
mise en forme, donc absentes des resultats : elles sont calculees et stockees ici, a partir
des seuls fichiers deja ecrits par les etapes precedentes.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import RESULTS  # noqa: E402

prov = json.loads((RESULTS / "archives_provenance.json").read_text())
tp = json.loads((RESULTS / "temporel.json").read_text())
ctr = json.loads((RESULTS / "contrainte.json").read_text())
fen = json.loads((RESULTS / "fenetre.json").read_text())

ag = {"tailles_mo": {an: round(prov[an]["taille_octets"] / 1e6, 1) for an in prov},
      "total_go": round(sum(v["taille_octets"] for v in prov.values()) / 1e9, 2)}


def par_transition(strates, cle_fenetre="transition"):
    d = defaultdict(lambda: {"n_residus_cas": 0, "n_residus_temoin_disponibles": 0,
                             "n_residus_temoin_retenus": 0})
    for s in strates:
        a = d[s[cle_fenetre]]
        for k in a:
            a[k] += s[k]
    return {k: d[k] for k in sorted(d)}


ag["par_transition"] = {
    "pathogene_temoin_large": par_transition(tp["pathogene"]["strates"]),
    "benin_temoin_large": par_transition(tp["benin"]["strates"]),
    "pathogene_contrainte": par_transition(ctr["strates"]),
}
if not fen["pathogene"].get("calculable"):
    ag["par_transition"]["pathogene_fenetre"] = par_transition(
        fen["pathogene"]["strates"], "fenetre")

(RESULTS / "agregats.json").write_text(json.dumps(ag, indent=2, ensure_ascii=False))
print(f"results/agregats.json : {len(ag['tailles_mo'])} tailles, "
      f"{sum(len(v) for v in ag['par_transition'].values())} lignes de transition")
