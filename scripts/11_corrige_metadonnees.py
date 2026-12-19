"""Corrige une metadonnee fausse de results/verdicts.json, sans toucher a aucun nombre.

results/verdicts.json portait `_note_primaire = esm2_t36_3B_UR50D` alors que le modele
primaire du pre-enregistrement est le 650M : le 3B a ete ajoute par amendement pour H6 et
H7 seulement, et tout le rapport est bati sur le 650M. La cle etait donc trompeuse.

Le script verifie qu'aucune valeur numerique n'est modifiee.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import RESULTS  # noqa: E402

f = RESULTS / "verdicts.json"
v = json.loads(f.read_text(encoding="utf-8"))
avant = {k: x for k, x in v.items() if not k.startswith("_")}

v.pop("_note_primaire", None)
v["_modele_primaire_pre_enregistre"] = "esm2_t33_650M_UR50D"
v["_modeles_evalues"] = ["esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"]
v["_note"] = ("le 3B a ete ajoute par amendement pour H6 et H7 seulement ; "
              "le rapport est bati sur le 650M")

apres = {k: x for k, x in v.items() if not k.startswith("_")}
assert avant == apres, "ce script ne doit modifier aucune valeur d'hypothese"
f.write_text(json.dumps(v, indent=2, ensure_ascii=False))
print("verdicts.json : metadonnee corrigee, aucune valeur d'hypothese modifiee")
print(f"  _modele_primaire_pre_enregistre = {v['_modele_primaire_pre_enregistre']}")

# --- renommage de p_gt_0, qui se lisait comme une p-valeur a l'envers ---
# C'est la PART des reechantillonnages ou le delta est positif : elle vaut 1,000 quand
# l'ecart est franc, la ou une p-valeur vaudrait 0. Aucune valeur n'est modifiee.
def renomme(o, compte):
    if isinstance(o, dict):
        if "p_gt_0" in o:
            o["part_tirages_positifs"] = o.pop("p_gt_0")
            compte[0] += 1
        for x in o.values():
            renomme(x, compte)
    elif isinstance(o, list):
        for x in o:
            renomme(x, compte)
    return compte[0]


for f in sorted(RESULTS.glob("metrics_*.json")) + [RESULTS / "verdicts.json"]:
    m = json.loads(f.read_text(encoding="utf-8"))
    n = renomme(m, [0])
    if n:
        f.write_text(json.dumps(m, indent=2, ensure_ascii=False))
    print(f"  {f.name} : {n} cle(s) p_gt_0 renommee(s) en part_tirages_positifs")
