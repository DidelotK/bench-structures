"""Construit le jeu >= 2 etoiles sur tout ClinVar, depuis le recensement de l'analyse 03.

Rien n'est retelecharge : `variants03.npz` contient deja gene, position, residu sauvage,
residu mutant, etoiles et classe pour 2 277 937 variants a >= 1 etoile.

Controle systematique du paragraphe 5 de QUESTION-06.md : une position dont le residu
sauvage ClinVar contredit la sequence UniProt est exclue et comptee. C'est la panne
silencieuse que l'analyse 05 a attrapee sur KRAS.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths06 import (AA, CENSUS03, CLASSE_B, CLASSE_P, ETOILES_MIN, PROCESSED,  # noqa
                     PROTEOME, RESULTS)

# --- essai a echelle reduite (phase B) ---
# Permet de rejouer la VRAIE chaine de bout en bout sur quelques centaines de genes avant
# d'engager une nuit de GPU. Echantillon seede, donc reproductible. N'affecte en rien le
# run complet, qui ne passe pas ce drapeau.
ap = argparse.ArgumentParser()
ap.add_argument("--genes", type=int, default=0,
                help="ne garder qu'un echantillon de N genes (0 = tous)")
ap.add_argument("--seed", type=int, default=0)
args = ap.parse_args()

d = np.load(CENSUS03, allow_pickle=True)
genes_noms = d["genes"]
gi, pos, wt, mut = d["gene"], d["pos"], d["wt"], d["mut"]
etoiles, classe = d["etoiles"], d["classe"]
print(f"recensement analyse 03 : {gi.size} variants a >= 1 etoile")

m = (etoiles >= ETOILES_MIN) & ((classe == CLASSE_P) | (classe == CLASSE_B))
print(f"filtre >= {ETOILES_MIN} etoiles et classe P ou B : {int(m.sum())} variants")

gi, pos, wt, mut, classe = gi[m], pos[m], wt[m], mut[m], classe[m]
label = (classe == CLASSE_P).astype(np.int8)
gene = genes_noms[gi]

if args.genes:
    rng = np.random.default_rng(args.seed)
    uniques = np.unique(gene)
    choisis = set(rng.choice(uniques, size=min(args.genes, uniques.size),
                             replace=False).tolist())
    k = np.array([g in choisis for g in gene])
    print(f"ECHELLE REDUITE : {len(choisis)} genes sur {uniques.size}, "
          f"{int(k.sum())} variants sur {gene.size}")
    gi, pos, wt, mut, classe, label, gene = (gi[k], pos[k], wt[k], mut[k], classe[k],
                                             label[k], gene[k])

seqs = json.load(gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8"))
get = lambda g: (seqs[g]["sequence"] if isinstance(seqs.get(g), dict) else seqs.get(g))

# --- exclusion des genes dont l'isoforme est douteuse (2e amendement) ---
# Un variant discordant est ecarte, donc jamais mal score. Le danger est le variant
# RETENU dans un gene dont l'isoforme est fausse : son residu sauvage peut correspondre
# par hasard (1 chance sur 20) a la mauvaise position, et il serait score faux en silence.
diag = RESULTS / "diagnostic_isoforme.json"
if not diag.exists():
    sys.exit(f"ARRET : {diag.name} absent. Lancer d'abord 00_diagnostic_isoforme.py : "
             f"la regle d'inclusion du 2e amendement en depend.")
casses = set(json.loads(diag.read_text(encoding="utf-8"))["genes_casses_50pct"])
avant = gene.size
k = np.array([g not in casses for g in gene])
n_exclus = int((~k).sum())
gi, pos, wt, mut, classe, label, gene = (gi[k], pos[k], wt[k], mut[k], classe[k],
                                         label[k], gene[k])
print(f"isoforme douteuse (>= 50 % de discordance) : {len(casses)} genes de la liste, "
      f"{n_exclus} variants exclus sur {avant} ({100 * n_exclus / avant:.2f} %)")

garde = np.zeros(gi.size, dtype=bool)
motifs = {"gene_absent_du_proteome": 0, "position_hors_sequence": 0,
          "residu_sauvage_discordant": 0,
          "gene_a_isoforme_douteuse": n_exclus}
cache = {}
for i in range(gi.size):
    g = gene[i]
    if g not in cache:
        cache[g] = get(g)
    s = cache[g]
    if s is None:
        motifs["gene_absent_du_proteome"] += 1
        continue
    p = int(pos[i])
    if p < 1 or p > len(s):
        motifs["position_hors_sequence"] += 1
        continue
    if s[p - 1] != AA[wt[i]]:
        motifs["residu_sauvage_discordant"] += 1
        continue
    garde[i] = True

print(f"\nexclusions :")
for k, v in motifs.items():
    print(f"  {k:28s} {v:7d}")
print(f"  {'retenus':28s} {int(garde.sum()):7d}")

gene, pos, wt, mut, label = (gene[garde], pos[garde], wt[garde], mut[garde],
                             label[garde])
noms = sorted(set(gene.tolist()))
np.savez_compressed(PROCESSED / "dataset06.npz", gene=gene, pos=pos, wt=wt, mut=mut,
                    label=label, genes=np.array(noms))

# positions distinctes a scorer : le cout est par (gene, position), pas par variant
paires = sorted({(g, int(p)) for g, p in zip(gene.tolist(), pos.tolist())})
with gzip.open(PROCESSED / "positions06.json.gz", "wt", encoding="utf-8") as fh:
    json.dump(paires, fh)

res = {
    "source": "recensement de l'analyse 03, variants03.npz ; rien de retelecharge",
    "etoiles_minimum": ETOILES_MIN,
    "n_variants_1etoile_source": int(d["gene"].size),
    "n_variants_apres_filtre": int(m.sum()),
    "exclusions": motifs,
    "n_variants_retenus": int(garde.sum()),
    "n_pathogene": int(label.sum()),
    "n_benin": int(label.size - label.sum()),
    "n_genes": len(noms),
    "n_positions_distinctes": len(paires),
}
(RESULTS / "dataset06.json").write_text(json.dumps(res, indent=2, ensure_ascii=False),
                                        encoding="utf-8")
print(f"\n{res['n_variants_retenus']} variants, {res['n_genes']} genes, "
      f"{res['n_positions_distinctes']} positions a scorer")
print("results/dataset06.json")
