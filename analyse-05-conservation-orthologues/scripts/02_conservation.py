"""Calcule les trois scores de conservation, tous exterieurs a ESM-2.

QUESTION-05.md paragraphe 4. Aucune valeur ne vient d'une distribution d'ESM-2 : tout
sort de l'alignement d'orthologues d'Ensembl Compara.

Les alignements de Compara sont par paires, tous ancres sur la proteine humaine. Une
colonne d'une position humaine est donc l'ensemble des residus que les orthologues
alignent sur elle, plus le residu humain lui-meme, compte une fois.
"""
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths05 import (MIN_ORTHOLOGUES, ORTHO, PROCESSED, PROCESSED01, PROTEOME,  # noqa
                     RESULTS, SENSIBILITES_COLONNE)

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}

# Distribution de fond de BLOSUM62 (Robinson & Robinson), constante publiee.
FOND = np.array([0.0780, 0.0190, 0.0536, 0.0629, 0.0386, 0.0738, 0.0227, 0.0534,
                 0.0586, 0.0936, 0.0234, 0.0416, 0.0492, 0.0391, 0.0512, 0.0722,
                 0.0573, 0.0640, 0.0130, 0.0318])
FOND = FOND / FOND.sum()


def jsd(p, q=FOND):
    """Divergence de Jensen-Shannon (Capra & Singh 2007), en log base 2.

    Sans le terme de fenetre de l'article d'origine : il melange les colonnes voisines,
    ce qui brouillerait justement la resolution positionnelle que l'on veut comparer.
    """
    m = 0.5 * (p + q)
    def kl(a, b):
        nz = a > 0
        return float((a[nz] * np.log2(a[nz] / b[nz])).sum())
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)


def entropie(p):
    nz = p > 0
    return float(-(p[nz] * np.log2(p[nz])).sum())


# --- sequences de reference, celles qui ont servi au scoring ESM-2 ---
seqs = json.load(gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8"))
get_seq = lambda g: (seqs[g]["sequence"] if isinstance(seqs.get(g), dict)
                     else seqs.get(g))

lignes = list(csv.DictReader(
    open(PROCESSED01 / "final_esm2_t33_650M_UR50D_labeled.csv", encoding="utf-8")))
genes_panel = sorted({x["gene"] for x in lignes})

exclus, retenus, colonnes = {}, [], {}
for g in genes_panel:
    f = ORTHO / f"{g}.json.gz"
    if not f.exists():
        exclus[g] = "aucun orthologue telecharge"
        continue
    d = json.loads(gzip.open(f, "rt", encoding="utf-8").read())
    homs = d["data"][0]["homologies"] if d.get("data") else []
    if len(homs) < MIN_ORTHOLOGUES:
        exclus[g] = f"{len(homs)} orthologues < {MIN_ORTHOLOGUES}"
        continue
    humaine = homs[0]["source"]["align_seq"].replace("-", "")
    ref = get_seq(g)
    if ref is None:
        exclus[g] = "sequence UniProt absente"
        continue
    if humaine != ref:
        exclus[g] = (f"sequence Ensembl != UniProt ({len(humaine)} vs {len(ref)} aa) : "
                     "les colonnes ne correspondraient pas aux positions ClinVar")
        continue

    # colonnes : pour chaque position humaine (1-based), les residus orthologues
    L = len(ref)
    comptes = np.zeros((L, 20), dtype=np.int32)
    profondeur = np.zeros(L, dtype=np.int32)
    for h in homs:
        s, t = h["source"]["align_seq"], h["target"]["align_seq"]
        if len(s) != len(t):
            continue
        i = 0                                   # index 0-based dans la proteine humaine
        for cs, ct in zip(s, t):
            if cs != "-":
                if ct != "-" and ct in IDX:
                    comptes[i, IDX[ct]] += 1
                    profondeur[i] += 1
                i += 1
    # le residu humain lui-meme, compte une fois
    for i, a in enumerate(ref):
        if a in IDX:
            comptes[i, IDX[a]] += 1
            profondeur[i] += 1
    colonnes[g] = (comptes, profondeur)
    retenus.append(g)
    print(f"{g:8s} {len(homs):4d} orthologues  profondeur mediane "
          f"{int(np.median(profondeur)):3d}  min {int(profondeur.min()):3d}")

print(f"\nretenus : {len(retenus)}   exclus : {len(exclus)}")
for g, r in exclus.items():
    print(f"  {g} : {r}")

# --- scores par variant, aux trois seuils de profondeur de colonne ---
sorties = {}
for seuil in SENSIBILITES_COLONNE:
    out, n_wt_faux, n_sans = [], 0, 0
    for x in lignes:
        g, pos = x["gene"], int(x["pos"])
        if g not in colonnes:
            continue
        comptes, prof = colonnes[g]
        i = pos - 1
        if i < 0 or i >= len(prof):
            continue
        if get_seq(g)[i] != x["wt"]:
            n_wt_faux += 1
            continue
        if prof[i] < seuil:
            n_sans += 1
            continue
        c = comptes[i].astype(np.float64)
        p = c / c.sum()
        fm = (c[IDX[x["mut"]]] / c.sum()) if x["mut"] in IDX else 0.0
        out.append({
            "gene": g, "pos": pos, "wt": x["wt"], "mut": x["mut"],
            "label": int(x["label"]),
            "profondeur_colonne": int(prof[i]),
            "cons_jsd": jsd(p),
            "cons_entropie": -entropie(p),          # haut = conserve = pathogene
            "cons_freq_mutant": -float(fm),          # bas = jamais vu = pathogene
            "score_esm": float(x["score_esm"]),
            "score_pos_entropy": float(x["score_pos_entropy"]),
            "score_gene_null": float(x["score_gene_null"]),
        })
    sorties[seuil] = out
    print(f"\nseuil de colonne {seuil:2d} : {len(out):5d} variants scores, "
          f"{n_sans} sous le seuil, {n_wt_faux} residus sauvage discordants")

with gzip.open(PROCESSED / "conservation.json.gz", "wt", encoding="utf-8") as fh:
    json.dump({str(k): v for k, v in sorties.items()}, fh)

(RESULTS / "construction_conservation.json").write_text(json.dumps({
    "genes_panel": genes_panel,
    "n_genes_panel": len(genes_panel),
    "genes_retenus": retenus,
    "n_genes_retenus": len(retenus),
    "n_genes_exclus": len(exclus),
    "genes_exclus": exclus,
    "min_orthologues": MIN_ORTHOLOGUES,
    "seuils_profondeur_colonne": list(SENSIBILITES_COLONNE),
    "n_variants_par_seuil": {str(k): len(v) for k, v in sorties.items()},
    "fond": "BLOSUM62 (Robinson & Robinson), constante publiee",
    "jsd": "Capra & Singh 2007, sans le terme de fenetre",
}, indent=2, ensure_ascii=False), encoding="utf-8")
print("\nresults/construction_conservation.json")
