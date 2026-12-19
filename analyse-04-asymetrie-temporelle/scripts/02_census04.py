"""Recense chaque instantane annuel avec la taxonomie figee des analyses 01 a 03.

Stocke, pour chaque faux-sens structurellement valide, sa classe (-1 si hors taxonomie),
son niveau de preuve en etoiles (0 si aucun) et un drapeau disant si le champ Oncogenicity
est non vide. Le filtre >= 1 etoile est applique en aval, pas ici : garder le sur-ensemble
permet le controle de la scission 2024 (QUESTION.md section 4) sans reanalyser les archives.

Le script S'ARRETE sur toute valeur de ReviewStatus absente de la table, plutot que de la
ranger par defaut (QUESTION.md section 4).
"""
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import ANNEES, PROCESSED, RESULTS, fichier  # noqa: E402

PROTEOME = Path(__file__).resolve().parent.parent.parent / "data" / "analyse02" / "proteome"
if not (PROTEOME / "sequences.json.gz").exists():
    import os
    PROTEOME = Path(os.environ.get("BENCH_DATA_DIR", "")) / "analyse02" / "proteome"

AA3_TO_1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
            "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
            "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
            "Tyr": "Y", "Val": "V"}
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

CLASSES = ["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]
CL = {c: i for i, c in enumerate(CLASSES)}
AUTRE = -1
TAXONOMIE = {
    "pathogenic": CL["P"], "likely pathogenic": CL["P"],
    "pathogenic/likely pathogenic": CL["P"],
    "pathogenic, low penetrance": CL["P"],
    "likely pathogenic, low penetrance": CL["P"],
    "benign": CL["B"], "likely benign": CL["B"], "benign/likely benign": CL["B"],
    "uncertain significance": CL["VUS_incertain"],
    "uncertain significance/uncertain risk allele": CL["VUS_incertain"],
    "uncertain risk allele": CL["VUS_incertain"],
    "vus-low": CL["VUS_incertain"], "vus-mid": CL["VUS_incertain"],
    "vus-high": CL["VUS_incertain"],
    "uncertain significance/vus-high": CL["VUS_incertain"],
    "uncertain significance/vus-mid": CL["VUS_incertain"],
    "uncertain significance/vus-low": CL["VUS_incertain"],
    # le meme statut, de part et d'autre du renommage de 2024
    "conflicting classifications of pathogenicity": CL["VUS_conflit"],
    "conflicting interpretations of pathogenicity": CL["VUS_conflit"],
    "-": CL["VUS_absent"], "not provided": CL["VUS_absent"],
    "no classification for the single variant": CL["VUS_absent"],
    "no interpretation for the single variant": CL["VUS_absent"],
    "no assertion for the individual variant": CL["VUS_absent"],
    "no classifications from unflagged records": CL["VUS_absent"],
    "no classification provided": CL["VUS_absent"],
    "no assertion provided": CL["VUS_absent"],
}

# Table EXPLICITE, couvrant les deux vocabulaires. Les valeurs a zero etoile sont
# nommees et mises a 0 ; une valeur absente de la table arrete le script.
STARS = {
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,     # 2024 et apres
    "criteria provided, conflicting interpretations": 1,     # 2023 et avant
    "criteria provided, multiple submitters, no conflicts": 2,
    "reviewed by expert panel": 3,
    "practice guideline": 4,
    "no assertion criteria provided": 0,
    "no assertion provided": 0,                              # 2023 et avant
    "no classification provided": 0,                         # 2024 et apres
    "no interpretation for the single variant": 0,           # 2023 et avant
    "no classification for the single variant": 0,           # 2024 et apres
    "no assertion for the individual variant": 0,            # 2017 et avant
    "no classifications from unflagged records": 0,          # 2024 et apres
    "-": 0,
}

with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
    SEQS = json.load(fh)
print(f"Proteome : {len(SEQS):,} genes\n")

chemin_genes = PROCESSED / "genes_index.json"
genes_idx: dict[str, int] = (json.loads(chemin_genes.read_text())
                             if chemin_genes.exists() else {})
journal = {}

for an in ANNEES:
    src = fichier(an)
    if not src.exists():
        sys.exit(f"ARRET : {src.name} absent. Lancer 01_download04.py d'abord.")
    g_l, p_l, wt_l, mut_l, st_l, cl_l, on_l = [], [], [], [], [], [], []
    counts, vocab_cls = Counter(), Counter()
    with gzip.open(src, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        i_onco = idx.get("Oncogenicity")
        for ligne in fh:
            counts["00_lignes_brutes"] += 1
            f = ligne.rstrip("\n").split("\t")
            if len(f) < len(header):
                counts["01_ligne_tronquee"] += 1
                continue
            if f[idx["Assembly"]] != "GRCh38":
                counts["02_assemblage"] += 1
                continue
            if f[idx["Type"]] != "single nucleotide variant":
                counts["03_type"] += 1
                continue
            m = MISSENSE_RE.search(f[idx["Name"]])
            if not m:
                counts["04_pas_faux_sens"] += 1
                continue
            wt3, pos_s, mut3 = m.groups()
            if wt3 not in AA3_TO_1 or mut3 not in AA3_TO_1:
                counts["05_non_sens_ou_synonyme"] += 1
                continue
            wt, mut = AA3_TO_1[wt3], AA3_TO_1[mut3]
            if wt == mut:
                counts["05_non_sens_ou_synonyme"] += 1
                continue
            gene = f[idx["GeneSymbol"]]
            seq = SEQS.get(gene)
            if seq is None:
                counts["06_gene_absent_de_swissprot"] += 1
                continue
            pos = int(pos_s)
            if pos < 1 or pos > len(seq):
                counts["07_position_hors_sequence"] += 1
                continue
            if seq[pos - 1] != wt:
                counts["08_residu_sauvage_discordant"] += 1
                continue

            rs = f[idx["ReviewStatus"]].strip()
            if rs not in STARS:
                sys.exit(f"ARRET {an} : ReviewStatus inconnu {rs!r}. "
                         f"L'ajouter explicitement a STARS avec sa correspondance, "
                         f"ou restreindre la plage. Aucune valeur par defaut.")
            etoiles = STARS[rs]
            tete = f[idx["ClinicalSignificance"]].strip().split(";")[0].strip().lower()
            vocab_cls[tete] += 1
            cls = TAXONOMIE.get(tete, AUTRE)
            onco = bool(i_onco is not None and f[i_onco].strip() not in ("", "-"))

            counts["09_faux_sens_valide"] += 1
            if gene not in genes_idx:
                genes_idx[gene] = len(genes_idx)
            g_l.append(genes_idx[gene]); p_l.append(pos)
            wt_l.append(ord(wt)); mut_l.append(ord(mut))
            st_l.append(etoiles); cl_l.append(cls); on_l.append(onco)

    g = np.array(g_l, dtype=np.int32); p = np.array(p_l, dtype=np.int32)
    wt_a = np.array(wt_l, dtype=np.uint8); mut_a = np.array(mut_l, dtype=np.uint8)
    st = np.array(st_l, dtype=np.int8); cl = np.array(cl_l, dtype=np.int8)
    on = np.array(on_l, dtype=bool)
    del g_l, p_l, wt_l, mut_l, st_l, cl_l, on_l

    # dedup : une ligne par variant, celle qui porte le plus d'etoiles
    cle = (g.astype(np.int64) * 100_000 + p) * 1024 + wt_a.astype(np.int64) * 32 + mut_a
    ordre = np.lexsort((-st, cle))
    g, p, wt_a, mut_a, st, cl, on, cle = (a[ordre] for a in
                                          (g, p, wt_a, mut_a, st, cl, on, cle))
    garde = np.empty(cle.size, dtype=bool)
    garde[0] = True
    np.not_equal(cle[1:], cle[:-1], out=garde[1:])
    g, p, wt_a, mut_a, st, cl, on = (a[garde] for a in (g, p, wt_a, mut_a, st, cl, on))
    counts["10_variants_uniques"] = int(g.size)
    counts["11_au_moins_1_etoile_et_taxonomie"] = int(((st >= 1) & (cl >= 0)).sum())

    np.savez_compressed(PROCESSED / f"snap_{an}.npz", gene=g, pos=p, wt=wt_a, mut=mut_a,
                        etoiles=st, classe=cl, oncogenicity=on)
    journal[an] = {"n_colonnes": len(header), "compte": dict(sorted(counts.items())),
                   "a_colonne_oncogenicity": i_onco is not None,
                   "vocabulaire_clinical_significance": len(vocab_cls),
                   "hors_taxonomie_plus_frequents": [
                       [k, v] for k, v in vocab_cls.most_common()
                       if TAXONOMIE.get(k, AUTRE) == AUTRE][:10]}
    print(f"{an} : {counts['09_faux_sens_valide']:>9,} faux-sens -> "
          f"{counts['10_variants_uniques']:>9,} uniques, dont "
          f"{counts['11_au_moins_1_etoile_et_taxonomie']:>9,} a >= 1 etoile")

chemin_genes.write_text(json.dumps(genes_idx))
(RESULTS / "census04.json").write_text(json.dumps(journal, indent=2, ensure_ascii=False))
print(f"\n{len(genes_idx):,} genes indexes. results/census04.json")
