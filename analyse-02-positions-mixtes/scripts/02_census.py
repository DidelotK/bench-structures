"""Recensement des positions mixtes sur ClinVar entier, a trois niveaux de preuve.

Une position proteique est dite **mixte** si elle porte a la fois au moins un variant
faux-sens pathogene et au moins un variant faux-sens benin, tous deux etiquetes.
Ce sont les seules positions ou l'effet de la substitution peut etre dissocie de l'effet
de la position.

Criteres d'inclusion identiques a l'analyse 01 (voir QUESTION.md section 5).
Aucun modele, aucun GPU.
"""
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import CLINVAR, PROCESSED, PROTEOME, RESULTS  # noqa: E402

PROCESSED.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

# ReviewStatus -> etoiles. Les statuts absents de cette table sont exclus
# (no assertion criteria provided, conflicting classifications, etc.).
STARS = {
    "criteria provided, single submitter": 1,
    "criteria provided, multiple submitters, no conflicts": 2,
    "reviewed by expert panel": 3,
    "practice guideline": 4,
}
TIERS = {"tier1_au_moins_1_etoile": 1,
         "tier2_au_moins_2_etoiles": 2,
         "tier3_au_moins_3_etoiles": 3}

print("Chargement des sequences du proteome...")
with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
    SEQS = json.load(fh)
print(f"  {len(SEQS):,} genes")

counts = Counter()
# (gene, pos, wt, mut) -> (etoiles, label)
best: dict[tuple, tuple] = {}

print("\nLecture de ClinVar, tous genes...")
with gzip.open(CLINVAR, "rt", encoding="utf-8", errors="replace") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    idx = {n: i for i, n in enumerate(header)}
    for line_no, line in enumerate(fh, 2):
        counts["00_lignes_brutes"] += 1
        if line_no % 1_000_000 == 0:
            print(f"  {line_no:,} lignes...", end="\r", flush=True)
        f = line.rstrip("\n").split("\t")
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
        counts["06_faux_sens"] += 1

        stars = STARS.get(f[idx["ReviewStatus"]].strip())
        if stars is None:
            counts["07_preuve_exclue"] += 1
            continue

        sig = f[idx["ClinicalSignificance"]].strip().lower()
        has_p, has_b = "pathogenic" in sig, "benign" in sig
        if "conflicting" in sig or (has_p and has_b):
            counts["08_classification_ambigue"] += 1
            continue
        if has_p:
            label = 1
        elif has_b:
            label = 0
        else:
            counts["09_autre_classification"] += 1   # VUS, drug response, etc.
            continue

        gene = f[idx["GeneSymbol"]]
        seq = SEQS.get(gene)
        if seq is None:
            counts["10_gene_absent_de_swissprot"] += 1
            continue
        pos = int(pos_s)
        if pos < 1 or pos > len(seq):
            counts["11_position_hors_sequence"] += 1
            continue
        if seq[pos - 1] != wt:
            counts["12_residu_sauvage_discordant"] += 1
            continue
        counts["13_retenu_avant_dedup"] += 1

        key = (gene, pos, wt, mut)
        prev = best.get(key)
        if prev is None:
            best[key] = (stars, label)
        else:
            counts["14_doublons_fusionnes"] += 1
            if stars > prev[0]:
                best[key] = (stars, label)

print(f"\n  {counts['00_lignes_brutes']:,} lignes lues.")
counts["15_variants_uniques"] = len(best)

# --- agregation par niveau de preuve ---
census = {}
per_gene_out = {}
for tier_name, min_stars in TIERS.items():
    pos_labels: dict[tuple, int] = defaultdict(int)   # bitmask : 1=patho, 2=benin
    gene_np: Counter = Counter()
    gene_nb: Counter = Counter()
    gene_variants: dict[str, list] = defaultdict(list)
    for (gene, pos, wt, mut), (stars, label) in best.items():
        if stars < min_stars:
            continue
        pos_labels[(gene, pos)] |= (1 if label == 1 else 2)
        (gene_np if label == 1 else gene_nb)[gene] += 1
        gene_variants[gene].append((pos, label))

    genes = sorted(gene_variants)
    per_gene = {}
    for g in genes:
        positions = {p for (gg, p) in pos_labels if gg == g}
        per_gene[g] = {
            "longueur_aa": len(SEQS[g]),
            "n_pathogene": gene_np[g],
            "n_benin": gene_nb[g],
            "n_variants": gene_np[g] + gene_nb[g],
            "n_positions_etiquetees": 0,
            "n_positions_mixtes": 0,
        }
    for (g, p), mask in pos_labels.items():
        per_gene[g]["n_positions_etiquetees"] += 1
        if mask == 3:
            per_gene[g]["n_positions_mixtes"] += 1

    tot_pos = sum(v["n_positions_etiquetees"] for v in per_gene.values())
    tot_mix = sum(v["n_positions_mixtes"] for v in per_gene.values())
    tot_p = sum(v["n_pathogene"] for v in per_gene.values())
    tot_b = sum(v["n_benin"] for v in per_gene.values())
    census[tier_name] = {
        "etoiles_minimum": min_stars,
        "n_genes": len(per_gene),
        "n_variants": tot_p + tot_b,
        "n_pathogene": tot_p,
        "n_benin": tot_b,
        "n_positions_etiquetees": tot_pos,
        "n_positions_mixtes": tot_mix,
        "fraction_positions_mixtes": round(tot_mix / tot_pos, 6) if tot_pos else None,
        "n_genes_avec_au_moins_une_position_mixte":
            sum(1 for v in per_gene.values() if v["n_positions_mixtes"] > 0),
    }
    per_gene_out[tier_name] = per_gene
    # variants bruts, pour les nuls (permutation a positions fixees)
    with gzip.open(PROCESSED / f"variants_{tier_name}.json.gz", "wt",
                   encoding="utf-8") as out:
        json.dump({g: gene_variants[g] for g in genes}, out)

    print(f"\n=== {tier_name} (>= {min_stars} etoile(s)) ===")
    print(f"  genes                 : {len(per_gene):,}")
    print(f"  variants              : {tot_p + tot_b:,} "
          f"(patho {tot_p:,} / benin {tot_b:,})")
    print(f"  positions etiquetees  : {tot_pos:,}")
    print(f"  positions MIXTES      : {tot_mix:,} "
          f"({tot_mix/tot_pos:.3%})" if tot_pos else "")
    print(f"  genes avec >= 1 mixte : "
          f"{census[tier_name]['n_genes_avec_au_moins_une_position_mixte']:,}")

(RESULTS / "census.json").write_text(json.dumps(census, indent=2, ensure_ascii=False))
(RESULTS / "filtering.json").write_text(json.dumps(dict(sorted(counts.items())), indent=2))
with gzip.open(PROCESSED / "per_gene.json.gz", "wt", encoding="utf-8") as out:
    json.dump(per_gene_out, out)

print("\n=== Journal de filtrage ===")
for k, v in sorted(counts.items()):
    print(f"  {k:38s} {v:>12,}")
print("\nresults/census.json, results/filtering.json")
