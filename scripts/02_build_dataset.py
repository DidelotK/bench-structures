"""Construit le jeu d'evaluation de variants faux-sens a partir de ClinVar.

Applique exactement les criteres figes dans QUESTION.md section 5. Chaque variant
rejete l'est pour une raison comptabilisee : le journal de filtrage complet est
ecrit dans results/dataset_filtering.json, de sorte que le passage de
4,5 millions de lignes brutes au jeu final soit entierement auditable.

Sorties :
  data/processed/variants.csv  -- pathogenes + benins, etiquetes (label 1/0)
  data/processed/vus.csv       -- VUS, jamais utilises pour une metrique
  results/dataset_filtering.json
  results/dataset_composition.json
"""
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from genes import AA3_TO_1, GENES, PANEL, REVIEW_STARS, REVIEW_STATUS_OK  # noqa: E402
from genes import mecanisme_de, role_de

from paths import PROCESSED as OUT  # noqa: E402
from sequences import charge, sequence_de
from sequences import accession_de, longueur_de
from paths import RAW as RAW_DIR  # noqa: E402
from paths import RESULTS, UNIPROT  # noqa: E402

RAW = RAW_DIR / "variant_summary.txt.gz"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(exist_ok=True)

SEQS = charge(UNIPROT / "sequences.json")

# p.Arg273His — on exige les trois lettres et on refuse Ter (non-sens) et '=' (synonyme).
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

PATHO_TERMS = ("pathogenic",)
BENIGN_TERMS = ("benign",)

counts = Counter()
per_gene_reject = defaultdict(Counter)
rows = []
vus_rows = []

print("Lecture de ClinVar (4,5 M de lignes, compter ~2 min)...")
with gzip.open(RAW, "rt", encoding="utf-8", errors="replace") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    idx = {name: i for i, name in enumerate(header)}
    for line_no, line in enumerate(fh, 2):
        counts["00_lignes_brutes"] += 1
        if line_no % 500_000 == 0:
            print(f"  {line_no:,} lignes...", end="\r", flush=True)
        f = line.rstrip("\n").split("\t")
        if len(f) < len(header):
            counts["01_ligne_tronquee"] += 1
            continue

        gene = f[idx["GeneSymbol"]]
        if gene not in PANEL:
            counts["02_hors_panel"] += 1
            continue
        counts["03_dans_panel"] += 1

        if f[idx["Assembly"]] != "GRCh38":
            per_gene_reject[gene]["assemblage_non_GRCh38"] += 1
            counts["04_assemblage"] += 1
            continue

        if f[idx["Type"]] != "single nucleotide variant":
            per_gene_reject[gene]["type_non_SNV"] += 1
            counts["05_type"] += 1
            continue

        m = MISSENSE_RE.search(f[idx["Name"]])
        if not m:
            per_gene_reject[gene]["pas_de_p.Xaa###Yaa"] += 1
            counts["06_pas_faux_sens"] += 1
            continue
        wt3, pos_s, mut3 = m.groups()
        if wt3 not in AA3_TO_1 or mut3 not in AA3_TO_1:
            # Ter = non-sens, '=' = synonyme : exclus par QUESTION.md
            per_gene_reject[gene]["non_sens_ou_synonyme"] += 1
            counts["07_non_sens_synonyme"] += 1
            continue
        wt, mut = AA3_TO_1[wt3], AA3_TO_1[mut3]
        pos = int(pos_s)
        if wt == mut:
            per_gene_reject[gene]["synonyme"] += 1
            counts["07_non_sens_synonyme"] += 1
            continue
        counts["08_faux_sens"] += 1

        # --- classification sans ambiguite ---
        sig = f[idx["ClinicalSignificance"]].strip()
        low = sig.lower()
        has_p = any(t in low for t in PATHO_TERMS)
        has_b = any(t in low for t in BENIGN_TERMS)
        conflicting = "conflicting" in low

        if low.startswith("uncertain significance") and not conflicting:
            label = None  # VUS : mis de cote
        elif conflicting or (has_p and has_b):
            per_gene_reject[gene]["classification_ambigue"] += 1
            counts["09_ambigu"] += 1
            continue
        elif has_p:
            label = 1
        elif has_b:
            label = 0
        else:
            per_gene_reject[gene][f"classification_autre"] += 1
            counts["10_autre_classification"] += 1
            continue

        # --- niveau de preuve ---
        review = f[idx["ReviewStatus"]].strip()
        if review not in REVIEW_STATUS_OK:
            per_gene_reject[gene]["preuve_insuffisante"] += 1
            counts["11_preuve_insuffisante"] += 1
            continue
        counts["12_preuve_suffisante"] += 1

        # --- concordance avec la sequence UniProt canonique ---
        seq = sequence_de(SEQS, gene)
        if pos < 1 or pos > len(seq):
            per_gene_reject[gene]["position_hors_sequence"] += 1
            counts["13_position_hors_sequence"] += 1
            continue
        if seq[pos - 1] != wt:
            per_gene_reject[gene]["residu_sauvage_discordant"] += 1
            counts["14_residu_discordant"] += 1
            continue
        counts["15_retenu_avant_dedup"] += 1

        rec = {
            "gene": gene,
            "accession": accession_de(SEQS, gene),
            "pos": pos,
            "wt": wt,
            "mut": mut,
            "variant": f"{wt}{pos}{mut}",
            "clinical_significance": sig,
            "review_status": review,
            "review_stars": REVIEW_STARS[review],
            "n_submitters": f[idx["NumberSubmitters"]],
            "variation_id": f[idx["VariationID"]],
        }
        if label is None:
            rec["label"] = -1
            vus_rows.append(rec)
        else:
            rec["label"] = label
            rows.append(rec)

print(f"\n  {counts['00_lignes_brutes']:,} lignes lues.")

# --- deduplication : meme gene+substitution, on garde le plus haut niveau de preuve ---
def dedup(records):
    best = {}
    dropped = 0
    for r in records:
        key = (r["gene"], r["pos"], r["wt"], r["mut"])
        prev = best.get(key)
        if prev is None:
            best[key] = r
        else:
            dropped += 1
            if r["review_stars"] > prev["review_stars"]:
                best[key] = r
    return list(best.values()), dropped

rows, dup_drop = dedup(rows)
vus_rows, dup_drop_vus = dedup(vus_rows)
counts["16_doublons_fusionnes"] = dup_drop
counts["17_final_etiquetes"] = len(rows)
counts["18_final_vus"] = len(vus_rows)

# Un VUS qui est aussi present comme P ou B ne doit pas apparaitre deux fois.
labeled_keys = {(r["gene"], r["pos"], r["wt"], r["mut"]) for r in rows}
before = len(vus_rows)
vus_rows = [r for r in vus_rows
            if (r["gene"], r["pos"], r["wt"], r["mut"]) not in labeled_keys]
counts["19_vus_aussi_etiquetes_retires"] = before - len(vus_rows)

import pandas as pd  # noqa: E402

df = pd.DataFrame(rows).sort_values(["gene", "pos", "mut"]).reset_index(drop=True)
vdf = pd.DataFrame(vus_rows).sort_values(["gene", "pos", "mut"]).reset_index(drop=True)
df.to_csv(OUT / "variants.csv", index=False)
vdf.to_csv(OUT / "vus.csv", index=False)

# --- composition, desequilibre des classes ---
composition = {}
# Les genes PRESENTS dans les donnees, panel ou non : construire composition sur GENES
# seulement rendait panel-bound tout ce qui la lit en aval (05, 06, 07), meme apres
# correction de leurs propres boucles.
for gene in sorted(set(df.gene.unique()) | set(GENES)):
    g = df[df.gene == gene]
    npos, nneg = int((g.label == 1).sum()), int((g.label == 0).sum())
    n = npos + nneg
    composition[gene] = {
        # La boucle couvre desormais les genes PRESENTS, panel ou non : indexer PANEL
        # directement y leve KeyError. C'etait une regression introduite en elargissant
        # la boucle sans toucher son corps - le correctif creait le defaut qu'il visait.
        "role": role_de(gene),
        "mecanisme": mecanisme_de(gene),
        "accession": accession_de(SEQS, gene),
        "longueur_aa": longueur_de(SEQS, gene),
        "n_total": n,
        "n_pathogene": npos,
        "n_benin": nneg,
        "prevalence_pathogene": round(npos / n, 4) if n else None,
        "n_vus": int((vdf.gene == gene).sum()),
        "evaluable_20_par_classe": bool(npos >= 20 and nneg >= 20),
        "evaluable_3_par_classe": bool(npos >= 3 and nneg >= 3),
        "rejets": dict(per_gene_reject[gene]),
    }

total_pos, total_neg = int((df.label == 1).sum()), int((df.label == 0).sum())
summary = {
    "n_variants_etiquetes": len(df),
    "n_pathogene": total_pos,
    "n_benin": total_neg,
    "prevalence_pathogene_globale": round(total_pos / len(df), 4),
    "ratio_desequilibre": round(max(total_pos, total_neg) / max(1, min(total_pos, total_neg)), 2),
    "n_vus": len(vdf),
    "n_genes": int(df.gene.nunique()),
    "genes_evaluables_20_par_classe": [g for g in sorted(composition)
                                       if composition[g]["evaluable_20_par_classe"]],
    "genes_evaluables_3_par_classe": [g for g in sorted(composition)
                                      if composition[g]["evaluable_3_par_classe"]],
    "par_gene": composition,
}
(RESULTS / "dataset_filtering.json").write_text(json.dumps(dict(sorted(counts.items())), indent=2))
(RESULTS / "dataset_composition.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))

print("\n=== Journal de filtrage ===")
for k, v in sorted(counts.items()):
    print(f"  {k:38s} {v:>10,}")

print("\n=== Composition par gene ===")
print(f"{'gene':8s} {'role':14s} {'n':>6s} {'patho':>6s} {'benin':>6s} {'prev':>6s} {'VUS':>6s} {'eval20':>7s}")
for gene in sorted(composition):
    c = composition[gene]
    prev = f"{c['prevalence_pathogene']:.2f}" if c["prevalence_pathogene"] is not None else "   -"
    print(f"{gene:8s} {c['role']:14s} {c['n_total']:>6d} {c['n_pathogene']:>6d} "
          f"{c['n_benin']:>6d} {prev:>6s} {c['n_vus']:>6d} {str(c['evaluable_20_par_classe']):>7s}")
print(f"\nTOTAL etiquetes : {len(df):,}  (patho {total_pos:,} / benin {total_neg:,}, "
      f"prevalence {summary['prevalence_pathogene_globale']:.3f}, "
      f"desequilibre {summary['ratio_desequilibre']}:1)")
print(f"VUS mis de cote : {len(vdf):,}")
