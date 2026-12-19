"""Recensement de ClinVar en gardant les VUS, avec la taxonomie figee en QUESTION.md.

Produit, par niveau de preuve, les variants faux-sens uniques avec leur classe, leur
sous-classe pathogene, leur niveau de preuve et leur nombre de soumetteurs.
Aucun modele, aucun GPU.
"""
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import (CLINVAR, CLINVAR_MD5_ATTENDU, PROCESSED, PROTEOME,  # noqa: E402
                     RESULTS)

PROCESSED.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

AA3_TO_1 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
            "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
            "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
            "Tyr": "Y", "Val": "V"}
AA_IDX = {a: i for i, a in enumerate(sorted(set(AA3_TO_1.values())))}
MISSENSE_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

# --- taxonomie figee (QUESTION.md section 3) -------------------------------------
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
    "conflicting classifications of pathogenicity": CL["VUS_conflit"],
    "-": CL["VUS_absent"], "not provided": CL["VUS_absent"],
    "no classification for the single variant": CL["VUS_absent"],
    "no classifications from unflagged records": CL["VUS_absent"],
    "no classification provided": CL["VUS_absent"],
}
# sous-classe des P, pour H3 : 0 Pathogenic, 1 Likely pathogenic, 2 agregat, 3 autre P
SOUS_P = {"pathogenic": 0, "likely pathogenic": 1, "pathogenic/likely pathogenic": 2}

# Le statut conflicting est GARDE ici (depart delibere vis-a-vis de l'analyse 02) et
# compte pour 1 etoile, comme ClinVar le fait.
STARS = {"criteria provided, single submitter": 1,
         "criteria provided, conflicting classifications": 1,
         "criteria provided, multiple submitters, no conflicts": 2,
         "reviewed by expert panel": 3,
         "practice guideline": 4}

# --- verification de la source ----------------------------------------------------
h = hashlib.md5()
with open(CLINVAR, "rb") as fh:
    for bloc in iter(lambda: fh.read(1 << 22), b""):
        h.update(bloc)
md5 = h.hexdigest()
if md5 != CLINVAR_MD5_ATTENDU:
    sys.exit(f"ARRET : MD5 de ClinVar {md5}, attendu {CLINVAR_MD5_ATTENDU}. "
             f"Les analyses 01 a 03 doivent partager la meme version.")
print(f"ClinVar MD5 {md5} : identique aux analyses 01 et 02.")

with gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8") as fh:
    SEQS = json.load(fh)
print(f"Proteome : {len(SEQS):,} genes")

genes_idx: dict[str, int] = {}
g_l, p_l, wt_l, mut_l, st_l, cl_l, sp_l, ns_l = [], [], [], [], [], [], [], []
vid_l = []                      # VariationID, pour joindre le VCF de ClinVar (phase 2)
counts = Counter()
classes_vues = Counter()

print("\nLecture de ClinVar (VUS inclus)...")
with gzip.open(CLINVAR, "rt", encoding="utf-8", errors="replace") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    idx = {n: i for i, n in enumerate(header)}
    for ligne_no, ligne in enumerate(fh, 2):
        counts["00_lignes_brutes"] += 1
        if ligne_no % 2_000_000 == 0:
            print(f"  {ligne_no:,} lignes...", end="\r", flush=True)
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
        counts["06_faux_sens"] += 1

        etoiles = STARS.get(f[idx["ReviewStatus"]].strip())
        if etoiles is None:
            counts["07_preuve_nulle"] += 1
            continue

        brut = f[idx["ClinicalSignificance"]].strip()
        tete = brut.split(";")[0].strip().lower()
        classes_vues[tete] += 1
        cls = TAXONOMIE.get(tete, AUTRE)
        if cls == AUTRE:
            counts["08_classe_autre"] += 1
            continue

        gene = f[idx["GeneSymbol"]]
        seq = SEQS.get(gene)
        if seq is None:
            counts["09_gene_absent_de_swissprot"] += 1
            continue
        pos = int(pos_s)
        if pos < 1 or pos > len(seq):
            counts["10_position_hors_sequence"] += 1
            continue
        if seq[pos - 1] != wt:
            counts["11_residu_sauvage_discordant"] += 1
            continue
        counts["12_retenu_avant_dedup"] += 1

        gi = genes_idx.setdefault(gene, len(genes_idx))
        try:
            ns = int(f[idx["NumberSubmitters"]])
        except ValueError:
            ns = 0
        try:
            vid = int(f[idx["VariationID"]])
        except ValueError:
            vid = -1
        vid_l.append(vid)
        g_l.append(gi); p_l.append(pos)
        wt_l.append(AA_IDX[wt]); mut_l.append(AA_IDX[mut])
        st_l.append(etoiles); cl_l.append(cls)
        sp_l.append(SOUS_P.get(tete, 3) if cls == CL["P"] else -1)
        ns_l.append(ns)

print(f"\n  {counts['00_lignes_brutes']:,} lignes lues, "
      f"{counts['12_retenu_avant_dedup']:,} retenus avant deduplication.")

g = np.array(g_l, dtype=np.int32); p = np.array(p_l, dtype=np.int32)
wt = np.array(wt_l, dtype=np.int8); mut = np.array(mut_l, dtype=np.int8)
st = np.array(st_l, dtype=np.int8); cl = np.array(cl_l, dtype=np.int8)
sp = np.array(sp_l, dtype=np.int8); ns = np.array(ns_l, dtype=np.int32); vid = np.array(vid_l, dtype=np.int64)
del g_l, p_l, wt_l, mut_l, st_l, cl_l, sp_l, ns_l, vid_l

# --- deduplication : meme (gene, position, wt, mut), on garde le plus haut niveau ---
L_MAX = max(len(s) for s in SEQS.values())
cle = (((g.astype(np.int64) * (L_MAX + 2) + p) * 21 + wt) * 21 + mut)
ordre = np.lexsort((-st.astype(np.int16), cle))        # cle croissante, etoiles decroissantes
cle_tri = cle[ordre]
premier = np.empty(cle_tri.size, dtype=bool)
premier[0] = True
np.not_equal(cle_tri[1:], cle_tri[:-1], out=premier[1:])
garde = ordre[premier]
counts["13_doublons_fusionnes"] = int(cle.size - garde.size)
g, p, wt, mut, st, cl, sp, ns, vid = (a[garde] for a in
                                      (g, p, wt, mut, st, cl, sp, ns, vid))
counts["14_variants_uniques"] = int(g.size)
counts["15_sans_variation_id"] = int((vid < 0).sum())
print(f"  {g.size:,} variants faux-sens uniques.")

np.savez_compressed(PROCESSED / "variants03.npz", gene=g, pos=p, wt=wt, mut=mut,
                    etoiles=st, classe=cl, sous_p=sp, soumetteurs=ns,
                    variation_id=vid,
                    genes=np.array(sorted(genes_idx, key=genes_idx.get)))

# --- resume par niveau de preuve ----------------------------------------------------
resume = {}
for nom, mini in [("tier1_au_moins_1_etoile", 1), ("tier2_au_moins_2_etoiles", 2)]:
    m = st >= mini
    cles_pos = g[m].astype(np.int64) * (L_MAX + 2) + p[m]
    _, inv, nb = np.unique(cles_pos, return_inverse=True, return_counts=True)
    par_classe = {c: int((cl[m] == CL[c]).sum()) for c in CLASSES}
    resume[nom] = {
        "etoiles_minimum": mini,
        "n_variants": int(m.sum()),
        "n_genes": int(np.unique(g[m]).size),
        "n_positions": int(nb.size),
        "n_positions_a_2_variants_ou_plus": int((nb >= 2).sum()),
        "n_variants_aux_positions_a_2_ou_plus": int(nb[nb >= 2].sum()),
        "par_classe": par_classe,
    }
    print(f"\n=== {nom} ===")
    print(f"  variants   : {m.sum():,}   positions : {nb.size:,}   "
          f"dont a >=2 variants : {(nb >= 2).sum():,}")
    for c in CLASSES:
        print(f"    {c:16s} {par_classe[c]:>10,}")

(RESULTS / "census03.json").write_text(json.dumps(resume, indent=2, ensure_ascii=False))
(RESULTS / "filtering03.json").write_text(
    json.dumps({"journal": dict(sorted(counts.items())),
                "libelles_rencontres": dict(classes_vues.most_common()),
                "clinvar_md5": md5}, indent=2, ensure_ascii=False))
print("\nresults/census03.json, results/filtering03.json")
