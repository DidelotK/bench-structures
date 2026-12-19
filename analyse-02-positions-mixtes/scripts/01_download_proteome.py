"""Telecharge le proteome humain revu (Swiss-Prot) : longueurs de proteines pour tous
les genes, necessaires au nul A.

ClinVar n'est PAS retelecharge : son MD5 est verifie contre celui de l'analyse 01, pour
garantir que les deux analyses portent sur exactement la meme version de l'archive.
"""
import gzip
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths02 import CLINVAR, CLINVAR_MD5_ATTENDU, PROTEOME, RESULTS  # noqa: E402

PROTEOME.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

URL = ("https://rest.uniprot.org/uniprotkb/stream"
       "?query=organism_id:9606+AND+reviewed:true"
       "&format=fasta&compressed=true")
UA = {"User-Agent": "bench-structures/0.2 (research benchmark script)"}


def md5(path: Path) -> str:
    h = hashlib.md5()  # noqa: S324
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


print("=== Verification de ClinVar (reutilise, non retelecharge) ===")
if not CLINVAR.exists():
    sys.exit(f"ClinVar introuvable : {CLINVAR}\n"
             f"Lancer d'abord ../scripts/01_download.py (analyse 01).")
got = md5(CLINVAR)
print(f"  {CLINVAR}")
print(f"  MD5 : {got}")
if got != CLINVAR_MD5_ATTENDU:
    sys.exit(f"MD5 different de celui de l'analyse 01 ({CLINVAR_MD5_ATTENDU}).\n"
             f"Les deux analyses ne porteraient pas sur la meme version : arret.")
print("  identique a l'analyse 01 : OK")

print("\n=== Proteome humain revu (Swiss-Prot) ===")
fasta = PROTEOME / "human_reviewed.fasta.gz"
if fasta.exists():
    print(f"  deja present ({fasta.stat().st_size/1e6:.1f} Mo)")
else:
    print(f"  telechargement : {URL}")
    req = urllib.request.Request(URL, headers=UA)  # noqa: S310
    tmp = fasta.with_suffix(".part")
    with urllib.request.urlopen(req, timeout=600) as r, tmp.open("wb") as out:  # noqa: S310
        total = 0
        while chunk := r.read(1 << 20):
            out.write(chunk)
            total += len(chunk)
            print(f"\r    {total/1e6:.1f} Mo", end="", flush=True)
    print()
    tmp.rename(fasta)

# --- parsing : symbole de gene -> sequence la plus longue ---
by_gene: dict[str, dict] = {}
n_entries = 0
n_no_gene = 0
multi: dict[str, int] = {}

with gzip.open(fasta, "rt", encoding="utf-8") as fh:
    acc = gene = None
    seq: list[str] = []

    def flush():
        global n_no_gene
        if acc is None:
            return
        s = "".join(seq)
        if gene is None:
            n_no_gene += 1
            return
        prev = by_gene.get(gene)
        if prev is None:
            by_gene[gene] = {"accession": acc, "length": len(s), "sequence": s}
        else:
            multi[gene] = multi.get(gene, 1) + 1
            if len(s) > prev["length"]:   # regle figee : la plus longue
                by_gene[gene] = {"accession": acc, "length": len(s), "sequence": s}

    for line in fh:
        if line.startswith(">"):
            flush()
            n_entries += 1
            seq = []
            header = line[1:].strip()
            acc = header.split("|")[1] if "|" in header else header.split()[0]
            gene = None
            for tok in header.split():
                if tok.startswith("GN="):
                    gene = tok[3:]
                    break
        else:
            seq.append(line.strip())
    flush()

meta = {
    "clinvar": {"path": str(CLINVAR), "md5": got,
                "identique_analyse_01": got == CLINVAR_MD5_ATTENDU},
    "proteome": {
        "url": URL,
        "fichier": fasta.name,
        "taille_octets": fasta.stat().st_size,
        "md5": md5(fasta),
        "n_entrees_fasta": n_entries,
        "n_entrees_sans_symbole_de_gene": n_no_gene,
        "n_symboles_de_genes": len(by_gene),
        "n_symboles_avec_plusieurs_accessions": len(multi),
        "regle_si_plusieurs": "on retient la sequence la plus longue",
        "exemples_multi": dict(sorted(multi.items())[:10]),
    },
}
(PROTEOME / "by_gene.json").write_text(json.dumps(
    {g: {"accession": v["accession"], "length": v["length"]}
     for g, v in by_gene.items()}, indent=2))
with gzip.open(PROTEOME / "sequences.json.gz", "wt", encoding="utf-8") as out:
    json.dump({g: v["sequence"] for g, v in by_gene.items()}, out)
(RESULTS / "provenance.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False))

print(f"  entrees FASTA            : {n_entries:,}")
print(f"  sans symbole de gene     : {n_no_gene:,}")
print(f"  symboles de genes        : {len(by_gene):,}")
print(f"  symboles multi-accession : {len(multi):,} (on garde la plus longue)")
print("\nresults/provenance.json")
