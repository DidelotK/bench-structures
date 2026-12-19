"""Telecharge les donnees publiques : ClinVar + sequences UniProt canoniques.

Rien n'est commite : tout atterrit dans data/, qui est dans .gitignore.
Les MD5 sont enregistres pour que la version exacte des donnees soit tracable.
"""
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from genes import ACCESSIONS  # noqa: E402

from paths import RAW, ROOT, UNIPROT, describe  # noqa: E402

RAW.mkdir(parents=True, exist_ok=True)
UNIPROT.mkdir(parents=True, exist_ok=True)
print(f"donnees -> {RAW.parent}")

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
UA = {"User-Agent": "bench-structures/0.1 (research benchmark script)"}


def md5(path: Path) -> str:
    h = hashlib.md5()  # noqa: S324 - integrite, pas securite
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, dest: Path) -> None:
    if dest.exists():
        print(f"  deja present : {dest.name} ({dest.stat().st_size/1e6:.1f} Mo)")
        return
    print(f"  telechargement : {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers=UA)  # noqa: S310 - URL en dur
    with urllib.request.urlopen(req, timeout=300) as resp, tmp.open("wb") as out:  # noqa: S310
        total = 0
        while chunk := resp.read(1 << 20):
            out.write(chunk)
            total += len(chunk)
            print(f"\r    {total/1e6:.1f} Mo", end="", flush=True)
    print()
    tmp.rename(dest)


print("=== ClinVar ===")
clinvar = RAW / "variant_summary.txt.gz"
fetch(CLINVAR_URL, clinvar)

print("\n=== Sequences UniProt canoniques ===")
sequences = {}
for gene, acc in sorted(ACCESSIONS.items()):
    fasta = UNIPROT / f"{acc}.fasta"
    if not fasta.exists():
        fetch(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", fasta)
    lines = fasta.read_text().strip().splitlines()
    header, seq = lines[0], "".join(lines[1:])
    sequences[gene] = {
        "accession": acc,
        "length": len(seq),
        "sequence": seq,
        "header": header,
    }
    print(f"  {gene:7s} {acc}  {len(seq):5d} aa")

meta = {
    "clinvar": {
        "url": CLINVAR_URL,
        "file": clinvar.name,
        "size_bytes": clinvar.stat().st_size,
        "md5": md5(clinvar),
    },
    "uniprot": {g: {"accession": v["accession"], "length": v["length"]}
                for g, v in sequences.items()},
}
(UNIPROT / "sequences.json").write_text(json.dumps(sequences, indent=2))
meta["chemins"] = describe()
(ROOT / "results").mkdir(exist_ok=True)
(ROOT / "results" / "data_provenance.json").write_text(json.dumps(meta, indent=2))

print(f"\nClinVar MD5 : {meta['clinvar']['md5']}")
print("Provenance ecrite dans results/data_provenance.json")
