"""Phase 2 : frequences alleliques depuis le VCF de ClinVar (QUESTION.md section 9).

Le VCF telecharge est celui de la **meme version** que le variant_summary.txt.gz des
analyses 01 a 03 (release du 2026-12-15, datee dans l'en-tete gzip du fichier tabulaire).
Il n'y a donc aucun decalage de version : les VariationID se correspondent exactement.

Le VCF ne sert QU'AUX champs de frequence. Aucune classification n'en est relue : les
etiquettes restent celles du fichier tabulaire deja fige.
"""
import gzip
import hashlib
import json
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths03 import PROCESSED, RESULTS  # noqa: E402

VERSION = "20261215"
BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly"
URL = f"{BASE}/clinvar_{VERSION}.vcf.gz"
URL_MD5 = URL + ".md5"
BRUT = PROCESSED.parent / "raw"
BRUT.mkdir(parents=True, exist_ok=True)
VCF = BRUT / f"clinvar_{VERSION}.vcf.gz"

# Combinaison des trois cohortes : on retient le MAXIMUM. Chacune est un echantillon
# different de population, et le maximum est la meilleure borne inferieure de la frequence
# reelle. Regle fixee a l'ecriture du script, avant d'avoir regarde la moindre
# distribution ; les trois cohortes sont aussi conservees separement pour controle.
CHAMPS = ["AF_ESP", "AF_EXAC", "AF_TGP"]


def md5_fichier(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for bloc in iter(lambda: fh.read(1 << 22), b""):
            h.update(bloc)
    return h.hexdigest()


attendu = urllib.request.urlopen(URL_MD5, timeout=120).read().decode().split()[0]
print(f"MD5 publie par le NCBI : {attendu}")
if not VCF.exists():
    print(f"Telechargement de {URL} ...")
    urllib.request.urlretrieve(URL, VCF)
obtenu = md5_fichier(VCF)
if obtenu != attendu:
    VCF.unlink(missing_ok=True)
    sys.exit(f"ARRET : MD5 obtenu {obtenu}, attendu {attendu}. Fichier supprime.")
print(f"MD5 verifie : {obtenu}  ({VCF.stat().st_size:,} octets)")

RE_AF = re.compile(r"(?:^|;)(AF_ESP|AF_EXAC|AF_TGP)=([0-9.eE+-]+)")
freqs: dict[int, dict] = {}
n_lignes = n_avec = 0
print("\nLecture du VCF...")
with gzip.open(VCF, "rt", encoding="utf-8", errors="replace") as fh:
    for ligne in fh:
        if ligne.startswith("#"):
            continue
        n_lignes += 1
        if n_lignes % 1_000_000 == 0:
            print(f"  {n_lignes:,} lignes...", end="\r", flush=True)
        ch = ligne.split("\t")
        if len(ch) < 8 or "AF_" not in ch[7]:
            continue
        trouve = {k: float(v) for k, v in RE_AF.findall(ch[7])}
        if not trouve:
            continue
        try:
            vid = int(ch[2])
        except ValueError:
            continue
        freqs[vid] = trouve
        n_avec += 1
print(f"\n  {n_lignes:,} lignes de variants, {n_avec:,} portent au moins une frequence.")

d = np.load(PROCESSED / "variants03.npz")
vid = d["variation_id"]
cols = {c: np.full(vid.size, np.nan) for c in CHAMPS}
for i, v in enumerate(vid):
    f = freqs.get(int(v))
    if f:
        for c, x in f.items():
            cols[c][i] = x
mat = np.vstack([cols[c] for c in CHAMPS])
with np.errstate(invalid="ignore"):
    af_max = np.nanmax(mat, axis=0)
af_max = np.where(np.all(np.isnan(mat), axis=0), np.nan, af_max)
np.savez_compressed(PROCESSED / "frequences.npz", variation_id=vid, af_max=af_max,
                    **{c: cols[c] for c in CHAMPS})

st, cl = d["etoiles"], d["classe"]
couverture = {}
for nom, mini in [("tier1_au_moins_1_etoile", 1), ("tier2_au_moins_2_etoiles", 2)]:
    m = st >= mini
    couverture[nom] = {"n_variants": int(m.sum()),
                       "n_avec_frequence": int(np.isfinite(af_max[m]).sum()),
                       "part_avec_frequence": float(np.isfinite(af_max[m]).mean())}
    for k, c in enumerate(["P", "B", "VUS_incertain", "VUS_conflit", "VUS_absent"]):
        mm = m & (cl == k)
        if mm.sum():
            couverture[nom][f"part_avec_frequence_{c}"] = float(
                np.isfinite(af_max[mm]).mean())
            couverture[nom][f"n_{c}"] = int(mm.sum())
    print(f"\n{nom} : {couverture[nom]['n_avec_frequence']:,} / "
          f"{couverture[nom]['n_variants']:,} portent une frequence "
          f"({couverture[nom]['part_avec_frequence']:.2%})")
    for c in ["P", "B", "VUS_incertain"]:
        if f"part_avec_frequence_{c}" in couverture[nom]:
            print(f"    {c:16s} {couverture[nom][f'part_avec_frequence_{c}']:.2%} "
                  f"de {couverture[nom][f'n_{c}']:,}")

prov = {"url": URL, "version_clinvar": VERSION,
        "meme_version_que_variant_summary": True,
        "md5_publie_ncbi": attendu, "md5_obtenu": obtenu,
        "taille_octets": VCF.stat().st_size,
        "n_lignes_variants": n_lignes, "n_variants_avec_frequence_dans_le_vcf": n_avec,
        "champs": CHAMPS, "regle_de_combinaison": "maximum des trois cohortes",
        "usage": "frequences uniquement ; aucune classification relue du VCF",
        "couverture": couverture}
(RESULTS / "frequences_provenance.json").write_text(
    json.dumps(prov, indent=2, ensure_ascii=False))
print("\nresults/frequences_provenance.json")
