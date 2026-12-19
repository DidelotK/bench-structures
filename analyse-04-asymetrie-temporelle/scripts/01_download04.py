"""Telecharge les 11 instantanes annuels et enregistre le MD5 de chacun.

Reprend un telechargement interrompu. Ne retelecharge pas un fichier deja complet et
dont le MD5 est deja enregistre.
"""
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths04 import ANNEES, RESULTS, fichier, url_archive  # noqa: E402

JOURNAL = RESULTS / "archives_provenance.json"
prov = json.loads(JOURNAL.read_text()) if JOURNAL.exists() else {}


def md5_fichier(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for bloc in iter(lambda: fh.read(1 << 22), b""):
            h.update(bloc)
    return h.hexdigest()


for an in ANNEES:
    url, dest = url_archive(an), fichier(an)
    if an in prov and dest.exists() and dest.stat().st_size == prov[an]["taille_octets"]:
        print(f"{an} : deja present, MD5 {prov[an]['md5'][:12]}...")
        continue
    # taille annoncee par le serveur, pour verifier que le transfert est complet
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"),
                                timeout=180) as r:
        attendue = int(r.headers["Content-Length"])
    print(f"{an} : telechargement de {attendue / 1e6:.0f} Mo ...", flush=True)
    urllib.request.urlretrieve(url, dest)
    obtenue = dest.stat().st_size
    if obtenue != attendue:
        dest.unlink(missing_ok=True)
        sys.exit(f"ARRET {an} : {obtenue} octets recus, {attendue} annonces.")
    # md5 publie par le NCBI s'il existe
    publie = None
    try:
        publie = urllib.request.urlopen(url + ".md5", timeout=60).read().decode().split()[0]
    except Exception:
        pass
    calcule = md5_fichier(dest)
    if publie and publie != calcule:
        dest.unlink(missing_ok=True)
        sys.exit(f"ARRET {an} : MD5 {calcule} != publie {publie}.")
    prov[an] = {"url": url, "taille_octets": obtenue, "md5": calcule,
                "md5_publie_ncbi": publie}
    JOURNAL.write_text(json.dumps(prov, indent=2, ensure_ascii=False))
    print(f"  OK  MD5 {calcule}" + ("  (concorde avec le NCBI)" if publie else
                                    "  (le NCBI ne publie pas de .md5 pour cette archive)"))

total = sum(v["taille_octets"] for v in prov.values())
print(f"\n{len(prov)} instantanes, {total / 1e9:.2f} Go. results/archives_provenance.json")
