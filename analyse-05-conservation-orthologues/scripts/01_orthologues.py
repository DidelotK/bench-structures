"""Telecharge et met en cache les orthologues Ensembl Compara du panel de l'analyse 01.

Regle du paragraphe 3 de QUESTION-05.md : aucune selection d'especes, tous les orthologues
rendus sont retenus. Une seule version d'Ensembl, consignee avec l'horodatage de chaque
requete.

Point de reprise : un gene deja en cache n'est pas retelecharge.
"""
import gzip
import json
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths05 import BASE_ENSEMBL, ORTHO, RESULTS, UA  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "scripts"))
from genes import GENES  # noqa: E402

PAUSE, MAX_ESSAIS = 0.2, 4


def appelle(chemin, essais=MAX_ESSAIS):
    req = urllib.request.Request(BASE_ENSEMBL + chemin,
                                 headers={"Content-Type": "application/json",
                                          "User-Agent": UA})
    for k in range(essais):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.loads(r.read())
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            if k == essais - 1:
                raise
            attente = 2 ** k
            print(f"    echec ({type(e).__name__}), nouvelle tentative dans {attente} s")
            time.sleep(attente)


noms = sorted(GENES) if isinstance(GENES, dict) else sorted(
    g if isinstance(g, str) else g[0] for g in GENES)

# version d'Ensembl : relevee une fois, elle date tout le reste
info = appelle("/info/data")
rest = appelle("/info/software")
prov = {
    "source": "Ensembl Compara, /homology/symbol/human/{gene}",
    "type": "orthologues",
    "ensembl_releases": info.get("releases"),
    "ensembl_rest_version": rest.get("release"),
    "regle": ("aucune selection d'especes ; tous les orthologues rendus sont retenus "
              "(QUESTION-05.md paragraphe 3)"),
    "genes": {},
}
print(f"Ensembl releases={info.get('releases')} REST={rest.get('release')}")
print(f"{len(noms)} genes du panel\n")

for g in noms:
    f = ORTHO / f"{g}.json.gz"
    if f.exists():
        d = json.loads(gzip.open(f, "rt", encoding="utf-8").read())
        prov["genes"][g] = d["_provenance"]
        print(f"{g:8s} deja en cache  ({d['_provenance']['n_homologies']} homologies)")
        continue
    t = time.perf_counter()
    d = appelle(f"/homology/symbol/human/{g}?type=orthologues&sequence=protein"
                "&format=full")
    dt = time.perf_counter() - t
    homs = d["data"][0]["homologies"] if d.get("data") else []
    meta = {
        "n_homologies": len(homs),
        "n_especes": len({h["target"]["species"] for h in homs}),
        "proteines_source": sorted({h["source"]["protein_id"] for h in homs}),
        "horodatage_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "duree_s": round(dt, 2),
    }
    d["_provenance"] = meta
    with gzip.open(f, "wt", encoding="utf-8") as fh:
        json.dump(d, fh)
    prov["genes"][g] = meta
    print(f"{g:8s} {len(homs):4d} homologies, {meta['n_especes']:3d} especes, "
          f"{len(meta['proteines_source'])} proteine(s) source, {dt:.1f} s")
    time.sleep(PAUSE)

(RESULTS / "provenance05.json").write_text(
    json.dumps(prov, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\nresults/provenance05.json  ({len(prov['genes'])} genes)")
