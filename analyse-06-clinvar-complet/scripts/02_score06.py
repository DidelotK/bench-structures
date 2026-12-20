"""Score ESM-2 en log-odds masque sur toutes les positions de ClinVar >= 2 etoiles.

Point de reprise du paragraphe 7 de QUESTION-06.md : le cache est ecrit par lot de
positions et une reprise ne rescore pas ce qui est deja la.

Fenetre de 1022 residus centree sur la position mutee (convention ProteinGym), comme
scripts/03_score_esm.py du rapport 01. La fenetre reelle est enregistree.
"""
import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths06 import AA, MAX_RESIDUES, PROCESSED, PROTEOME, RESULTS, SCORES  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--model", default="facebook/esm2_t33_650M_UR50D")
ap.add_argument("--batch-size", type=int, default=8)
ap.add_argument("--lot", type=int, default=4000, help="positions par fichier de cache")
a = ap.parse_args()
court = a.model.split("/")[-1]
dossier = SCORES / court
dossier.mkdir(parents=True, exist_ok=True)

seqs = json.load(gzip.open(PROTEOME / "sequences.json.gz", "rt", encoding="utf-8"))
get = lambda g: (seqs[g]["sequence"] if isinstance(seqs.get(g), dict) else seqs.get(g))
paires = json.loads(gzip.open(PROCESSED / "positions06.json.gz", "rt",
                              encoding="utf-8").read())
print(f"{len(paires)} positions a scorer, modele {court}")


def fenetre(seq, pos):
    if len(seq) <= MAX_RESIDUES:
        return seq, pos, 0
    d = max(0, min(pos - MAX_RESIDUES // 2 - 1, len(seq) - MAX_RESIDUES))
    return seq[d:d + MAX_RESIDUES], pos - d, d


lots = [paires[i:i + a.lot] for i in range(0, len(paires), a.lot)]
restants = [(k, l) for k, l in enumerate(lots)
            if not (dossier / f"lot_{k:04d}.json.gz").exists()]
print(f"{len(lots)} lots, {len(lots) - len(restants)} deja en cache, "
      f"{len(restants)} a faire")

if restants:
    tok = AutoTokenizer.from_pretrained(a.model)
    mod = EsmForMaskedLM.from_pretrained(a.model, dtype=torch.float16).cuda().eval()
    ids_aa = torch.tensor([tok.convert_tokens_to_ids(c) for c in AA], device="cuda")
    t0, faits = time.perf_counter(), 0
    for k, lot in restants:
        out = {}
        for i0 in range(0, len(lot), a.batch_size):
            tranche = lot[i0:i0 + a.batch_size]
            prep = []
            for g, p in tranche:
                s = get(g)
                sub, sp, dec = fenetre(s, int(p))
                prep.append((g, int(p), sub, sp, dec))
            textes = [" ".join(x[2]) for x in prep]
            enc = tok(textes, return_tensors="pt", padding=True).to("cuda")
            for j, (_, _, _, sp, _) in enumerate(prep):
                enc["input_ids"][j, sp] = tok.mask_token_id
            with torch.inference_mode():
                logits = mod(**enc).logits
            for j, (g, p, _, sp, dec) in enumerate(prep):
                lp = torch.log_softmax(logits[j, sp].float(), dim=-1)[ids_aa]
                out[f"{g}:{p}"] = {
                    "lp": [round(float(x), 6) for x in lp.cpu()],
                    "decalage_fenetre": dec,
                }
            faits += len(tranche)
        with gzip.open(dossier / f"lot_{k:04d}.json.gz", "wt", encoding="utf-8") as fh:
            json.dump(out, fh)
        dt = time.perf_counter() - t0
        reste = (len(restants) * a.lot - faits) / max(faits / dt, 1e-9)
        print(f"  lot {k:4d}/{len(lots)}  {faits:6d} positions  {faits / dt:5.1f} pos/s  "
              f"reste ~{reste / 60:4.1f} min", flush=True)
    print(f"\n{faits} positions en {(time.perf_counter() - t0) / 60:.1f} min  "
          f"VRAM max {torch.cuda.max_memory_allocated() / 1024**3:.1f} Gio")

(RESULTS / f"scoring06_{court}.json").write_text(json.dumps({
    "modele": a.model, "n_positions": len(paires), "n_lots": len(lots),
    "fenetre_max_residus": MAX_RESIDUES, "batch_size": a.batch_size,
    "alphabet": AA,
}, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"results/scoring06_{court}.json")
