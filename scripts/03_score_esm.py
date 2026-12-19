"""Scoring zero-shot ESM-2 par log-odds masque (masked marginals).

Principe. ESM-2 est entraine a reconstituer des acides amines masques dans des
sequences naturelles. Pour scorer un variant p.Xaa<pos>Yaa, on masque la position
<pos> dans la sequence sauvage, on fait une passe avant, et on lit la distribution
predite sur les 20 acides amines a cette position :

    score = log p(mutant | contexte) - log p(sauvage | contexte)

Un score tres negatif = « ce residu n'apparait pour ainsi dire jamais ici dans la
nature », donc position contrainte et substitution inattendue. Aucune etiquette
clinique n'intervient : ESM-2 n'a jamais vu ClinVar.

Astuce de cout : une seule passe masquee par position donne les 20 scores de cette
position d'un coup. On regroupe donc les variants par (gene, position).

Proteines longues. ESM-2 a ete entraine sur des fenetres de 1022 residus. Pour les
proteines plus longues (BRCA2 3418 aa, ATM 3056 aa, APC 2843 aa) on extrait une
fenetre de 1022 residus centree sur la position mutee, comme le fait ProteinGym.
La fenetre reellement utilisee est enregistree pour chaque position.

Usage :
    python -I scripts/03_score_esm.py --model facebook/esm2_t33_650M_UR50D
    python -I scripts/03_score_esm.py --model facebook/esm2_t36_3B_UR50D
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import pandas as pd
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

PROCESSED = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

MAX_RESIDUES = 1022  # fenetre d'entrainement d'ESM-2, hors tokens <cls>/<eos>
AA20 = "ACDEFGHIKLMNPQRSTVWY"


def window_for(seq: str, pos: int) -> tuple[str, int]:
    """Fenetre de <=1022 residus centree sur pos (1-based). Rend (sous-sequence,
    position de la mutation dans cette sous-sequence, 1-based)."""
    n = len(seq)
    if n <= MAX_RESIDUES:
        return seq, pos
    half = MAX_RESIDUES // 2
    start = max(0, min(pos - 1 - half, n - MAX_RESIDUES))  # 0-based
    return seq[start:start + MAX_RESIDUES], pos - start


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="facebook/esm2_t33_650M_UR50D")
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    short = args.model.split("/")[-1]

    if not torch.cuda.is_available():
        sys.exit("CUDA indisponible : lancer d'abord scripts/00_check_gpu.py")
    device = "cuda"

    seqs = json.loads((ROOT / "data" / "uniprot" / "sequences.json").read_text())
    labeled = pd.read_csv(PROCESSED / "variants.csv")
    vus = pd.read_csv(PROCESSED / "vus.csv")
    allv = pd.concat([labeled, vus], ignore_index=True)

    # Toutes les positions a scorer, dedupliquees.
    positions = sorted({(r.gene, int(r.pos)) for r in allv.itertuples()})
    print(f"Modele      : {args.model}")
    print(f"Variants    : {len(labeled):,} etiquetes + {len(vus):,} VUS")
    print(f"Positions   : {len(positions):,} passes masquees a faire")

    print("Chargement du modele...")
    tok = AutoTokenizer.from_pretrained(args.model)
    model = EsmForMaskedLM.from_pretrained(args.model, dtype=torch.float16).to(device)
    model.eval()
    mem = torch.cuda.memory_allocated() / 1024**3
    print(f"  poids en VRAM : {mem:.2f} Gio (fp16)")

    aa_ids = {a: tok.convert_tokens_to_ids(a) for a in AA20}
    mask_id = tok.mask_token_id

    # table position -> {aa: logprob}, plus l'entropie de la distribution
    logprobs: dict[tuple[str, int], dict] = {}
    t0 = time.perf_counter()

    with torch.inference_mode():
        for bstart in range(0, len(positions), args.batch_size):
            batch = positions[bstart:bstart + args.batch_size]
            texts, mask_idx = [], []
            for gene, pos in batch:
                sub, subpos = window_for(seqs[gene]["sequence"], pos)
                texts.append(" ".join(sub))
                mask_idx.append(subpos)  # +1 pour <cls> -> index token = subpos
            enc = tok(texts, return_tensors="pt", padding=True).to(device)
            ids = enc["input_ids"].clone()
            for i, mi in enumerate(mask_idx):
                ids[i, mi] = mask_id
            out = model(input_ids=ids, attention_mask=enc["attention_mask"]).logits
            for i, (gene, pos) in enumerate(batch):
                lp = torch.log_softmax(out[i, mask_idx[i]].float(), dim=-1)
                sub20 = torch.tensor([lp[aa_ids[a]] for a in AA20])
                # entropie sur les 20 AA renormalises : mesure la contrainte de la
                # position, independamment de quelle substitution est consideree
                p = torch.softmax(sub20, dim=-1)
                ent = float(-(p * torch.log(p + 1e-12)).sum())
                logprobs[(gene, pos)] = {
                    "lp": {a: float(lp[aa_ids[a]]) for a in AA20},
                    "entropy": ent,
                }
            done = bstart + len(batch)
            if done % 200 < args.batch_size:
                el = time.perf_counter() - t0
                print(f"\r  {done:,}/{len(positions):,} positions  "
                      f"({done/el:.1f} pos/s, VRAM pic "
                      f"{torch.cuda.max_memory_allocated()/1024**3:.1f} Gio)",
                      end="", flush=True)

    elapsed = time.perf_counter() - t0
    print(f"\n  termine en {elapsed:.0f} s "
          f"({len(positions)/elapsed:.1f} positions/s)")

    def score_frame(df: pd.DataFrame) -> pd.DataFrame:
        out = df.copy()
        esm, ent, lp_wt, lp_mut = [], [], [], []
        for r in df.itertuples():
            d = logprobs[(r.gene, int(r.pos))]
            a, b = d["lp"][r.wt], d["lp"][r.mut]
            lp_wt.append(a)
            lp_mut.append(b)
            esm.append(b - a)
            ent.append(d["entropy"])
        out[f"esm_logodds"] = esm
        out[f"esm_pos_entropy"] = ent
        out["esm_lp_wt"] = lp_wt
        out["esm_lp_mut"] = lp_mut
        return out

    sl = score_frame(labeled)
    sv = score_frame(vus)
    sl.to_csv(PROCESSED / f"scores_{short}_labeled.csv", index=False)
    sv.to_csv(PROCESSED / f"scores_{short}_vus.csv", index=False)

    meta = {
        "model": args.model,
        "dtype": "float16",
        "seed": args.seed,
        "batch_size": args.batch_size,
        "scoring": "masked marginals: log p(mut) - log p(wt), position masquee",
        "window_max_residues": MAX_RESIDUES,
        "n_positions_scored": len(positions),
        "n_labeled": int(len(sl)),
        "n_vus": int(len(sv)),
        "elapsed_seconds": round(elapsed, 1),
        "positions_per_second": round(len(positions) / elapsed, 2),
        "weights_vram_GiB": round(mem, 3),
        "peak_vram_GiB": round(torch.cuda.max_memory_allocated() / 1024**3, 3),
        "torch": torch.__version__,
        "device": torch.cuda.get_device_name(0),
        "windowed_genes": sorted({g for g, _ in positions
                                  if len(seqs[g]["sequence"]) > MAX_RESIDUES}),
    }
    (RESULTS / f"scoring_{short}.json").write_text(json.dumps(meta, indent=2))
    print(f"\nVRAM pic : {meta['peak_vram_GiB']} Gio")
    print(f"Genes fenetres (>{MAX_RESIDUES} aa) : {meta['windowed_genes']}")
    print(f"Scores -> data/processed/scores_{short}_labeled.csv")


if __name__ == "__main__":
    main()
