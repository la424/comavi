#!/usr/bin/env python3
"""PyTorch MPS/CPU worker (venv-open-ddg) for Workstream 1 IDR Layers 1b (AIUPred) and 3 (ESM-2).

Runs strictly read-only against canonical sequences and IDR variant lists prepared by
scripts/build_chd_idr_annotations.py, caching deterministic results to JSON.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import torch

REPO = Path(__file__).resolve().parents[1]
REF_DIR = REPO / "inputs" / "chd" / "idr_refs"
AIUPRED_SRC = REF_DIR / "_aiupred_src"


def run_aiupred(seq_json: Path, out_json: Path) -> None:
    seqs: dict[str, dict] = json.loads(seq_json.read_text(encoding="utf-8"))
    sys.path.insert(0, str(AIUPRED_SRC))
    from aiupred import AIUPred  # noqa: E402

    # Try MPS/auto first; fall back cleanly to CPU if MPS encounters unsupported op
    try:
        predictor = AIUPred(force_cpu=False)
        dev_used = str(getattr(predictor, "device", "auto"))
    except Exception:
        predictor = AIUPred(force_cpu=True)
        dev_used = "cpu"

    results = {}
    t0 = time.time()
    for gene, info in sorted(seqs.items()):
        seq = info["sequence"]
        try:
            scores = predictor.predict_disorder(seq)
        except Exception:
            predictor = AIUPred(force_cpu=True)
            dev_used = "cpu"
            scores = predictor.predict_disorder(seq)
        sc_list = [round(float(x), 5) for x in scores]
        assert len(sc_list) == len(seq), f"AIUPred length mismatch on {gene}: {len(sc_list)} != {len(seq)}"
        results[gene] = {
            "uniprot": info["uniprot"],
            "length": len(seq),
            "device": dev_used,
            "scores": sc_list,
        }
        n_ge50 = sum(x >= 0.50 for x in sc_list)
        print(f"  [AIUPred] {gene:8s} ({len(seq):4d} aa): >=0.50 = {n_ge50:4d} ({100*n_ge50/len(seq):5.1f}%)", flush=True)

    payload = {
        "model": "doszilab/AIUPred (disorder)",
        "device": dev_used,
        "elapsed_s": round(time.time() - t0, 2),
        "genes": results,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} in {payload['elapsed_s']:.1f}s (device={dev_used})", flush=True)


def _centered_window(seq: str, pos_1based: int, max_len: int = 1022) -> tuple[str, int]:
    """Return (window_seq, 0-based index of pos inside window_seq)."""
    L = len(seq)
    idx0 = pos_1based - 1
    if L <= max_len:
        return seq, idx0
    half = max_len // 2
    start = max(0, idx0 - half)
    end = start + max_len
    if end > L:
        end = L
        start = L - max_len
    return seq[start:end], idx0 - start


def run_esm2(seq_json: Path, variants_json: Path, out_json: Path, model_name: str = "esm2_t33_650M_UR50D") -> None:
    seqs: dict[str, dict] = json.loads(seq_json.read_text(encoding="utf-8"))
    variants: list[dict] = json.loads(variants_json.read_text(encoding="utf-8"))

    # Load existing cache if present (resumable)
    cache: dict[str, dict] = {}
    if out_json.exists():
        try:
            old = json.loads(out_json.read_text(encoding="utf-8"))
            if old.get("model") == model_name:
                cache = old.get("scores", {})
        except Exception:
            cache = {}

    # Group uncached variants by (gene, pos_1based) so each unique site needs only ONE forward pass!
    todo_by_site: dict[tuple[str, int], list[dict]] = {}
    for v in variants:
        key = f"{v['gene']}:{v['ref']}{v['pos']}{v['alt']}"
        if key not in cache:
            todo_by_site.setdefault((v["gene"], int(v["pos"])), []).append(v)

    if not todo_by_site:
        print(f"ESM-2 cache already complete ({len(cache)} variants) in {out_json}", flush=True)
        return

    import esm  # noqa: E402

    device = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
    print(f"Loading {model_name} on {device} for {len(todo_by_site)} unique IDR positions...", flush=True)
    t0 = time.time()
    model, alphabet = getattr(esm.pretrained, model_name)()
    model = model.eval().to(device)
    batch_converter = alphabet.get_batch_converter()
    mask_idx = alphabet.mask_idx

    done = 0
    with torch.no_grad():
        for (gene, pos), site_vars in sorted(todo_by_site.items()):
            seq = seqs[gene]["sequence"]
            win_seq, local_idx0 = _centered_window(seq, pos, max_len=1022)
            assert win_seq[local_idx0] == site_vars[0]["ref"], (
                f"Ref mismatch on {gene} pos {pos}: seq={win_seq[local_idx0]} vs {site_vars[0]['ref']}"
            )
            _, _, toks = batch_converter([(f"{gene}_{pos}", win_seq)])
            toks = toks.to(device)
            # Token 0 is <cls>, so residue local_idx0 is at token index local_idx0 + 1
            tok_pos = local_idx0 + 1
            toks[0, tok_pos] = mask_idx
            logits = model(toks, repr_layers=[], return_contacts=False)["logits"][0, tok_pos]
            log_probs = torch.log_softmax(logits.float(), dim=-1).cpu()
            for v in site_vars:
                ref_id = alphabet.get_idx(v["ref"])
                alt_id = alphabet.get_idx(v["alt"])
                llr = float(log_probs[alt_id] - log_probs[ref_id])
                key = f"{gene}:{v['ref']}{pos}{v['alt']}"
                cache[key] = {
                    "gene": gene,
                    "pos": pos,
                    "ref": v["ref"],
                    "alt": v["alt"],
                    "esm2_llr": round(llr, 5),
                    "window_len": len(win_seq),
                }
            done += 1
            if done % 25 == 0 or done == len(todo_by_site):
                print(f"  [ESM-2] {done}/{len(todo_by_site)} sites scored ({time.time()-t0:.1f}s)", flush=True)

    payload = {
        "model": model_name,
        "device": str(device),
        "window_max_aa": 1022,
        "scoring_mode": "masked_marginal_deterministic_eval",
        "elapsed_s": round(time.time() - t0, 2),
        "n_scored": len(cache),
        "scores": cache,
    }
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} ({len(cache)} variant LLRs in {payload['elapsed_s']:.1f}s)", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("aiupred")
    p1.add_argument("--seqs", type=Path, required=True)
    p1.add_argument("--out", type=Path, required=True)
    p2 = sub.add_parser("esm2")
    p2.add_argument("--seqs", type=Path, required=True)
    p2.add_argument("--variants", type=Path, required=True)
    p2.add_argument("--out", type=Path, required=True)
    p2.add_argument("--model", default="esm2_t33_650M_UR50D")
    args = ap.parse_args()
    if args.cmd == "aiupred":
        run_aiupred(args.seqs, args.out)
    elif args.cmd == "esm2":
        run_esm2(args.seqs, args.variants, args.out, model_name=args.model)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
