#!/usr/bin/env python3
"""Isolated sidecar worker for MIT-licensed ThermoMPNN and StaB-ddG inference.

Executed inside a dedicated PyTorch environment (e.g. ``venv-open-ddg``) so core
COMAVI remains lightweight and PyTorch-free.

Sign convention (strictly enforced on all 3 modes):
  - Positive ΔΔG (> 0) = destabilizing (matching COMAVI and FoldX 5.1).

Supported modes (via JSON request):
  - ``thermompnn_fold``: ThermoMPNN (``thermoMPNN_default.pt``) single-chain folding ΔΔG.
  - ``stabddg_fold``:    StaB-ddG (``stability_finetuned.pt``) monomer or complex folding ΔΔG.
  - ``stabddg_bind``:    StaB-ddG (``stabddg.pt``) protein-protein binding ΔΔG.
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import sys
import tempfile
import time
from typing import Any

import numpy as np
import torch


def _select_device(requested: str, *, mode: str) -> torch.device:
    req = (requested or "auto").strip().lower()
    if req == "auto":
        # ThermoMPNN is ~0.15s on CPU and incurs Metal JIT overhead on single calls;
        # StaB-ddG (20 MC samples) gets ~2.4x speedup on Apple Silicon MPS / CUDA.
        if mode == "thermompnn_fold":
            return torch.device("cuda" if torch.cuda.is_available() else "cpu")
        if torch.cuda.is_available():
            return torch.device("cuda")
        if getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available():
            return torch.device("mps")
        return torch.device("cpu")
    if req == "cuda" and not torch.cuda.is_available():
        return torch.device("cpu")
    if req == "mps" and not (getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available()):
        return torch.device("cpu")
    return torch.device(req)


def _seed_all(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def _clean_pdb_for_chains(src_pdb: pathlib.Path, dst_pdb: pathlib.Path, chains: set[str] | None) -> pathlib.Path:
    """Copy clean ATOM records (converting MSE->MET, keeping altloc ' '/'A') for selected chains."""
    out_lines: list[str] = []
    for raw in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw
        if line.startswith("ENDMDL"):
            break
        if line[:6] == "HETATM" and line[17:20] == "MSE":
            line = "ATOM  " + line[6:17] + "MET" + line[20:]
        if not line.startswith("ATOM"):
            continue
        if len(line) < 54:
            continue
        ch = line[21]
        if chains is not None and ch not in chains:
            continue
        if line[16] not in (" ", "A"):
            continue
        out_lines.append(line[:16] + " " + line[17:])
    dst_pdb.write_text("\n".join(out_lines) + "\nEND\n", encoding="utf-8")
    return dst_pdb


def _build_mut_seq_matrix(
    parsed_struct: dict[str, Any],
    mutations: list[dict[str, Any]],
    *,
    alphabet: str = "ACDEFGHIKLMNPQRSTVWYX",
) -> np.ndarray:
    """Build StaB-ddG integer sequence matrix verifying WT amino acid at every mapped 1-based index."""
    chain_offset: dict[str, int] = {}
    offset = 0
    for key, val in parsed_struct.items():
        if key.startswith("seq_chain_"):
            chain_offset[key.split("_")[-1]] = offset
            offset += len(val)

    wt_full = list(parsed_struct["seq"])
    rows: list[np.ndarray] = []
    for m in mutations:
        mut_seq = list(wt_full)
        ch = str(m["chain_id"])
        wt_aa = str(m["ref_aa"]).upper()
        alt_aa = str(m["alt_aa"]).upper()
        seq_idx_1 = int(m["seq_index_1based"])
        if ch in chain_offset:
            pos0 = chain_offset[ch] + seq_idx_1 - 1
            if pos0 < 0 or pos0 >= len(mut_seq):
                raise IndexError(f"Mapped position {pos0} out of range for chain {ch} (len={len(mut_seq)})")
            if mut_seq[pos0] != wt_aa:
                raise ValueError(
                    f"WT mismatch in StaB-ddG sequence at {ch}:{m.get('pdb_position')} "
                    f"(mapped 1-based idx {seq_idx_1}): expected {wt_aa}, found {mut_seq[pos0]}"
                )
            mut_seq[pos0] = alt_aa
        clean = [a if a in alphabet else "X" for a in mut_seq]
        rows.append(np.asarray([alphabet.index(a) for a in clean], dtype=np.int64))
    return np.vstack(rows)


def _run_thermompnn_fold(req: dict[str, Any], models_dir: pathlib.Path, device: torch.device) -> dict[str, Any]:
    tdir = models_dir / "ThermoMPNN"
    if str(tdir) not in sys.path:
        sys.path.insert(0, str(tdir))
    if str(tdir / "analysis") not in sys.path:
        sys.path.insert(0, str(tdir / "analysis"))

    from omegaconf import OmegaConf
    from datasets import Mutation
    from protein_mpnn_utils import alt_parse_PDB
    from transfer_model import TransferModel

    ckpt_path = pathlib.Path(req.get("checkpoint") or (tdir / "models" / "thermoMPNN_default.pt"))
    pdb_path = pathlib.Path(req["pdb_path"])
    chain_id = str(req["chain_id"])
    mutations = list(req["mutations"])

    cfg = OmegaConf.create({
        "platform": {"thermompnn_dir": str(tdir)},
        "model": {
            "hidden_dims": [64, 32],
            "subtract_mut": True,
            "num_final_layers": 2,
            "freeze_weights": True,
            "load_pretrained": True,
            "lightattn": True,
            "lr_schedule": True,
        },
    })
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    state = ckpt["state_dict"] if isinstance(ckpt, dict) and "state_dict" in ckpt else ckpt
    clean_state = {k[6:] if k.startswith("model.") else k: v for k, v in state.items()}

    t0 = time.perf_counter()
    model = TransferModel(cfg)
    model.load_state_dict(clean_state, strict=False)
    model = model.eval().to(device)

    with tempfile.TemporaryDirectory(prefix="comavi_tmpnn_") as tmp:
        clean_pdb = _clean_pdb_for_chains(pdb_path, pathlib.Path(tmp) / f"{pdb_path.stem}_{chain_id}.pdb", {chain_id})
        mut_pdb = alt_parse_PDB(str(clean_pdb), [chain_id])
        seq = mut_pdb[0][f"seq_chain_{chain_id}"]
        mut_objs = []
        for m in mutations:
            idx0 = int(m["seq_index_0based"])
            wt_aa = str(m["ref_aa"]).upper()
            alt_aa = str(m["alt_aa"]).upper()
            if idx0 < 0 or idx0 >= len(seq) or seq[idx0] != wt_aa:
                raise ValueError(
                    f"WT mismatch in ThermoMPNN at {chain_id}:{m.get('pdb_position')} "
                    f"(0-based idx {idx0}): expected {wt_aa}, found {seq[idx0] if 0 <= idx0 < len(seq) else 'OOB'}"
                )
            mut_objs.append(
                Mutation(position=idx0, wildtype=wt_aa, mutation=alt_aa, ddG=None, pdb=mut_pdb[0]["name"])
            )

        with torch.no_grad():
            preds, _ = model(mut_pdb, mut_objs)
            if device.type == "cuda":
                torch.cuda.synchronize()
            elif device.type == "mps":
                torch.mps.synchronize()

    elapsed = time.perf_counter() - t0
    results = []
    for m, out in zip(mutations, preds):
        results.append({
            "id": m.get("id"),
            "ddg": round(float(out["ddG"].detach().cpu().item()), 6),
        })
    del model, preds
    if device.type == "cuda":
        torch.cuda.empty_cache()
    elif device.type == "mps":
        torch.mps.empty_cache()
    return {
        "mode": "thermompnn_fold",
        "device": str(device),
        "checkpoint": str(ckpt_path),
        "elapsed_s": round(elapsed, 4),
        "results": results,
    }


def _load_stabddg_model(ckpt_path: pathlib.Path, *, models_dir: pathlib.Path, device: torch.device, noise_level: float = 0.1):
    sdir = models_dir / "StaB-ddG"
    if str(sdir) not in sys.path:
        sys.path.insert(0, str(sdir))
    from stabddg.mpnn_utils import ProteinMPNN
    from stabddg.model import StaBddG

    pmpnn = ProteinMPNN(
        node_features=128,
        edge_features=128,
        hidden_dim=128,
        num_encoder_layers=3,
        num_decoder_layers=3,
        k_neighbors=48,
        dropout=0.0,
        augment_eps=0.0,
    )
    ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    state = ckpt["model_state_dict"] if isinstance(ckpt, dict) and "model_state_dict" in ckpt else ckpt
    pmpnn.load_state_dict(state)
    model = StaBddG(pmpnn=pmpnn, use_antithetic_variates=True, noise_level=noise_level, device=device)
    return model.to(device).eval()


def _run_stabddg_fold(req: dict[str, Any], models_dir: pathlib.Path, device: torch.device) -> dict[str, Any]:
    sdir = models_dir / "StaB-ddG"
    if str(sdir) not in sys.path:
        sys.path.insert(0, str(sdir))
    from stabddg.mpnn_utils import parse_PDB

    ckpt_path = pathlib.Path(req.get("checkpoint") or (sdir / "model_ckpts" / "stability_finetuned.pt"))
    pdb_path = pathlib.Path(req["pdb_path"])
    chains = req.get("chains")
    chain_set = set(chains) if chains else None
    mutations = list(req["mutations"])
    mc_samples = int(req.get("mc_samples", 20))
    seed = int(req.get("seed", 42))
    batch_size = int(req.get("batch_size", 10000))

    _seed_all(seed)
    t0 = time.perf_counter()
    model = _load_stabddg_model(ckpt_path, models_dir=models_dir, device=device)

    with tempfile.TemporaryDirectory(prefix="comavi_stabfold_") as tmp:
        clean_pdb = _clean_pdb_for_chains(pdb_path, pathlib.Path(tmp) / f"{pdb_path.stem}.pdb", chain_set)
        parsed_list = parse_PDB(str(clean_pdb))
        if not parsed_list:
            raise RuntimeError(f"parse_PDB returned empty structure for {pdb_path}")
        struct = parsed_list[0]
        all_chains = [k.split("_")[-1] for k in struct.keys() if k.startswith("seq_chain_")]
        struct["masked_list"] = all_chains
        struct["visible_list"] = []

        mut_mat = torch.from_numpy(_build_mut_seq_matrix(struct, mutations).copy()).to(device)
        N, L = mut_mat.shape
        if device.type == "mps" and L > 1500:
            torch.mps.empty_cache()
            return _run_stabddg_fold(req, models_dir, torch.device("cpu"))
        budget = min(batch_size, 2500) if device.type == "mps" else batch_size
        M = max(1, budget // max(1, L))

        ens = []
        try:
            with torch.no_grad():
                for _ in range(mc_samples):
                    chunks = []
                    for start in range(0, N, M):
                        end = min(N, start + M)
                        chunks.append(model.folding_ddG(struct, mut_mat[start:end]).detach().cpu())
                    ens.append(torch.cat(chunks).reshape(-1))
                # Negate log-likelihood delta so positive = destabilizing (COMAVI/FoldX convention)
                pred_mean = -1.0 * torch.stack(ens, dim=0).mean(dim=0)
                pred_sd = torch.stack(ens, dim=0).std(dim=0) if mc_samples >= 2 else torch.zeros_like(pred_mean)
                if device.type == "cuda":
                    torch.cuda.synchronize()
                elif device.type == "mps":
                    torch.mps.synchronize()
            del model, mut_mat, ens
            if device.type == "cuda":
                torch.cuda.empty_cache()
            elif device.type == "mps":
                torch.mps.empty_cache()
        except RuntimeError:
            if device.type == "mps":
                torch.mps.empty_cache()
                return _run_stabddg_fold(req, models_dir, torch.device("cpu"))
            raise

    elapsed = time.perf_counter() - t0
    results = [
        {
            "id": m.get("id"),
            "ddg": round(float(pred_mean[i].item()), 6),
            "mc_sd": round(float(pred_sd[i].item()), 6),
        }
        for i, m in enumerate(mutations)
    ]
    return {
        "mode": "stabddg_fold",
        "device": str(device),
        "checkpoint": str(ckpt_path),
        "mc_samples": mc_samples,
        "seed": seed,
        "elapsed_s": round(elapsed, 4),
        "results": results,
    }


def _run_stabddg_bind(req: dict[str, Any], models_dir: pathlib.Path, device: torch.device) -> dict[str, Any]:
    sdir = models_dir / "StaB-ddG"
    if str(sdir) not in sys.path:
        sys.path.insert(0, str(sdir))
    from stabddg.mpnn_utils import parse_PDB

    ckpt_path = pathlib.Path(req.get("checkpoint") or (sdir / "model_ckpts" / "stabddg.pt"))
    pdb_path = pathlib.Path(req["pdb_path"])
    group1 = list(req["group1_chains"])
    group2 = list(req["group2_chains"])
    mutations = list(req["mutations"])
    mc_samples = int(req.get("mc_samples", 20))
    seed = int(req.get("seed", 42))
    batch_size = int(req.get("batch_size", 10000))

    _seed_all(seed)
    t0 = time.perf_counter()
    model = _load_stabddg_model(ckpt_path, models_dir=models_dir, device=device)

    with tempfile.TemporaryDirectory(prefix="comavi_stabbind_") as tmp:
        tdir = pathlib.Path(tmp)
        c_pdb = _clean_pdb_for_chains(pdb_path, tdir / "complex.pdb", set(group1) | set(group2))
        b1_pdb = _clean_pdb_for_chains(pdb_path, tdir / "binder1.pdb", set(group1))
        b2_pdb = _clean_pdb_for_chains(pdb_path, tdir / "binder2.pdb", set(group2))

        def _prep(p: pathlib.Path) -> dict[str, Any]:
            d = parse_PDB(str(p))[0]
            chs = [k.split("_")[-1] for k in d.keys() if k.startswith("seq_chain_")]
            d["masked_list"] = chs
            d["visible_list"] = []
            return d

        c_struct, b1_struct, b2_struct = _prep(c_pdb), _prep(b1_pdb), _prep(b2_pdb)
        cm = torch.from_numpy(_build_mut_seq_matrix(c_struct, mutations).copy()).to(device)
        b1m = torch.from_numpy(_build_mut_seq_matrix(b1_struct, mutations).copy()).to(device)
        b2m = torch.from_numpy(_build_mut_seq_matrix(b2_struct, mutations).copy()).to(device)

        N, L = cm.shape
        budget = min(batch_size, 2500) if device.type == "mps" else batch_size
        M = max(1, budget // max(1, L))

        ens = []
        try:
            with torch.no_grad():
                for _ in range(mc_samples):
                    chunks = []
                    for start in range(0, N, M):
                        end = min(N, start + M)
                        chunks.append(
                            model(c_struct, b1_struct, b2_struct, cm[start:end], b1m[start:end], b2m[start:end])
                            .detach()
                            .cpu()
                        )
                    ens.append(torch.cat(chunks).reshape(-1))
                    if device.type == "mps":
                        torch.mps.synchronize()
                # Upstream run_stabddg.py line 37 convention: * -1 so positive = destabilizing
                pred_mean = -1.0 * torch.stack(ens, dim=0).mean(dim=0)
                pred_sd = torch.stack(ens, dim=0).std(dim=0) if mc_samples >= 2 else torch.zeros_like(pred_mean)
                if device.type == "cuda":
                    torch.cuda.synchronize()
            del model, cm, b1m, b2m, ens
            if device.type == "cuda":
                torch.cuda.empty_cache()
            elif device.type == "mps":
                torch.mps.empty_cache()
        except RuntimeError:
            if device.type == "mps":
                torch.mps.empty_cache()
                return _run_stabddg_bind(req, models_dir, torch.device("cpu"))
            raise

    elapsed = time.perf_counter() - t0
    results = [
        {
            "id": m.get("id"),
            "ddg": round(float(pred_mean[i].item()), 6),
            "mc_sd": round(float(pred_sd[i].item()), 6),
        }
        for i, m in enumerate(mutations)
    ]
    return {
        "mode": "stabddg_bind",
        "device": str(device),
        "checkpoint": str(ckpt_path),
        "mc_samples": mc_samples,
        "seed": seed,
        "elapsed_s": round(elapsed, 4),
        "results": results,
    }


def execute_worker_payload(
    payload: dict[str, Any],
    *,
    default_models_dir: pathlib.Path | str | None = None,
) -> dict[str, Any]:
    """Execute a ThermoMPNN/StaB-ddG worker payload in-process and return plain JSON-safe data.

    Device policy: selects best available accelerator (`cuda` -> `mps` -> `cpu`), keeping the
    `L > 1500` CPU fallback strictly on Apple Silicon `mps` (never throttling `cuda`).
    Always detaches/transfers scalars to plain Python floats/dicts before returning (ZeroGPU-safe).
    """

    if default_models_dir is None:
        fallback_models = pathlib.Path(
            os.environ.get("COMAVI_MODELS_DIR", "").strip() or (pathlib.Path.home() / ".comavi" / "models")
        ).expanduser()
    else:
        fallback_models = pathlib.Path(default_models_dir).expanduser()

    mode = str(payload["mode"]).strip().lower()
    models_dir = pathlib.Path(payload.get("models_dir") or fallback_models).expanduser().resolve()
    device = _select_device(str(payload.get("device", "auto")), mode=mode)

    if mode == "thermompnn_fold":
        return _run_thermompnn_fold(payload, models_dir, device)
    if mode == "stabddg_fold":
        return _run_stabddg_fold(payload, models_dir, device)
    if mode == "stabddg_bind":
        return _run_stabddg_bind(payload, models_dir, device)
    raise ValueError(f"Unsupported worker mode: {mode!r}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="COMAVI isolated sidecar worker for ThermoMPNN & StaB-ddG.")
    ap.add_argument("--request", type=pathlib.Path, required=True, help="JSON request file")
    ap.add_argument("--response", type=pathlib.Path, required=True, help="JSON response output file")
    default_models_dir = pathlib.Path(
        os.environ.get("COMAVI_MODELS_DIR", "").strip() or (pathlib.Path.home() / ".comavi" / "models")
    ).expanduser()
    ap.add_argument(
        "--models-dir",
        type=pathlib.Path,
        default=default_models_dir,
        help="Root directory containing ThermoMPNN/ and StaB-ddG/ repositories (defaults to COMAVI_MODELS_DIR or ~/.comavi/models)",
    )
    args = ap.parse_args(argv)

    req = json.loads(args.request.read_text(encoding="utf-8"))
    resp = execute_worker_payload(req, default_models_dir=args.models_dir)

    args.response.parent.mkdir(parents=True, exist_ok=True)
    args.response.write_text(json.dumps(resp, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
