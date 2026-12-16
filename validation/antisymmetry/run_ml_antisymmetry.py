#!/usr/bin/env python3
"""CPU-only, resumable 146-call ThermoMPNN + StaB-ddG antisymmetry runner.

Writes ONLY inside /Users/lukearnce/Desktop/ml_antisym_local/.
Reads COMAVI repo, backend modules, checkpoints, and structures strictly READ-ONLY.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import Any

import torch

REPO_ROOT = Path("/Users/lukearnce/Documents/comavi-isds-release/comavi")
INPUT_CSV = REPO_ROOT / "validation" / "antisymmetry" / "out" / "foldx_antisymmetry_63.csv"
MUTANT_STRUCT_DIR = REPO_ROOT / "validation" / "antisymmetry" / "out" / "structures"
OUT_DIR = Path("/Users/lukearnce/Desktop/ml_antisym_local")
RESULTS_JSONL = OUT_DIR / "results.jsonl"
LOG_FILE = OUT_DIR / "run.log"


class _TeeStream:
    """Line-flushed tee to both stdout/stderr and run.log."""

    def __init__(self, primary, log_fh) -> None:
        self._primary = primary
        self._log_fh = log_fh

    def write(self, data: str) -> int:
        n = self._primary.write(data)
        self._primary.flush()
        self._log_fh.write(data)
        self._log_fh.flush()
        return n

    def flush(self) -> None:
        self._primary.flush()
        self._log_fh.flush()

    def isatty(self) -> bool:
        return False

sys.path.insert(0, str(REPO_ROOT / "src"))

from comavi import paths as cpaths  # noqa: E402
from comavi.backends._open_ddg_worker import (  # noqa: E402
    _build_mut_seq_matrix,
    _clean_pdb_for_chains,
    _load_stabddg_model,
    _seed_all,
)
from comavi.backends.stab_ddg import (  # noqa: E402
    calibrate_open_mit_ddg,
    map_pdb_resseq_to_seq_index,
    verify_pinned_checkpoints,
)

# Exact system definitions matching run_foldx_antisymmetry.py & run_open_benchmark.py
SYSTEM_SPECS: dict[str, dict[str, Any]] = {
    "BRCA1 BRCT": {
        "structure": "1JNX_processed.pdb",
        "axis": "Monomer fold",
        "axis_key": "monomer_folding",
        "fold_chains": ["X"],
        "group1": None,
        "group2": None,
    },
    "Barnase-barstar": {
        "structure": "1BRS.pdb",
        "axis": "Binding",
        "axis_key": "protein_protein_binding",
        "fold_chains": None,
        "group1": ["A"],
        "group2": ["D"],
    },
    "Hb tetramer": {
        "structure": "2HHB.pdb",
        "axis": "Binding",
        "axis_key": "protein_protein_binding",
        "fold_chains": None,
        "group1": ["B"],
        "group2": ["C"],
    },
    "TEM1-BLIP": {
        "structure": "1JTG.pdb",
        "axis": "Binding",
        "axis_key": "protein_protein_binding",
        "fold_chains": None,
        "group1": ["B"],
        "group2": ["A"],
    },
}

IN_REPO_STRUCT_DIRS = (
    REPO_ROOT / "supplement" / "brct" / "foldx_job",
    REPO_ROOT / "validation" / "structures",
    REPO_ROOT / "validation" / "zn_pilot" / "structures",
)


def resolve_wt_structure(filename: str) -> Path:
    root = cpaths.structures_root()
    p = cpaths.find_structure(filename, root, cpaths.TABLE1_SUBDIR, cpaths.RCSB_DERIVED_SUBDIR)
    if p.is_file():
        return p
    cached = cpaths.rcsb_cache_dir() / filename
    if cached.is_file():
        return cached
    for d in IN_REPO_STRUCT_DIRS:
        cand = d / filename
        if cand.is_file():
            return cand
    raise FileNotFoundError(f"Could not resolve WT structure {filename!r} (checked {root}, {cpaths.rcsb_cache_dir()}, {IN_REPO_STRUCT_DIRS})")


def load_rows() -> list[dict[str, Any]]:
    with INPUT_CSV.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.DictReader(fh))
    if len(raw_rows) != 63:
        raise RuntimeError(f"Expected 63 rows in {INPUT_CSV}, found {len(raw_rows)}")
    rows: list[dict[str, Any]] = []
    for i, r in enumerate(raw_rows):
        if r.get("status") != "ok":
            raise RuntimeError(f"Row {i} ({r.get('variant')}) has non-ok FoldX status: {r.get('status')}")
        sy = r["system"].strip()
        if sy not in SYSTEM_SPECS:
            raise ValueError(f"Unknown system {sy!r} at row {i}")
        spec = SYSTEM_SPECS[sy]
        if r["structure"].strip() != spec["structure"]:
            raise ValueError(f"Row {i}: structure mismatch {r['structure']} != {spec['structure']}")
        wt_pdb = resolve_wt_structure(spec["structure"])
        mut_pdb = MUTANT_STRUCT_DIR / r["mutant_pdb"].strip()
        if not mut_pdb.is_file():
            raise FileNotFoundError(f"Mutant PDB missing: {mut_pdb}")
        rows.append(
            {
                "row_idx": i,
                "variant": r["variant"].strip(),
                "system": sy,
                "axis": r["axis"].strip(),
                "axis_key": spec["axis_key"],
                "measured_kcal": float(r["measured_kcal"]),
                "foldx_ddg_released": float(r["foldx_ddg_released"]),
                "foldx_ddg_fwd": float(r["ddg_fwd"]),
                "foldx_ddg_rev": float(r["ddg_rev"]),
                "chain": r["chain"].strip(),
                "wt": r["wt"].strip().upper(),
                "pos": int(r["pos"]),
                "alt": r["alt"].strip().upper(),
                "wt_pdb": wt_pdb,
                "mut_pdb": mut_pdb,
                "fold_chains": spec["fold_chains"],
                "group1": spec["group1"],
                "group2": spec["group2"],
            }
        )
    return rows


def chain_resseq_stats(pdb_path: Path, chain_id: str) -> tuple[int, int, int]:
    """Return (first_resseq, last_resseq, observed_unique_res_count) for ATOM/MSE records in chain."""
    seen: set[tuple[int, str]] = set()
    resseqs: list[int] = []
    for raw in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.rstrip()
        if line.startswith("ENDMDL"):
            break
        if line[:6] == "HETATM" and line[17:20] == "MSE":
            line = "ATOM  " + line[6:17] + "MET" + line[20:]
        if not line.startswith("ATOM") or len(line) < 27:
            continue
        if line[21:22].strip() != chain_id:
            continue
        if line[16] not in (" ", "A"):
            continue
        rs = line[22:26].strip()
        ic = line[26:27].strip()
        if not rs:
            continue
        val = int(rs)
        key = (val, ic)
        if key not in seen:
            seen.add(key)
            resseqs.append(val)
    if not resseqs:
        raise ValueError(f"No ATOM records for chain {chain_id} in {pdb_path}")
    return min(resseqs), max(resseqs), len(seen)


def run_preflight(rows: list[dict[str, Any]], models_dir: Path) -> dict[tuple[str, str, str], dict[str, Any]]:
    """Hard pre-flight: verify ALL 63 forward + ALL 63 reverse residues against ProteinMPNN parse_PDB & alt_parse_PDB."""
    print("=== PRE-FLIGHT VERIFICATION (126 RESIDUE CHECKS: 63 FWD + 63 REV) ===", flush=True)

    # Check pinned checkpoint SHA-256s
    ckpt_status = verify_pinned_checkpoints(models_dir)
    for rel, st in ckpt_status.items():
        print(f"  [ckpt] {rel}: {st}", flush=True)
        if st != "ok":
            raise RuntimeError(f"Checkpoint verification failed for {rel}: {st}")

    # Import ProteinMPNN parsers from StaB-ddG and ThermoMPNN
    sdir = models_dir / "StaB-ddG"
    tdir = models_dir / "ThermoMPNN"
    for p in (str(sdir), str(tdir), str(tdir / "analysis")):
        if p not in sys.path:
            sys.path.insert(0, p)
    from stabddg.mpnn_utils import parse_PDB  # type: ignore
    from protein_mpnn_utils import alt_parse_PDB  # type: ignore

    # Cache parsed ProteinMPNN sequences per (pdb_path, chains_tuple)
    parsed_cache: dict[tuple[Path, tuple[str, ...]], dict[str, Any]] = {}
    alt_parsed_cache: dict[tuple[Path, str], dict[str, Any]] = {}

    def get_parsed(pdb_path: Path, chains: list[str]) -> dict[str, Any]:
        key = (pdb_path, tuple(sorted(chains)))
        if key not in parsed_cache:
            with tempfile.TemporaryDirectory(prefix="preflight_stab_") as tmp:
                clean = _clean_pdb_for_chains(pdb_path, Path(tmp) / f"{pdb_path.stem}.pdb", set(chains))
                parsed_list = parse_PDB(str(clean))
                if not parsed_list:
                    raise RuntimeError(f"parse_PDB returned empty for {pdb_path}")
                parsed_cache[key] = parsed_list[0]
        return parsed_cache[key]

    def get_alt_parsed(pdb_path: Path, chain: str) -> dict[str, Any]:
        key = (pdb_path, chain)
        if key not in alt_parsed_cache:
            with tempfile.TemporaryDirectory(prefix="preflight_thermo_") as tmp:
                clean = _clean_pdb_for_chains(pdb_path, Path(tmp) / f"{pdb_path.stem}_{chain}.pdb", {chain})
                parsed_list = alt_parse_PDB(str(clean), [chain])
                if not parsed_list:
                    raise RuntimeError(f"alt_parse_PDB returned empty for {pdb_path}")
                alt_parsed_cache[key] = parsed_list[0]
        return alt_parsed_cache[key]

    mapping: dict[tuple[str, str, str], dict[str, Any]] = {}
    spotlight_logged: set[str] = set()

    for r in rows:
        sy = r["system"]
        var = r["variant"]
        ch = r["chain"]
        pos = r["pos"]
        wt = r["wt"]
        alt = r["alt"]
        chains_needed = r["fold_chains"] if r["fold_chains"] is not None else (r["group1"] + r["group2"])

        for direction, pdb_path, exp_from, exp_to in (
            ("forward", r["wt_pdb"], wt, alt),
            ("reverse", r["mut_pdb"], alt, wt),
        ):
            # 1. COMAVI gap-aware mapper
            idx0 = map_pdb_resseq_to_seq_index(pdb_path, ch, pos, exp_from, one_based=False)
            idx1 = idx0 + 1

            # 2. Check resseq - first_resseq & observed count
            first_rs, last_rs, obs_n = chain_resseq_stats(pdb_path, ch)
            gap_index = pos - first_rs

            # 3. Direct check against StaB-ddG parse_PDB sequence
            parsed = get_parsed(pdb_path, chains_needed)
            seq_key = f"seq_chain_{ch}"
            if seq_key not in parsed:
                raise RuntimeError(f"Missing {seq_key} in parse_PDB output for {pdb_path.name}")
            seq = parsed[seq_key]
            if idx0 < 0 or idx0 >= len(seq):
                raise IndexError(f"idx0={idx0} OOB for {pdb_path.name} chain {ch} len={len(seq)}")
            obs_aa = seq[idx0]
            if obs_aa != exp_from:
                raise AssertionError(
                    f"PRE-FLIGHT FAIL [{direction}] {sy} {var} ({pdb_path.name} {ch}:{pos}): "
                    f"parse_PDB[{idx0}]={obs_aa!r} != expected {exp_from!r}"
                )
            # Also verify gap-filled indexing: if no insertion codes before pos, idx0 == pos - first_rs
            if gap_index != idx0:
                print(
                    f"  [note: insertion code offset] {pdb_path.name} {ch}:{pos}: "
                    f"pos-first_rs={gap_index}, gap-aware idx0={idx0}, obs_aa={obs_aa}",
                    flush=True,
                )

            # 4. Also verify _build_mut_seq_matrix (StaB-ddG full complex + binder sequences)
            mut_rec = [{
                "id": f"{sy}_{var}_{direction}",
                "chain_id": ch,
                "pdb_position": pos,
                "seq_index_0based": idx0,
                "seq_index_1based": idx1,
                "ref_aa": exp_from,
                "alt_aa": exp_to,
            }]
            _build_mut_seq_matrix(parsed, mut_rec)

            # 5. For monomer fold (BRCA1 BRCT), also check ThermoMPNN alt_parse_PDB
            if r["axis"] == "Monomer fold":
                ap = get_alt_parsed(pdb_path, ch)
                tseq = ap[f"seq_chain_{ch}"]
                if idx0 >= len(tseq) or tseq[idx0] != exp_from:
                    raise AssertionError(
                        f"PRE-FLIGHT FAIL ThermoMPNN [{direction}] {sy} {var} ({pdb_path.name} {ch}:{pos}): "
                        f"alt_parse_PDB[{idx0}]={tseq[idx0] if idx0 < len(tseq) else 'OOB'!r} != {exp_from!r}"
                    )

            # Explicit spotlight verification requested by user
            spot_tag = None
            if sy == "BRCA1 BRCT" and var == "P1806A":
                spot_tag = f"1JNX P1806 ({direction})"
            elif sy == "Barnase-barstar" and var == "ED80A":
                spot_tag = f"1BRS D:E80 ({direction})"
            elif sy == "TEM1-BLIP" and var == "DB163K":
                spot_tag = f"1JTG chain B D163 ({direction})"
            if spot_tag and spot_tag not in spotlight_logged:
                spotlight_logged.add(spot_tag)
                gap_count = seq.count("-")
                print(
                    f"  [SPOTLIGHT OK] {spot_tag:26s} | pdb={pdb_path.name} | "
                    f"chain={ch} pos={pos} first_resseq={first_rs} last_resseq={last_rs} "
                    f"obs_res={obs_n} mpnn_len={len(seq)} gaps={gap_count} | "
                    f"pos-first={gap_index} idx0={idx0} idx1={idx1} | "
                    f"mpnn_aa={obs_aa} (expected {exp_from} -> {exp_to})",
                    flush=True,
                )

            mapping[(direction, sy, var)] = {
                "pdb_path": pdb_path,
                "idx0": idx0,
                "idx1": idx1,
                "from_aa": exp_from,
                "to_aa": exp_to,
                "first_resseq": first_rs,
                "mpnn_len": len(seq),
            }

    # Confirm all 6 spotlight checks (3 variants x fwd/rev) fired
    if len(spotlight_logged) != 6:
        raise RuntimeError(f"Expected 6 spotlight checks, got {len(spotlight_logged)}: {sorted(spotlight_logged)}")

    print("  [PRE-FLIGHT PASSED] All 63/63 forward + 63/63 reverse (126/126) ProteinMPNN residue checks verified.", flush=True)
    return mapping


class CPUMultiModelRunner:
    """Loads ThermoMPNN, StaB-ddG fold, and StaB-ddG bind once on CPU."""

    def __init__(self, models_dir: Path, *, mc_samples: int = 20, seed: int = 42) -> None:
        self.models_dir = models_dir
        self.mc_samples = int(mc_samples)
        self.seed = int(seed)
        self.device = torch.device("cpu")

        tdir = models_dir / "ThermoMPNN"
        sdir = models_dir / "StaB-ddG"
        for p in (str(tdir), str(tdir / "analysis"), str(sdir)):
            if p not in sys.path:
                sys.path.insert(0, p)

        from omegaconf import OmegaConf  # type: ignore
        from datasets import Mutation  # type: ignore
        from protein_mpnn_utils import alt_parse_PDB  # type: ignore
        from transfer_model import TransferModel  # type: ignore
        from stabddg.mpnn_utils import parse_PDB  # type: ignore

        self._Mutation = Mutation
        self._alt_parse_PDB = alt_parse_PDB
        self._parse_PDB = parse_PDB

        print(f"[models] Loading ThermoMPNN + StaB-ddG (fold & bind) on device={self.device} ...", flush=True)
        t0 = time.perf_counter()

        # ThermoMPNN (exact _open_ddg_worker.py config)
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
        t_ckpt = tdir / "models" / "thermoMPNN_default.pt"
        ckpt = torch.load(t_ckpt, map_location="cpu", weights_only=False)
        state = ckpt["state_dict"] if isinstance(ckpt, dict) and "state_dict" in ckpt else ckpt
        clean_state = {k[6:] if k.startswith("model.") else k: v for k, v in state.items()}
        self.thermo_model = TransferModel(cfg)
        self.thermo_model.load_state_dict(clean_state, strict=False)
        self.thermo_model = self.thermo_model.eval().to(self.device)

        # StaB-ddG fold & bind (exact _open_ddg_worker.py loader)
        self.stab_fold_model = _load_stabddg_model(
            sdir / "model_ckpts" / "stability_finetuned.pt",
            models_dir=models_dir,
            device=self.device,
        )
        self.stab_bind_model = _load_stabddg_model(
            sdir / "model_ckpts" / "stabddg.pt",
            models_dir=models_dir,
            device=self.device,
        )
        print(f"[models] Loaded all 3 checkpoints on CPU in {time.perf_counter() - t0:.2f}s.", flush=True)

    def run_thermompnn(
        self, pdb_path: Path, chain_id: str, mutations: list[dict[str, Any]]
    ) -> tuple[dict[str, float], float]:
        t0 = time.perf_counter()
        with tempfile.TemporaryDirectory(prefix="ml_anti_tmpnn_") as tmp:
            clean = _clean_pdb_for_chains(pdb_path, Path(tmp) / f"{pdb_path.stem}_{chain_id}.pdb", {chain_id})
            mut_pdb = self._alt_parse_PDB(str(clean), [chain_id])
            seq = mut_pdb[0][f"seq_chain_{chain_id}"]
            mut_objs = []
            for m in mutations:
                idx0 = int(m["seq_index_0based"])
                wt_aa, alt_aa = m["ref_aa"], m["alt_aa"]
                if idx0 < 0 or idx0 >= len(seq) or seq[idx0] != wt_aa:
                    raise ValueError(
                        f"ThermoMPNN residue mismatch {pdb_path.name} {chain_id}:{m['pdb_position']} "
                        f"idx0={idx0} expected {wt_aa} got {seq[idx0] if 0 <= idx0 < len(seq) else 'OOB'}"
                    )
                mut_objs.append(
                    self._Mutation(position=idx0, wildtype=wt_aa, mutation=alt_aa, ddG=None, pdb=mut_pdb[0]["name"])
                )
            with torch.no_grad():
                preds, _ = self.thermo_model(mut_pdb, mut_objs)
        dt_s = time.perf_counter() - t0
        return {m["id"]: float(out["ddG"].detach().cpu().item()) for m, out in zip(mutations, preds)}, dt_s

    def run_stabddg_fold(
        self, pdb_path: Path, chains: list[str], mutations: list[dict[str, Any]]
    ) -> tuple[dict[str, tuple[float, float]], float]:
        _seed_all(self.seed)
        t0 = time.perf_counter()
        with tempfile.TemporaryDirectory(prefix="ml_anti_sfold_") as tmp:
            clean = _clean_pdb_for_chains(pdb_path, Path(tmp) / f"{pdb_path.stem}.pdb", set(chains))
            parsed_list = self._parse_PDB(str(clean))
            if not parsed_list:
                raise RuntimeError(f"parse_PDB returned empty for {pdb_path}")
            struct = parsed_list[0]
            all_chains = [k.split("_")[-1] for k in struct.keys() if k.startswith("seq_chain_")]
            struct["masked_list"] = all_chains
            struct["visible_list"] = []

            mut_mat = torch.from_numpy(_build_mut_seq_matrix(struct, mutations).copy()).to(self.device)
            N, L = mut_mat.shape
            M = max(1, 10000 // max(1, L))

            ens = []
            with torch.no_grad():
                for _ in range(self.mc_samples):
                    chunks = []
                    for s in range(0, N, M):
                        e = min(N, s + M)
                        chunks.append(self.stab_fold_model.folding_ddG(struct, mut_mat[s:e]).detach().cpu())
                    ens.append(torch.cat(chunks).reshape(-1))
                # Negate so positive = destabilizing (COMAVI / FoldX convention)
                mean = -1.0 * torch.stack(ens, dim=0).mean(dim=0)
                sd = torch.stack(ens, dim=0).std(dim=0) if self.mc_samples >= 2 else torch.zeros_like(mean)
        dt_s = time.perf_counter() - t0
        return {m["id"]: (float(mean[i].item()), float(sd[i].item())) for i, m in enumerate(mutations)}, dt_s

    def run_stabddg_bind(
        self, pdb_path: Path, group1: list[str], group2: list[str], mutations: list[dict[str, Any]]
    ) -> tuple[dict[str, tuple[float, float]], float]:
        _seed_all(self.seed)
        t0 = time.perf_counter()
        with tempfile.TemporaryDirectory(prefix="ml_anti_sbind_") as tmp:
            td = Path(tmp)
            c_pdb = _clean_pdb_for_chains(pdb_path, td / "complex.pdb", set(group1) | set(group2))
            b1_pdb = _clean_pdb_for_chains(pdb_path, td / "binder1.pdb", set(group1))
            b2_pdb = _clean_pdb_for_chains(pdb_path, td / "binder2.pdb", set(group2))

            def _prep(p: Path) -> dict[str, Any]:
                d = self._parse_PDB(str(p))[0]
                chs = [k.split("_")[-1] for k in d.keys() if k.startswith("seq_chain_")]
                d["masked_list"] = chs
                d["visible_list"] = []
                return d

            c_s, b1_s, b2_s = _prep(c_pdb), _prep(b1_pdb), _prep(b2_pdb)
            cm = torch.from_numpy(_build_mut_seq_matrix(c_s, mutations).copy()).to(self.device)
            b1m = torch.from_numpy(_build_mut_seq_matrix(b1_s, mutations).copy()).to(self.device)
            b2m = torch.from_numpy(_build_mut_seq_matrix(b2_s, mutations).copy()).to(self.device)
            N, L = cm.shape
            M = max(1, 10000 // max(1, L))

            ens = []
            with torch.no_grad():
                for _ in range(self.mc_samples):
                    chunks = []
                    for s in range(0, N, M):
                        e = min(N, s + M)
                        # Exact _open_ddg_worker.py line 358 StaBddG.forward() invocation
                        chunks.append(
                            self.stab_bind_model(c_s, b1_s, b2_s, cm[s:e], b1m[s:e], b2m[s:e]).detach().cpu()
                        )
                    ens.append(torch.cat(chunks).reshape(-1))
                # Negate so positive = destabilizing (COMAVI / FoldX convention)
                mean = -1.0 * torch.stack(ens, dim=0).mean(dim=0)
                sd = torch.stack(ens, dim=0).std(dim=0) if self.mc_samples >= 2 else torch.zeros_like(mean)
        dt_s = time.perf_counter() - t0
        return {m["id"]: (float(mean[i].item()), float(sd[i].item())) for i, m in enumerate(mutations)}, dt_s


def load_existing(jsonl_path: Path) -> dict[tuple[str, str, str, str], dict[str, Any]]:
    done: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    if not jsonl_path.is_file():
        return done
    with jsonl_path.open("r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            key = (rec["engine"], rec["direction"], rec["system"], rec["variant"])
            done[key] = rec
    return done


def append_record(jsonl_path: Path, rec: dict[str, Any]) -> None:
    jsonl_path.parent.mkdir(parents=True, exist_ok=True)
    with jsonl_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def make_record(
    *,
    engine: str,
    direction: str,
    row: dict[str, Any],
    m_info: dict[str, Any],
    ddg_raw: float,
    mc_sd_raw: float | None,
    elapsed_s: float,
    seed: int,
    mc_samples: int | None,
) -> dict[str, Any]:
    ddg_cal = calibrate_open_mit_ddg(ddg_raw, row["axis_key"], calibration_mode="uniform_2x_adr0023")
    sd_cal = (2.0 * mc_sd_raw) if mc_sd_raw is not None else None
    ch = row["chain"]
    pos = row["pos"]
    from_aa = m_info["from_aa"]
    to_aa = m_info["to_aa"]
    idx0 = m_info["idx0"]
    idx1 = m_info["idx1"]
    return {
        "engine": engine,
        "direction": direction,
        "system": row["system"],
        "variant": row["variant"],
        "axis": row["axis"],
        "pdb_file": m_info["pdb_path"].name,
        "chain": ch,
        "group1_chains": row["group1"],
        "group2_chains": row["group2"],
        "pdb_pos": pos,
        "seq_index_0based": idx0,
        "seq_index_1based": idx1,
        "from_aa": from_aa,
        "to_aa": to_aa,
        "mutation_token": f"{from_aa}{ch}{pos}{to_aa}",
        "stabddg_token": f"{from_aa}{ch}{idx1}{to_aa}",
        "ddg_raw": round(float(ddg_raw), 6),
        "ddg_calibrated": round(float(ddg_cal), 6),
        "mc_sd_raw": round(float(mc_sd_raw), 6) if mc_sd_raw is not None else None,
        "mc_sd_calibrated": round(float(sd_cal), 6) if sd_cal is not None else None,
        "measured_kcal": row["measured_kcal"],
        "foldx_ddg_released": row["foldx_ddg_released"],
        "foldx_ddg_fwd": row["foldx_ddg_fwd"],
        "foldx_ddg_rev": row["foldx_ddg_rev"],
        "device": "cpu",
        "seed": seed,
        "mc_samples": mc_samples,
        "elapsed_s": round(float(elapsed_s), 4),
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--phase",
        choices=("preflight", "forward", "all"),
        default="all",
        help="preflight = checks only; forward = preflight + 73 forward + sanity gate; all = full 146 calls",
    )
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mc-samples", type=int, default=20)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    log_fh = LOG_FILE.open("a", encoding="utf-8", buffering=1)
    sys.stdout = _TeeStream(sys.stdout, log_fh)  # type: ignore[assignment]
    sys.stderr = _TeeStream(sys.stderr, log_fh)  # type: ignore[assignment]
    models_dir = cpaths.models_dir()

    print(f"=== ML ANTISYMMETRY CPU RUN (phase={args.phase}, seed={args.seed}, mc_samples={args.mc_samples}) ===", flush=True)
    print(f"  python: {sys.executable}", flush=True)
    print(f"  torch:  {torch.__version__} (CPU-only forced)", flush=True)
    print(f"  models: {models_dir}", flush=True)
    print(f"  output: {RESULTS_JSONL}", flush=True)

    rows = load_rows()
    mapping = run_preflight(rows, models_dir)

    if args.phase == "preflight":
        return 0

    done = load_existing(RESULTS_JSONL)
    print(f"\n[resume] Loaded {len(done)} existing records from {RESULTS_JSONL}", flush=True)

    runner = CPUMultiModelRunner(models_dir, mc_samples=args.mc_samples, seed=args.seed)

    brct_rows = [r for r in rows if r["system"] == "BRCA1 BRCT"]
    bind_systems = ["Barnase-barstar", "Hb tetramer", "TEM1-BLIP"]

    # ------------------------------------------------------------------
    # PHASE A: FORWARD (73 calls, batched per WT structure)
    # ------------------------------------------------------------------
    print("\n=== FORWARD PASS (73 CALLS, BATCHED PER WT STRUCTURE) ===", flush=True)

    # A1. ThermoMPNN forward (BRCA1 BRCT, n=10)
    needed_t_fwd = [r for r in brct_rows if ("thermompnn", "forward", r["system"], r["variant"]) not in done]
    if needed_t_fwd:
        muts = [
            {
                "id": r["variant"],
                "chain_id": r["chain"],
                "pdb_position": r["pos"],
                "seq_index_0based": mapping[("forward", r["system"], r["variant"])]["idx0"],
                "seq_index_1based": mapping[("forward", r["system"], r["variant"])]["idx1"],
                "ref_aa": r["wt"],
                "alt_aa": r["alt"],
            }
            for r in brct_rows
        ]
        scores, dt_s = runner.run_thermompnn(brct_rows[0]["wt_pdb"], "X", muts)
        print(f"  [fwd thermompnn] BRCA1 BRCT (n=10) finished in {dt_s:.2f}s", flush=True)
        for r in brct_rows:
            k = ("thermompnn", "forward", r["system"], r["variant"])
            if k in done:
                continue
            rec = make_record(
                engine="thermompnn",
                direction="forward",
                row=r,
                m_info=mapping[("forward", r["system"], r["variant"])],
                ddg_raw=scores[r["variant"]],
                mc_sd_raw=None,
                elapsed_s=dt_s / len(brct_rows),
                seed=args.seed,
                mc_samples=None,
            )
            append_record(RESULTS_JSONL, rec)
            done[k] = rec
    else:
        print("  [fwd thermompnn] BRCA1 BRCT (10/10 already checkpointed, skipping)", flush=True)

    # A2. StaB-ddG fold forward (BRCA1 BRCT, n=10)
    needed_sf_fwd = [r for r in brct_rows if ("stab_ddg_fold", "forward", r["system"], r["variant"]) not in done]
    if needed_sf_fwd:
        muts = [
            {
                "id": r["variant"],
                "chain_id": r["chain"],
                "pdb_position": r["pos"],
                "seq_index_0based": mapping[("forward", r["system"], r["variant"])]["idx0"],
                "seq_index_1based": mapping[("forward", r["system"], r["variant"])]["idx1"],
                "ref_aa": r["wt"],
                "alt_aa": r["alt"],
            }
            for r in brct_rows
        ]
        scores, dt_s = runner.run_stabddg_fold(brct_rows[0]["wt_pdb"], ["X"], muts)
        print(f"  [fwd stab_ddg_fold] BRCA1 BRCT (n=10) finished in {dt_s:.2f}s", flush=True)
        for r in brct_rows:
            k = ("stab_ddg_fold", "forward", r["system"], r["variant"])
            if k in done:
                continue
            val, sd = scores[r["variant"]]
            rec = make_record(
                engine="stab_ddg_fold",
                direction="forward",
                row=r,
                m_info=mapping[("forward", r["system"], r["variant"])],
                ddg_raw=val,
                mc_sd_raw=sd,
                elapsed_s=dt_s / len(brct_rows),
                seed=args.seed,
                mc_samples=args.mc_samples,
            )
            append_record(RESULTS_JSONL, rec)
            done[k] = rec
    else:
        print("  [fwd stab_ddg_fold] BRCA1 BRCT (10/10 already checkpointed, skipping)", flush=True)

    # A3. StaB-ddG bind forward (1BRS=24, 2HHB=5, 1JTG=24 -> n=53)
    for sy in bind_systems:
        sy_rows = [r for r in rows if r["system"] == sy]
        needed = [r for r in sy_rows if ("stab_ddg_bind", "forward", r["system"], r["variant"]) not in done]
        if not needed:
            print(f"  [fwd stab_ddg_bind] {sy} ({len(sy_rows)}/{len(sy_rows)} already checkpointed, skipping)", flush=True)
            continue
        muts = [
            {
                "id": r["variant"],
                "chain_id": r["chain"],
                "pdb_position": r["pos"],
                "seq_index_0based": mapping[("forward", r["system"], r["variant"])]["idx0"],
                "seq_index_1based": mapping[("forward", r["system"], r["variant"])]["idx1"],
                "ref_aa": r["wt"],
                "alt_aa": r["alt"],
            }
            for r in sy_rows
        ]
        scores, dt_s = runner.run_stabddg_bind(sy_rows[0]["wt_pdb"], sy_rows[0]["group1"], sy_rows[0]["group2"], muts)
        print(f"  [fwd stab_ddg_bind] {sy} (n={len(sy_rows)}) finished in {dt_s:.2f}s", flush=True)
        for r in sy_rows:
            k = ("stab_ddg_bind", "forward", r["system"], r["variant"])
            if k in done:
                continue
            val, sd = scores[r["variant"]]
            rec = make_record(
                engine="stab_ddg_bind",
                direction="forward",
                row=r,
                m_info=mapping[("forward", r["system"], r["variant"])],
                ddg_raw=val,
                mc_sd_raw=sd,
                elapsed_s=dt_s / len(sy_rows),
                seed=args.seed,
                mc_samples=args.mc_samples,
            )
            append_record(RESULTS_JSONL, rec)
            done[k] = rec

    # ------------------------------------------------------------------
    # HARD SANITY CHECK BEFORE REVERSE LOOP
    # ------------------------------------------------------------------
    print("\n=== FORWARD SANITY CHECK ===", flush=True)
    db163k = done[("stab_ddg_bind", "forward", "TEM1-BLIP", "DB163K")]
    print(
        f"  [SANITY] TEM1-BLIP DB163K (stab_ddg_bind fwd): "
        f"ddg_raw={db163k['ddg_raw']:+.4f} (mc_sd={db163k['mc_sd_raw']:.4f}), "
        f"ddg_cal_2x={db163k['ddg_calibrated']:+.4f} | "
        f"foldx_fwd={db163k['foldx_ddg_fwd']:+.4f}, foldx_released={db163k['foldx_ddg_released']:+.4f}, "
        f"measured={db163k['measured_kcal']:+.4f}",
        flush=True,
    )
    if not (db163k["ddg_raw"] < 0.0):
        raise RuntimeError(
            f"SANITY CHECK FAILED: TEM1-BLIP DB163K forward stab_ddg_bind ddg_raw={db163k['ddg_raw']} is NOT negative! Aborting before reverse loop."
        )

    print("\n  First 5 forward scores vs. foldx_ddg_released (across engines):", flush=True)
    # Show first 5 rows from BRCA1 BRCT (thermompnn + stab_ddg_fold) AND first 5 binding rows (stab_ddg_bind)
    print("  [Monomer fold - first 5 BRCA1 BRCT rows]", flush=True)
    for r in brct_rows[:5]:
        t_rec = done[("thermompnn", "forward", r["system"], r["variant"])]
        sf_rec = done[("stab_ddg_fold", "forward", r["system"], r["variant"])]
        print(
            f"    {r['system']:16s} {r['variant']:8s} | "
            f"thermompnn_raw={t_rec['ddg_raw']:+7.4f} (2x={t_rec['ddg_calibrated']:+7.4f}) | "
            f"stab_fold_raw={sf_rec['ddg_raw']:+7.4f} (2x={sf_rec['ddg_calibrated']:+7.4f}) | "
            f"foldx_rel={r['foldx_ddg_released']:+7.4f} | exp={r['measured_kcal']:+6.3f}",
            flush=True,
        )
    print("  [Binding - first 5 binding rows (Hb tetramer) + first 5 TEM1-BLIP]", flush=True)
    bind_rows = [r for r in rows if r["axis"] == "Binding"]
    for r in bind_rows[:5]:
        sb_rec = done[("stab_ddg_bind", "forward", r["system"], r["variant"])]
        print(
            f"    {r['system']:16s} {r['variant']:8s} | "
            f"stab_bind_raw={sb_rec['ddg_raw']:+7.4f} (2x={sb_rec['ddg_calibrated']:+7.4f}, sd={sb_rec['mc_sd_raw']:.4f}) | "
            f"foldx_rel={r['foldx_ddg_released']:+7.4f} | exp={r['measured_kcal']:+6.3f}",
            flush=True,
        )
    tem_rows = [r for r in rows if r["system"] == "TEM1-BLIP"]
    for r in tem_rows[:5]:
        sb_rec = done[("stab_ddg_bind", "forward", r["system"], r["variant"])]
        print(
            f"    {r['system']:16s} {r['variant']:8s} | "
            f"stab_bind_raw={sb_rec['ddg_raw']:+7.4f} (2x={sb_rec['ddg_calibrated']:+7.4f}, sd={sb_rec['mc_sd_raw']:.4f}) | "
            f"foldx_rel={r['foldx_ddg_released']:+7.4f} | exp={r['measured_kcal']:+6.3f}",
            flush=True,
        )

    if args.phase == "forward":
        print(f"\n[phase=forward] Checkpointed {len(done)}/146 records. Stopping before reverse loop as requested.", flush=True)
        return 0

    # ------------------------------------------------------------------
    # PHASE B: REVERSE (73 calls, each on its own mutant PDB, alt -> wt)
    # ------------------------------------------------------------------
    print("\n=== REVERSE PASS (73 CALLS, EACH ON MUTANT PDB, alt -> wt) ===", flush=True)
    t_rev_start = time.perf_counter()

    # B1. ThermoMPNN reverse (n=10)
    for i, r in enumerate(brct_rows, 1):
        k = ("thermompnn", "reverse", r["system"], r["variant"])
        if k in done:
            continue
        m_info = mapping[("reverse", r["system"], r["variant"])]
        mut = [{
            "id": r["variant"],
            "chain_id": r["chain"],
            "pdb_position": r["pos"],
            "seq_index_0based": m_info["idx0"],
            "seq_index_1based": m_info["idx1"],
            "ref_aa": m_info["from_aa"],
            "alt_aa": m_info["to_aa"],
        }]
        scores, dt_s = runner.run_thermompnn(m_info["pdb_path"], r["chain"], mut)
        rec = make_record(
            engine="thermompnn",
            direction="reverse",
            row=r,
            m_info=m_info,
            ddg_raw=scores[r["variant"]],
            mc_sd_raw=None,
            elapsed_s=dt_s,
            seed=args.seed,
            mc_samples=None,
        )
        append_record(RESULTS_JSONL, rec)
        done[k] = rec
        fwd_raw = done[("thermompnn", "forward", r["system"], r["variant"])]["ddg_raw"]
        print(
            f"  [rev thermompnn {i:2d}/10] {r['variant']:8s} ({m_info['from_aa']}->{m_info['to_aa']}) "
            f"fwd={fwd_raw:+.4f} rev={rec['ddg_raw']:+.4f} sum={fwd_raw+rec['ddg_raw']:+.4f} ({dt_s:.2f}s) [{len(done)}/146]",
            flush=True,
        )

    # B2. StaB-ddG fold reverse (n=10)
    for i, r in enumerate(brct_rows, 1):
        k = ("stab_ddg_fold", "reverse", r["system"], r["variant"])
        if k in done:
            continue
        m_info = mapping[("reverse", r["system"], r["variant"])]
        mut = [{
            "id": r["variant"],
            "chain_id": r["chain"],
            "pdb_position": r["pos"],
            "seq_index_0based": m_info["idx0"],
            "seq_index_1based": m_info["idx1"],
            "ref_aa": m_info["from_aa"],
            "alt_aa": m_info["to_aa"],
        }]
        scores, dt_s = runner.run_stabddg_fold(m_info["pdb_path"], r["fold_chains"], mut)
        val, sd = scores[r["variant"]]
        rec = make_record(
            engine="stab_ddg_fold",
            direction="reverse",
            row=r,
            m_info=m_info,
            ddg_raw=val,
            mc_sd_raw=sd,
            elapsed_s=dt_s,
            seed=args.seed,
            mc_samples=args.mc_samples,
        )
        append_record(RESULTS_JSONL, rec)
        done[k] = rec
        fwd_raw = done[("stab_ddg_fold", "forward", r["system"], r["variant"])]["ddg_raw"]
        print(
            f"  [rev stab_ddg_fold {i:2d}/10] {r['variant']:8s} ({m_info['from_aa']}->{m_info['to_aa']}) "
            f"fwd={fwd_raw:+.4f} rev={rec['ddg_raw']:+.4f} sum={fwd_raw+rec['ddg_raw']:+.4f} ({dt_s:.2f}s) [{len(done)}/146]",
            flush=True,
        )

    # B3. StaB-ddG bind reverse (n=53)
    bind_all = [r for r in rows if r["axis"] == "Binding"]
    for i, r in enumerate(bind_all, 1):
        k = ("stab_ddg_bind", "reverse", r["system"], r["variant"])
        if k in done:
            continue
        m_info = mapping[("reverse", r["system"], r["variant"])]
        mut = [{
            "id": r["variant"],
            "chain_id": r["chain"],
            "pdb_position": r["pos"],
            "seq_index_0based": m_info["idx0"],
            "seq_index_1based": m_info["idx1"],
            "ref_aa": m_info["from_aa"],
            "alt_aa": m_info["to_aa"],
        }]
        scores, dt_s = runner.run_stabddg_bind(m_info["pdb_path"], r["group1"], r["group2"], mut)
        val, sd = scores[r["variant"]]
        rec = make_record(
            engine="stab_ddg_bind",
            direction="reverse",
            row=r,
            m_info=m_info,
            ddg_raw=val,
            mc_sd_raw=sd,
            elapsed_s=dt_s,
            seed=args.seed,
            mc_samples=args.mc_samples,
        )
        append_record(RESULTS_JSONL, rec)
        done[k] = rec
        fwd_raw = done[("stab_ddg_bind", "forward", r["system"], r["variant"])]["ddg_raw"]
        print(
            f"  [rev stab_ddg_bind {i:2d}/53] {r['system']:15s} {r['variant']:8s} ({m_info['from_aa']}->{m_info['to_aa']}) "
            f"fwd={fwd_raw:+.4f} rev={rec['ddg_raw']:+.4f} sum={fwd_raw+rec['ddg_raw']:+.4f} ({dt_s:.2f}s) [{len(done)}/146]",
            flush=True,
        )

    print(f"\n=== COMPLETE ({len(done)}/146) in {time.perf_counter() - t_rev_start:.1f}s reverse wall time ===", flush=True)
    counts = Counter((k[0], k[1]) for k in done)
    for (eng, drc), cnt in sorted(counts.items()):
        print(f"  ({eng}, {drc}): {cnt}", flush=True)
    if len(done) != 146:
        raise RuntimeError(f"Expected 146 unique records, got {len(done)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
