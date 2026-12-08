#!/usr/bin/env python3
"""FoldX 5.1 pre-flight ZN retention & Partial Covalent Bonds check (Gate Z1).

DO NOT RUN until AlphaFold 3 holo-Zn outputs are downloaded and converted via
cif_to_foldx_pdb.py.

Runs FoldX 5.1 RepairPDB + 1-replicate BuildModel on:
  - ZIC3 C253S (direct ZF1 Zn-coordinating Cys -> expects non-zero Partial Covalent Bonds)
  - ZIC3 T323M (non-coordinating ZF2-ZF3 linker control -> expects ~0 Partial Covalent Bonds)

Executes entirely inside an isolated temporary directory and verifies:
  1. All expected ZN HETATM records are retained in *_Repair.pdb.
  2. Dif_*_Repair.fxout reports a non-zero Partial Covalent Bonds term for C253S.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
from typing import Any


def _count_zn_hetatms(pdb_path: pathlib.Path) -> list[dict[str, Any]]:
    zns = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("HETATM") and line[17:20].strip().upper() == "ZN":
            zns.append(
                {
                    "chain": line[21].strip(),
                    "resseq": int(line[22:26].strip()),
                    "atom": line[12:16].strip(),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                }
            )
    return zns


def _parse_dif_fxout(dif_path: pathlib.Path) -> list[dict[str, Any]]:
    """Parse FoldX 5.1 Dif_*.fxout capturing total energy & Partial Covalent Bonds."""
    lines = dif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    header: list[str] | None = None
    records: list[dict[str, Any]] = []
    for line in lines:
        if not line.strip():
            continue
        if line.startswith("Pdb\t") or "\ttotal energy\t" in line:
            header = [h.strip() for h in line.split("\t")]
            continue
        if header is not None:
            parts = line.split("\t")
            if len(parts) < len(header):
                continue
            row: dict[str, Any] = {}
            for col, val in zip(header, parts):
                try:
                    row[col] = float(val)
                except ValueError:
                    row[col] = val.strip()
            records.append(row)
    if header is None or not records:
        raise RuntimeError(f"Could not parse FoldX Dif table from {dif_path}")
    return records


def _find_col(row: dict[str, Any], candidates: tuple[str, ...]) -> tuple[str, float]:
    lower_map = {k.lower(): k for k in row}
    for cand in candidates:
        if cand.lower() in lower_map:
            key = lower_map[cand.lower()]
            return key, float(row[key])
    raise KeyError(f"None of {candidates} found in Dif columns: {list(row.keys())}")


def run_preflight_zn_check(
    pdb_path: pathlib.Path,
    foldx_binary: pathlib.Path,
    *,
    chain_id: str = "A",
    expected_zn: int = 5,
    rotabase_path: pathlib.Path | None = None,
    timeout_seconds: float = 900.0,
) -> dict[str, Any]:
    if not pdb_path.is_file():
        raise FileNotFoundError(f"Input PDB not found: {pdb_path}")
    if not foldx_binary.is_file():
        raise FileNotFoundError(f"FoldX 5.1 binary not found: {foldx_binary}")

    input_zns = _count_zn_hetatms(pdb_path)
    mutations = [
        ("ZIC3_C253S", f"C{chain_id}253S;"),
        ("ZIC3_T323M", f"T{chain_id}323M;"),
    ]

    with tempfile.TemporaryDirectory(prefix="comavi_zn_preflight_") as tmp:
        work = pathlib.Path(tmp)
        local_pdb = work / "input_holo.pdb"
        shutil.copy2(pdb_path, local_pdb)

        # Link rotabase.txt if provided or colocated with FoldX binary
        rb = rotabase_path or (foldx_binary.parent / "rotabase.txt")
        if rb.is_file():
            os.symlink(rb, work / "rotabase.txt")

        # 1. RepairPDB
        repair_cmd = [
            str(foldx_binary),
            "--command=RepairPDB",
            f"--pdb={local_pdb.name}",
            "--output-dir=.",
            "--repair_Interface=ALL",
            "--ionStrength=0.05",
            "--pH=7.0",
            "--temperature=298.0",
        ]
        rep_proc = subprocess.run(
            repair_cmd,
            cwd=work,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
            check=False,
        )
        if rep_proc.returncode != 0:
            raise RuntimeError(
                f"RepairPDB failed (rc={rep_proc.returncode}): {rep_proc.stderr[-800:]}"
            )

        repaired_pdb = work / "input_holo_Repair.pdb"
        if not repaired_pdb.is_file():
            raise RuntimeError("RepairPDB succeeded but input_holo_Repair.pdb was not created")

        repaired_zns = _count_zn_hetatms(repaired_pdb)
        zn_retained = len(repaired_zns) == expected_zn

        # 2. 1-replicate BuildModel for C253S and T323M
        mut_results: dict[str, Any] = {}
        for label, mut_code in mutations:
            mdir = work / label
            mdir.mkdir()
            shutil.copy2(repaired_pdb, mdir / repaired_pdb.name)
            if rb.is_file():
                os.symlink(rb, mdir / "rotabase.txt")
            (mdir / "individual_list.txt").write_text(mut_code + "\n", encoding="utf-8")

            bm_cmd = [
                str(foldx_binary),
                "--command=BuildModel",
                f"--pdb={repaired_pdb.name}",
                "--mutant-file=individual_list.txt",
                "--numberOfRuns=1",
                "--moveNeighbours=1",
                "--out-pdb=1",
                "--output-dir=.",
                "--ionStrength=0.05",
                "--pH=7.0",
                "--temperature=298.0",
            ]
            bm_proc = subprocess.run(
                bm_cmd,
                cwd=mdir,
                capture_output=True,
                text=True,
                timeout=timeout_seconds,
                check=False,
            )
            if bm_proc.returncode != 0:
                raise RuntimeError(
                    f"BuildModel failed for {label} (rc={bm_proc.returncode}): {bm_proc.stderr[-800:]}"
                )

            dif_files = sorted(mdir.glob("Dif_*.fxout"))
            if len(dif_files) != 1:
                raise RuntimeError(f"Expected 1 Dif_*.fxout for {label}, found {len(dif_files)}")

            rows = _parse_dif_fxout(dif_files[0])
            row0 = rows[0]
            _, tot_ddg = _find_col(row0, ("total energy",))
            pcov_col, pcov_val = _find_col(
                row0,
                ("Partial Covalent Bonds", "partial covalent bonds", "Partial Covalent Interactions"),
            )
            mut_pdbs = sorted(mdir.glob(f"{repaired_pdb.stem}_1*.pdb"))
            mut_zn_count = len(_count_zn_hetatms(mut_pdbs[0])) if mut_pdbs else None

            mut_results[label] = {
                "mutation_code": mut_code,
                "dif_file": dif_files[0].name,
                "total_energy_ddg": round(tot_ddg, 4),
                "partial_covalent_column": pcov_col,
                "partial_covalent_bonds_ddg": round(pcov_val, 4),
                "mutant_pdb_zn_count": mut_zn_count,
            }

    c253s_pcov = abs(mut_results["ZIC3_C253S"]["partial_covalent_bonds_ddg"])
    t323m_pcov = abs(mut_results["ZIC3_T323M"]["partial_covalent_bonds_ddg"])
    gate_pass = zn_retained and (c253s_pcov > 0.1) and (t323m_pcov < 0.05)

    return {
        "input_pdb": str(pdb_path),
        "foldx_binary": str(foldx_binary),
        "input_zn_count": len(input_zns),
        "repaired_zn_count": len(repaired_zns),
        "expected_zn_count": expected_zn,
        "zn_retained_in_repair": zn_retained,
        "mutations": mut_results,
        "z1_preflight_pass": gate_pass,
        "criteria": {
            "zn_retained_exact": zn_retained,
            "c253s_abs_partial_cov_gt_0p1": c253s_pcov > 0.1,
            "t323m_abs_partial_cov_lt_0p05": t323m_pcov < 0.05,
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Run FoldX 5.1 RepairPDB + 1-replicate BuildModel ZN pre-flight check (ZIC3 C253S & T323M)."
    )
    ap.add_argument("--pdb", required=True, type=pathlib.Path, help="Converted holo-ZN PDB from cif_to_foldx_pdb.py")
    ap.add_argument("--foldx", required=True, type=pathlib.Path, help="Path to FoldX 5.1 executable")
    ap.add_argument("--chain", default="A", help="ZIC3 chain ID (default: A)")
    ap.add_argument("--expected-zn", type=int, default=5, help="Expected ZN count (default: 5)")
    ap.add_argument("--rotabase", type=pathlib.Path, default=None, help="Optional rotabase.txt path")
    ap.add_argument("--out-json", type=pathlib.Path, default=None, help="Optional JSON output report path")
    args = ap.parse_args(argv)

    report = run_preflight_zn_check(
        args.pdb,
        args.foldx,
        chain_id=args.chain,
        expected_zn=args.expected_zn,
        rotabase_path=args.rotabase,
    )
    if args.out_json is not None:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(json.dumps(report, indent=2))
    return 0 if report["z1_preflight_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
