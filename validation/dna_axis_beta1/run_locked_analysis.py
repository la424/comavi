#!/usr/bin/env python3
"""Run the pre-registered ADR 0021 DNA-axis analysis from a repository checkout.

``analyze_dna_axis_validation.py`` is locked: its SHA-256 is recorded in
``analysis_plans/DNA_axis_beta1_LOCK.json`` and written into every report it
produces. It reads its three inputs from its own directory, which used to mean
a hand-assembled run folder outside the repository.

This runner leaves the locked script byte-for-byte unchanged. It

1. resolves the inputs from the repository (``inputs/`` beside this file for the
   variant specs and Grantham table, this directory for the frozen set), or from
   ``--inputs-dir`` when given;
2. checks the locked script and every input against their pinned SHA-256;
3. stages identical copies in a temporary directory and runs the locked script
   there, so the report it writes still carries the pre-registered script hash.

Usage::

    python validation/dna_axis_beta1/run_locked_analysis.py \\
        --results <unzipped FoldX results dir> --out <report dir>
    python validation/dna_axis_beta1/run_locked_analysis.py --verify-only
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LOCK_FILE = REPO / "analysis_plans" / "DNA_axis_beta1_LOCK.json"
LOCKED_SCRIPT = HERE / "analyze_dna_axis_validation.py"
FROZEN_SET = HERE / "dna_validation_set_v2.csv"
DEFAULT_INPUTS_DIR = HERE / "inputs"

# Pinned from PAYLOAD_SHA256SUMS.txt of the original validation run.
PINNED_SHA256 = {
    "analyze_dna_axis_validation.py": "01cb76f6a7e84076e0879b648e065de80908c57b8316c629a45b8dda684e6b7d",
    "dna_validation_set_v2.csv": "e2eb975d2f35c2ccd48bac5d2e16f1626315ed0d48f515aa343721206d72dec9",
    "dna_axis_variant_specs.csv": "40396113e9b41321090d69a50bf84572984aeba7bb73fad6a9c3e53b827b694e",
    "grantham_mavis_v7.json": "f71e76c44c2008f5cb62cb2ea3372df9438f0aff9f4e47e3857969395c8f132d",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resolve_inputs(inputs_dir: Path | None) -> dict[str, Path]:
    base = (inputs_dir or DEFAULT_INPUTS_DIR).resolve()
    return {
        "analyze_dna_axis_validation.py": LOCKED_SCRIPT,
        "dna_validation_set_v2.csv": FROZEN_SET,
        "dna_axis_variant_specs.csv": base / "dna_axis_variant_specs.csv",
        "grantham_mavis_v7.json": base / "grantham_mavis_v7.json",
    }


def verify(files: dict[str, Path]) -> list[str]:
    problems = []
    for name, path in files.items():
        if not path.is_file():
            problems.append(f"missing: {path}")
            continue
        got = sha256(path)
        if got != PINNED_SHA256[name]:
            problems.append(f"{name}: sha256 {got} != pinned {PINNED_SHA256[name]}")
    lock = json.loads(LOCK_FILE.read_text(encoding="utf-8"))
    locked_hashes = {
        str(v)
        for entry in lock.get("amendments", [])
        if isinstance(entry, dict)
        for k, v in entry.items()
        if k == "analysis_script_sha256"
    }
    if PINNED_SHA256["analyze_dna_axis_validation.py"] not in locked_hashes:
        problems.append(f"{LOCK_FILE.name} does not record the pinned analysis-script hash")
    return problems


def stage(files: dict[str, Path], workdir: Path) -> Path:
    for name, path in files.items():
        shutil.copyfile(path, workdir / name)
    staged = workdir / "analyze_dna_axis_validation.py"
    if sha256(staged) != PINNED_SHA256["analyze_dna_axis_validation.py"]:
        raise RuntimeError("staged analysis script no longer matches the locked hash")
    return staged


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, help="Unzipped FoldX results directory.")
    ap.add_argument("--out", type=Path, help="Report output directory.")
    ap.add_argument("--draws", type=int, help="Bootstrap draws (default: the locked script's default).")
    ap.add_argument(
        "--inputs-dir",
        type=Path,
        default=None,
        help=f"Directory holding dna_axis_variant_specs.csv and grantham_mavis_v7.json "
        f"(default: {DEFAULT_INPUTS_DIR.relative_to(REPO)}).",
    )
    ap.add_argument("--verify-only", action="store_true", help="Check pinned hashes and exit.")
    a = ap.parse_args(argv)

    files = resolve_inputs(a.inputs_dir)
    problems = verify(files)
    if problems:
        print("DNA-AXIS INPUT VERIFICATION: FAIL", file=sys.stderr)
        for p in problems:
            print(f"  - {p}", file=sys.stderr)
        return 1
    print("DNA-AXIS INPUT VERIFICATION: PASS (locked script + 3 inputs match pinned SHA-256)")
    if a.verify_only:
        return 0
    if a.results is None or a.out is None:
        ap.error("--results and --out are required unless --verify-only is given")

    with tempfile.TemporaryDirectory(prefix="dna_axis_locked_") as tmp:
        staged = stage(files, Path(tmp))
        cmd = [sys.executable, str(staged), "--results", str(a.results.resolve()), "--out", str(a.out.resolve())]
        if a.draws is not None:
            cmd += ["--draws", str(a.draws)]
        return subprocess.call(cmd)


if __name__ == "__main__":
    raise SystemExit(main())
