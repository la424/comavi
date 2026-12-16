#!/usr/bin/env python3
"""Verify every Paper 1 result offline, in one command.

    python scripts/verify_paper1_reproducibility.py            # all checks
    python scripts/verify_paper1_reproducibility.py --list     # show the checks
    python scripts/verify_paper1_reproducibility.py --only fig8_determinism

No FoldX, GPU or network is needed: every check re-derives or re-builds from
committed inputs and compares against committed outputs.

Checks
------
FoldX 5.1 benchmark (ISDS-v1)
  stage6_canonical        verification/verify_stage6.py --canonical: the shipped scorer regenerates
                          reference_outputs/scored_61var_canonical.csv
  headlines_rederived     verification/rederive_headlines_v11.py: 35 manuscript headlines re-derived
                          without importing any generator
  ledger_token_basis      scripts/verify_ledger_token_basis.py: every curated expectation agrees with
                          its written evidence basis
  citation_provenance     scripts/check_citation_provenance.py --check: every evidence-ledger citation
                          resolves against reference_outputs/citation_registry.csv
  tier_construction       scripts/verify_tier_construction.py, and its committed JSON must not drift
  denominators            scripts/verify_denominators.py
  frozen_v7_boundary      scripts/verify_frozen_v7_boundary.py: protected Paper 1 inputs, scorer and
                          reference outputs are unchanged since v7.7-finalize (7f60a4e)
MIT ML models (ISDS-v2) and cutoffs
  mit_ml_threshold_sweep  build_adr0023_uniform2x_summary.py --check: MIT vs FoldX head-to-head and the
                          energy-cutoff sweep rebuild byte for byte
  dna_axis_locked_inputs  run_locked_analysis.py --verify-only: DNA-axis inputs and locked script hashes
Figures and supporting text
  fig8_determinism        make_fig8_generalizability_boundaries.py --check: Fig 8 rebuilds byte for byte
  s5_fig_determinism      make_s5_cutoff_sweep.py --check: S5 Fig (cutoff sweep) rebuilds byte for byte
  submission_figures      figures/submission/SHA256SUMS.txt matches every Fig 1-8 / S1-S5 file
  s4_text_builds          docs/manuscript/si/S4_Text_builder.py builds S4 Text (Tables A-G, cutoff sweep,
                          pinned checkpoints, Zenodo DOIs) from committed records

Exit status is 0 only when every selected check passes.
"""
from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
import tempfile
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

REPO = Path(__file__).resolve().parents[1]
PY = sys.executable


@dataclass
class Check:
    name: str
    group: str
    run: Callable[[], tuple[bool, str]]


# Printed by the figure generators' --check, and only when Arial is not installed:
# FreeType then renders a fallback font, so a byte comparison with the committed
# files is impossible rather than failed. The committed bytes are still pinned by
# the submission_figures check below and by verify_figure_specs.py in CI.
ARIAL_SKIP = "SKIP: byte comparison needs Arial"


def _cmd(*args: str, must_contain: str | None = None,
         accept_arial_skip: bool = False) -> Callable[[], tuple[bool, str]]:
    def run() -> tuple[bool, str]:
        proc = subprocess.run([PY, *args], cwd=REPO, capture_output=True, text=True)
        out = (proc.stdout + proc.stderr).strip()
        lines = [ln for ln in out.splitlines() if ln.strip() and "Warning" not in ln and "df[" not in ln]
        tail = lines[-1] if lines else ""
        if (accept_arial_skip and proc.returncode == 0 and ARIAL_SKIP in out
                and (must_contain is None or must_contain not in out)):
            return True, "SKIP (Arial not installed): byte comparison not possible here; committed bytes pinned by SHA256SUMS"
        ok = proc.returncode == 0 and (must_contain is None or must_contain in out)
        if not ok and proc.returncode == 0 and must_contain:
            tail = f"expected {must_contain!r} in output; last line: {tail}"
        return ok, tail[:160]

    return run


def _no_drift(inner: Callable[[], tuple[bool, str]], *paths: str) -> Callable[[], tuple[bool, str]]:
    """Run ``inner`` and fail if it rewrote any of ``paths`` with different bytes."""

    def run() -> tuple[bool, str]:
        before = {p: (REPO / p).read_bytes() for p in paths}
        ok, msg = inner()
        drifted = [p for p in paths if (REPO / p).read_bytes() != before[p]]
        for p in drifted:
            (REPO / p).write_bytes(before[p])  # leave the working tree as we found it
        if drifted:
            return False, f"regenerated output differs from the committed copy: {', '.join(drifted)}"
        return ok, msg

    return run


def _figure_checksums() -> tuple[bool, str]:
    folder = REPO / "figures" / "submission"
    bad, n = [], 0
    for line in (folder / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, name = line.split(maxsplit=1)
        n += 1
        path = folder / name.strip()
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            bad.append(name.strip())
    needed = {f"Fig{i}.tif" for i in range(1, 9)} | {f"S{i}_Fig.tif" for i in range(1, 6)}
    listed = {ln.split(maxsplit=1)[1].strip() for ln in (folder / "SHA256SUMS.txt").read_text().splitlines() if ln.strip()}
    missing = sorted(needed - listed)
    if bad or missing:
        return False, f"mismatch: {bad}; not listed: {missing}"
    return True, f"{n} files match SHA256SUMS.txt (Fig 1-8, S1-S5 TIFF + PNG)"


def _s4_builds() -> tuple[bool, str]:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "S4_Text.docx"
        proc = subprocess.run(
            [PY, "docs/manuscript/si/S4_Text_builder.py", "--out", str(out)], cwd=REPO, capture_output=True, text=True
        )
        if proc.returncode != 0 or not out.is_file():
            return False, (proc.stderr.strip().splitlines() or ["builder failed"])[-1][:160]
        # the built document must carry Tables A-H in order and every pinned value it is built from
        paras = [re.sub(r"<[^>]+>", "", x) for x in
                 zipfile.ZipFile(out).read("word/document.xml").decode("utf-8").split("</w:p>")]
        text = "\n".join(paras)
        sdg = (REPO / "src/comavi/backends/stab_ddg.py").read_text(encoding="utf-8")
        pins = re.findall(r'^(?:THERMOMPNN|STABDDG)_\w*(?:COMMIT|SHA256) = "([0-9a-f]+)"', sdg, re.M)
        dois = re.findall(r"10\.5281/zenodo\.\d+", (REPO / "README.md").read_text(encoding="utf-8"))
        caps = [m.group(1) for m in (re.match(r"Table ([A-Z])\. ", x) for x in paras) if m]
        missing = [v for v in pins + sorted(set(dois)) + ["Operating-point cutoff sweep", "Pinned model checkpoints", "Thermodynamic antisymmetry audit"]
                   if v not in text]
        if caps != list("ABCDEFGH") or len(pins) != 5 or len(set(dois)) < 2 or missing:
            return False, f"S4_Text.docx content check failed: tables {caps}, {len(pins)} pins, missing {missing[:3]}"
        return True, (f"built S4_Text.docx ({out.stat().st_size} bytes, sha256 "
                      f"{hashlib.sha256(out.read_bytes()).hexdigest()[:12]}; Tables A-H, {len(pins)} pins, "
                      f"{len(set(dois))} DOIs)")


CHECKS: list[Check] = [
    Check("stage6_canonical", "FoldX 5.1 benchmark (ISDS-v1)", _cmd(
        "verification/verify_stage6.py",
        "--intermediate", "inputs/intermediate/comavi_v7_results_with_nbhd.csv",
        "--am", "inputs/AM_variants_comavi_mechanism_test.xlsx",
        "--scripts-dir", "scripts",
        "--canonical", "reference_outputs/scored_61var_canonical.csv",
        must_contain="[PASS]",
    )),
    Check("headlines_rederived", "FoldX 5.1 benchmark (ISDS-v1)",
          _cmd("verification/rederive_headlines_v11.py", must_contain="PASS")),
    Check("ledger_token_basis", "FoldX 5.1 benchmark (ISDS-v1)",
          _cmd("scripts/verify_ledger_token_basis.py", must_contain="PASS")),
    Check("citation_provenance", "FoldX 5.1 benchmark (ISDS-v1)",
          _cmd("scripts/check_citation_provenance.py", "--check",
               "--ledger", "reference_outputs/COMAVI_evidence_ledger.csv",
               "--registry", "reference_outputs/citation_registry.csv",
               must_contain="PASS")),
    Check("tier_construction", "FoldX 5.1 benchmark (ISDS-v1)",
          _no_drift(_cmd("scripts/verify_tier_construction.py"), "reference_outputs/COMAVI_tier_construction.json")),
    Check("denominators", "FoldX 5.1 benchmark (ISDS-v1)",
          _cmd("scripts/verify_denominators.py", must_contain="PASS")),
    Check("frozen_v7_boundary", "FoldX 5.1 benchmark (ISDS-v1)",
          _cmd("scripts/verify_frozen_v7_boundary.py", must_contain="verified")),
    Check("mit_ml_threshold_sweep", "MIT ML models (ISDS-v2) and cutoffs",
          _cmd("validation/open_backend_benchmark/build_adr0023_uniform2x_summary.py", "--check", must_contain="PASS")),
    Check("dna_axis_locked_inputs", "MIT ML models (ISDS-v2) and cutoffs",
          _cmd("validation/dna_axis_beta1/run_locked_analysis.py", "--verify-only", must_contain="PASS")),
    Check("fig8_determinism", "Figures and supporting text",
          _cmd("figures/submission/make_fig8_generalizability_boundaries.py", "--check", must_contain="PASS",
               accept_arial_skip=True)),
    Check("s5_fig_determinism", "Figures and supporting text",
          _cmd("figures/submission/make_s5_cutoff_sweep.py", "--check", must_contain="PASS",
               accept_arial_skip=True)),
    Check("submission_figures", "Figures and supporting text", _figure_checksums),
    Check("s4_text_builds", "Figures and supporting text", _s4_builds),
]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify every Paper 1 result offline.")
    ap.add_argument("--list", action="store_true", help="list checks and exit")
    ap.add_argument("--only", nargs="+", metavar="CHECK", help="run only these checks")
    args = ap.parse_args(argv)

    if args.list:
        for c in CHECKS:
            print(f"{c.name:24s} {c.group}")
        return 0
    selected = CHECKS
    if args.only:
        unknown = set(args.only) - {c.name for c in CHECKS}
        if unknown:
            ap.error(f"unknown check(s): {', '.join(sorted(unknown))}")
        selected = [c for c in CHECKS if c.name in args.only]

    print(f"Paper 1 reproducibility — {len(selected)} check(s), repository {REPO}\n")
    results = []
    skipped = 0
    group = None
    for c in selected:
        if c.group != group:
            group = c.group
            print(f"{group}")
        t0 = time.perf_counter()
        try:
            ok, msg = c.run()
        except Exception as exc:  # report, never hide, an unexpected failure
            ok, msg = False, f"{type(exc).__name__}: {exc}"
        dt = time.perf_counter() - t0
        results.append(ok)
        skipped += ok and msg.startswith("SKIP")
        status = ("SKIP" if msg.startswith("SKIP") else "PASS") if ok else "FAIL"
        print(f"  [{status}] {c.name:24s} {dt:6.1f}s  {msg}", flush=True)

    n_ok = sum(results)
    print(f"\n{n_ok}/{len(results)} checks passed"
          + (f" ({skipped} skipped: Arial is not installed on this machine)" if skipped else ""))
    if n_ok == len(results):
        print("PAPER 1 REPRODUCIBILITY: PASS")
        return 0
    print("PAPER 1 REPRODUCIBILITY: FAIL")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
