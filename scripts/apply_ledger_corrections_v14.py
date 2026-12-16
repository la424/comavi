#!/usr/bin/env python3
"""v14.0 (ADR 0025) — Citation-verified ground-truth rebaseline (n = 54 graded).

Applies the five approved expectation-cell corrections from the v14.0 citation
and primary-source audit (F7-F15):

  - mlh1_pms2 K618E   binding       neutral -> unknown  (withdrawn; ungraded)
  - pi3k      N564D   fold_complex  neutral -> unknown  (withdrawn)
  - pi3k      N564D   binding       neutral -> destab   (Wu 2009; Jaiswal 2009)
  - troponin_ic R145G binding       neutral -> destab   (Lindhout 2002 NMR; direct, non-either_axis)
  - troponin_ic R145Q binding       neutral -> unknown  (withdrawn; ungraded)

All FoldX 5.1 energies, structural-context features, tiers, and ISDS-v1 scores
are held strictly fixed and asserted unchanged bit-for-bit.

Usage:
    python scripts/apply_ledger_corrections_v14.py [--dry-run] [--check]
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import apply_concordance_v5 as ac  # noqa: E402
from apply_ledger_corrections_v76 import _cell, rederive  # noqa: E402

CANONICAL = ROOT / "reference_outputs" / "scored_61var_canonical.csv"
LEDGER = ROOT / "reference_outputs" / "COMAVI_evidence_ledger.csv"
SNAPSHOT = ROOT / "reference_outputs" / "scored_61var_canonical.pre_v14_20261216.csv"

COL = {
    "monomer": "expected_ddg_monomer",
    "fold_complex": "expected_ddg_fold_complex",
    "binding": "expected_ddg_binding",
}

# (system, variant, axis, from_token, to_token)
MOVES = [
    ("mlh1_pms2", "K618E", "binding", "neutral", "unknown"),
    ("pi3k", "N564D", "fold_complex", "neutral", "unknown"),
    ("pi3k", "N564D", "binding", "neutral", "destab"),
    ("troponin_ic", "R145G", "binding", "neutral", "destab"),
    ("troponin_ic", "R145Q", "binding", "neutral", "unknown"),
]

CHANGED_KEYS = {(s, v) for s, v, *_ in MOVES}
EXPECTED_EITHER_AXIS = {
    ("brca1_bard1", "V11G"),
    ("mlh1_pms2", "L749P"),
    ("mlh1_pms2", "Q542L"),
    ("smad4_smad3", "D351H"),
    ("smad4_smad3", "R361C"),
    ("smad4_smad3", "I500V"),
}


def patch_canonical(dry_run: bool) -> pd.DataFrame:
    orig = pd.read_csv(CANONICAL, low_memory=False)
    base = orig.copy()

    # Verify assembled_expectation_scope stays strictly the 6 complex-amount variants (R145G & N564D are direct)
    scope_set = set(
        zip(
            base.loc[base["assembled_expectation_scope"].fillna("") == ac.EITHER_ASSEMBLED_AXIS, "system"],
            base.loc[base["assembled_expectation_scope"].fillna("") == ac.EITHER_ASSEMBLED_AXIS, "variant"],
        )
    )
    if scope_set != EXPECTED_EITHER_AXIS:
        raise SystemExit(f"ABORT: unexpected either_axis set: {sorted(scope_set)}")

    for system, variant, axis, frm, to in MOVES:
        col = COL[axis]
        m = (base["system"] == system) & (base["variant"] == variant)
        if m.sum() != 1:
            raise SystemExit(f"ABORT: {system}/{variant} matched {m.sum()} rows")
        got = _cell(base.loc[m, col].iloc[0])
        if got != frm:
            raise SystemExit(f"ABORT: canonical {system}/{variant} {col} is {got!r}, expected {frm!r}")
        base.loc[m, col] = to

    # Re-derive ONLY the token-dependent grading/agreement columns on the moved table
    red = rederive(base)

    # Re-apply recorded grading exclusions (R1699L, R1699Q)
    tags = [t for t, _ in ac.THRESHOLD_SPECS]
    grade_str_cols = (
        [f"{pre}mech_consistency_{t}" for pre in ("", "nbhd_") for t in tags]
        + ["mech_consistency_summary", "nbhd_mech_consistency_summary"]
    )
    exc = "mech_graded_excluded_reason"
    if exc in base.columns:
        excluded_keys = set(
            map(
                tuple,
                base.loc[base[exc].notna() & (base[exc].astype(str).str.strip() != ""), ["system", "variant"]].values,
            )
        )
        m_exc = red.apply(lambda r: (r["system"], r["variant"]) in excluded_keys, axis=1)
        for c in grade_str_cols:
            if c in red.columns:
                red.loc[m_exc, c] = np.nan

    # Replace literal "N/A" strings with NaN for pandas round-trip idempotency (matches v3.0-methods pin)
    for c in grade_str_cols:
        if c in red.columns:
            red.loc[red[c].astype(str) == "N/A", c] = np.nan

    # Merge updated expectation + re-derived grading/agreement columns onto orig ONLY for the 4 changed variants
    # so untouched rows remain byte-for-byte identical to pre-v14 canonical.
    out = orig.copy()
    derived_cols = (
        list(COL.values())
        + ["expected_mech_class", "axis_signature"]
        + [f"{pre}mech_consistency_{t}" for pre in ("", "nbhd_") for t in tags]
        + [f"{pre}mech_false_positive_axes_{t}" for pre in ("", "nbhd_") for t in tags]
        + [f"{pre}mech_missed_positive_axes_{t}" for pre in ("", "nbhd_") for t in tags]
        + ["mech_consistency_summary", "nbhd_mech_consistency_summary",
           "mech_consistency_threshold_stable", "nbhd_mech_consistency_threshold_stable"]
        + [f"structural_agreement_n_{t}" for t in tags]
        + [f"structural_agreement_d_{t}" for t in tags]
        + [f"structural_agreement_{t}" for t in tags]
        + [f"directional_agreement_full_{t}" for t in tags]
        + [f"directional_agreement_half_{t}" for t in tags]
        + [f"directional_agreement_d_{t}" for t in tags]
        + [f"directional_agreement_{t}" for t in tags]
    )

    for idx, r in out.iterrows():
        key = (r["system"], r["variant"])
        if key not in CHANGED_KEYS:
            continue
        for c in derived_cols:
            if c == "axis_signature":
                continue
            if c in out.columns and c in red.columns:
                out.at[idx, c] = red.at[idx, c]
        # Propagate axis_signature cleanly
        cls = out.at[idx, "expected_mech_class"]
        if cls in ("structurally_uncommitted", "interface_uncommitted_magnitude"):
            out.at[idx, "axis_signature"] = "uncommitted"
        else:
            out.at[idx, "axis_signature"] = ac.derive_axis_signature(out.loc[idx])

    # Hard assertion: ZERO FoldX energy / structural / tier / ISDS-v1 columns changed!
    frozen_prefixes = ("ddg_", "monomer_", "multi_", "comavi_tier", "isds_v1", "mech_t", "nbhd_mech_t", "am_", "phenotype", "role")
    for c in orig.columns:
        if any(c.startswith(p) for p in frozen_prefixes):
            for idx in orig.index:
                if _cell(orig.at[idx, c]) != _cell(out.at[idx, c]):
                    raise AssertionError(f"FROZEN COLUMN CHANGED at row {idx} col {c}: {orig.at[idx, c]!r} -> {out.at[idx, c]!r}")

    # Summary checks
    grades_t25 = out["mech_consistency_t25"].isin({"consistent", "partial", "inconsistent"})
    n_graded = int(grades_t25.sum())
    n_d = int((grades_t25 & (out["expected_mech_class"] != "structurally_silent")).sum())
    n_nd = int((grades_t25 & (out["expected_mech_class"] == "structurally_silent")).sum())
    print(f"  v14.0 canonical: n_graded={n_graded} ({n_d} D / {n_nd} ND)")
    assert (n_graded, n_d, n_nd) == (54, 31, 23), f"Expected (54, 31, 23), got {(n_graded, n_d, n_nd)}"

    if not dry_run:
        if not SNAPSHOT.exists():
            shutil.copy2(CANONICAL, SNAPSHOT)
            print(f"  archived -> {SNAPSHOT.name}")
        out.to_csv(CANONICAL, index=False)
        print(f"  wrote    -> {CANONICAL.name}")
    return out


def check() -> int:
    df = pd.read_csv(CANONICAL, low_memory=False)
    led = pd.read_csv(LEDGER)
    bad = []
    for system, variant, axis, _frm, to in MOVES:
        r = df[(df.system == system) & (df.variant == variant)]
        if _cell(r[COL[axis]].iloc[0]) != to:
            bad.append(f"canonical {system}/{variant} {axis} != {to}")
        lr = led[(led.system == system) & (led.variant == variant) & (led.axis == axis)]
        if to == "unknown":
            if len(lr) != 0:
                bad.append(f"ledger {system}/{variant}/{axis} should be absent")
        else:
            if len(lr) != 1 or str(lr.expected_token.iloc[0]) != to:
                bad.append(f"ledger {system}/{variant}/{axis} != {to}")
    if len(led) != 96:
        bad.append(f"ledger has {len(led)} rows, expected 96")
    if bad:
        print("FAIL: v14.0 corrections check failed:")
        for b in bad:
            print("  ", b)
        return 1
    print("PASS: v14.0 corrections verified (5 moves, 96 committed axes, n=54 graded).")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.check:
        return check()
    patch_canonical(a.dry_run)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
