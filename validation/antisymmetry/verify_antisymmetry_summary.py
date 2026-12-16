#!/usr/bin/env python3
"""Verify exact reproduction of antisymmetry_two_stratum_summary.csv from raw outputs."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

OUT = Path(__file__).resolve().parent / "out"
FOLDX_CSV = OUT / "foldx_antisymmetry_63.csv"
ML_JSONL = OUT / "ml_antisymmetry_146.jsonl"
SUMMARY_CSV = OUT / "antisymmetry_two_stratum_summary.csv"


def _fmt(v: float | None) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    return str(round(float(v), 4))


def compute_row(stratum: str, engine: str, scale: str, fwds: list[float], revs: list[float], sds: list[float] | None, sums: list[float] | None = None):
    f = np.asarray(fwds, dtype=float)
    r = np.asarray(revs, dtype=float)
    s = np.asarray(sums, dtype=float) if sums is not None else (f + r)
    n = len(f)
    r_p = float(stats.pearsonr(f, r).statistic)
    r_s = float(stats.spearmanr(f, r).statistic)
    b_mean = float(np.mean(s))
    b_med = float(np.median(s))
    max_abs = float(np.max(np.abs(s)))
    if np.allclose(s, 0.0, atol=1e-12):
        ci_lo, ci_hi = 0.0, 0.0
        t_p, w_p = None, None
    else:
        se = float(np.std(s, ddof=1) / math.sqrt(n))
        tcrit = float(stats.t.ppf(0.975, df=n - 1))
        ci_lo = b_mean - tcrit * se
        ci_hi = b_mean + tcrit * se
        t_p = float(stats.ttest_1samp(s, 0.0).pvalue)
        nz = s[np.abs(s) > 1e-12]
        w_p = float(stats.wilcoxon(nz).pvalue) if len(nz) > 0 else None
    mean_sd = float(np.mean(sds)) if sds else None
    return {
        "stratum": stratum,
        "engine": engine,
        "scale": scale,
        "n": str(n),
        "r_pearson": _fmt(r_p),
        "r_spearman": _fmt(r_s),
        "bias_mean": _fmt(b_mean),
        "bias_median": _fmt(b_med),
        "ci95_low": _fmt(ci_lo),
        "ci95_high": _fmt(ci_hi),
        "t_p": _fmt(t_p),
        "wilcoxon_p": _fmt(w_p),
        "mean_mc_or_rep_sd": _fmt(mean_sd),
        "max_abs_sum": _fmt(max_abs),
    }


def main() -> int:
    fx_rows = list(csv.DictReader(FOLDX_CSV.open("r", encoding="utf-8")))
    ml_rows = [json.loads(line) for line in ML_JSONL.open("r", encoding="utf-8") if line.strip()]
    ml_by = {(r["engine"], r["direction"], r["system"], r["variant"]): r for r in ml_rows}

    def fx_slice(pred):
        sub = [r for r in fx_rows if pred(r)]
        return (
            [float(r["ddg_fwd"]) for r in sub],
            [float(r["ddg_rev"]) for r in sub],
            [(float(r["sd_fwd"]) + float(r["sd_rev"])) / 2.0 for r in sub],
            [float(r["sum_fwd_rev"]) for r in sub],
        )

    def ml_slice(engine: str, pred, field: str, sd_field: str | None):
        sub = [r for r in fx_rows if pred(r)]
        fwds, revs, sds = [], [], []
        for r in sub:
            rf = ml_by[(engine, "forward", r["system"], r["variant"])]
            rr = ml_by[(engine, "reverse", r["system"], r["variant"])]
            fwds.append(float(rf[field]))
            revs.append(float(rr[field]))
            if sd_field and rf[sd_field] is not None and rr[sd_field] is not None:
                sds.append((float(rf[sd_field]) + float(rr[sd_field])) / 2.0)
        return fwds, revs, (sds if sds else None)

    rebuilt = [
        compute_row("Monomer fold (1JNX)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["system"] == "BRCA1 BRCT")),
        compute_row("Monomer fold (1JNX)", "ThermoMPNN", "raw", *ml_slice("thermompnn", lambda r: r["system"] == "BRCA1 BRCT", "ddg_raw", None)),
        compute_row("Monomer fold (1JNX)", "ThermoMPNN", "2x-scaled (ADR 0023)", *ml_slice("thermompnn", lambda r: r["system"] == "BRCA1 BRCT", "ddg_calibrated", None)),
        compute_row("Monomer fold (1JNX)", "StaB-ddG (fold)", "raw", *ml_slice("stab_ddg_fold", lambda r: r["system"] == "BRCA1 BRCT", "ddg_raw", "mc_sd_raw")),
        compute_row("Monomer fold (1JNX)", "StaB-ddG (fold)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_fold", lambda r: r["system"] == "BRCA1 BRCT", "ddg_calibrated", "mc_sd_calibrated")),
        compute_row("Binding, all (1BRS+2HHB+1JTG)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["axis"] == "Binding")),
        compute_row("Binding, all (1BRS+2HHB+1JTG)", "StaB-ddG (bind)", "raw", *ml_slice("stab_ddg_bind", lambda r: r["axis"] == "Binding", "ddg_raw", "mc_sd_raw")),
        compute_row("Binding, all (1BRS+2HHB+1JTG)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_bind", lambda r: r["axis"] == "Binding", "ddg_calibrated", "mc_sd_calibrated")),
        compute_row("Binding, non-1BRS held out (2HHB+1JTG)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["system"] in ("Hb tetramer", "TEM1-BLIP"))),
        compute_row("Binding, non-1BRS held out (2HHB+1JTG)", "StaB-ddG (bind)", "raw", *ml_slice("stab_ddg_bind", lambda r: r["system"] in ("Hb tetramer", "TEM1-BLIP"), "ddg_raw", "mc_sd_raw")),
        compute_row("Binding, non-1BRS held out (2HHB+1JTG)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_bind", lambda r: r["system"] in ("Hb tetramer", "TEM1-BLIP"), "ddg_calibrated", "mc_sd_calibrated")),
        compute_row("Binding: Barnase-barstar (1BRS, SKEMPI train)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["system"] == "Barnase-barstar")),
        compute_row("Binding: Barnase-barstar (1BRS, SKEMPI train)", "StaB-ddG (bind)", "raw", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "Barnase-barstar", "ddg_raw", "mc_sd_raw")),
        compute_row("Binding: Barnase-barstar (1BRS, SKEMPI train)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "Barnase-barstar", "ddg_calibrated", "mc_sd_calibrated")),
        compute_row("Binding: Hb tetramer (2HHB)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["system"] == "Hb tetramer")),
        compute_row("Binding: Hb tetramer (2HHB)", "StaB-ddG (bind)", "raw", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "Hb tetramer", "ddg_raw", "mc_sd_raw")),
        compute_row("Binding: Hb tetramer (2HHB)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "Hb tetramer", "ddg_calibrated", "mc_sd_calibrated")),
        compute_row("Binding: TEM1-BLIP (1JTG, SKEMPI test)", "FoldX 5.1", "raw (kcal/mol)", *fx_slice(lambda r: r["system"] == "TEM1-BLIP")),
        compute_row("Binding: TEM1-BLIP (1JTG, SKEMPI test)", "StaB-ddG (bind)", "raw", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "TEM1-BLIP", "ddg_raw", "mc_sd_raw")),
        compute_row("Binding: TEM1-BLIP (1JTG, SKEMPI test)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)", *ml_slice("stab_ddg_bind", lambda r: r["system"] == "TEM1-BLIP", "ddg_calibrated", "mc_sd_calibrated")),
    ]

    committed = list(csv.DictReader(SUMMARY_CSV.open("r", encoding="utf-8")))
    assert len(rebuilt) == len(committed), f"Row count mismatch: {len(rebuilt)} vs {len(committed)}"

    mismatches = []
    for idx, (got, exp) in enumerate(zip(rebuilt, committed)):
        for k in exp.keys():
            if got[k] != exp[k]:
                mismatches.append((idx, got["stratum"], got["engine"], got["scale"], k, got[k], exp[k]))

    if mismatches:
        print(f"FAIL: {len(mismatches)} cell mismatches:")
        for m in mismatches:
            print(" ", m)
        return 1

    print(f"PASS: all {len(rebuilt)} rows of {SUMMARY_CSV.name} reproduce identically from raw FoldX + ML outputs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
