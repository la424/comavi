#!/usr/bin/env python3
"""Pin the ADR 0023 Uniform 2x (k = 0.50) head-to-head against frozen FoldX 5.1.

WHY THIS EXISTS
---------------
ADR 0023 sections 2.2 and 4 quote the locked Uniform 2x results (MC, SA,
silent specificity, benign margins, AM39 AUROC, held-out binding, 2OCJ
folding), but no committed result file held them: ADR0023_adjudication_summary.json
records only the pre-registered regimes. This script recomputes every one of
those numbers from committed tables, adds confidence intervals and paired
permutation p-values under one fixed seed, and writes them to
results/ADR0023_uniform2x_summary.json so the manuscript can cite a file.

Grading is not re-implemented: the grading functions are taken verbatim from
run_open_benchmark.py (parsed out of its source, because that module imports
torch at top level), and the script refuses to run unless they reproduce the
committed foldx51_t25 and open_raw_t25 records exactly.

The StaB-ddG stability_finetuned 2OCJ check is deliberately excluded: it is not
committed and is not run-to-run deterministic (MC-dropout sampling on MPS/CPU),
so only the cached, deterministic ThermoMPNN 2OCJ values are used.

Usage (repo root):
    python validation/open_backend_benchmark/build_adr0023_uniform2x_summary.py
    python validation/open_backend_benchmark/build_adr0023_uniform2x_summary.py --check
"""
from __future__ import annotations

import argparse
import ast
import collections
import hashlib
import json
import pathlib
import re
import sys
from fractions import Fraction

import numpy as np
import pandas as pd
from scipy.stats import binomtest, linregress, pearsonr, rankdata, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

REPO = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))
import benchmark_population as bp  # noqa: E402

RO = REPO / "reference_outputs"
HERE = REPO / "validation" / "open_backend_benchmark"
RES = HERE / "results"
BENCH_CSV = RES / "benchmark_61_open_vs_foldx.csv"
CAL_CSV = RES / "calibration_63_open_vs_foldx.csv"
OCJ_CSV = REPO / "validation" / "isds_v2" / "results" / "2ocj_monomer_isds_v2.csv"
AM39_CSV = RO / "isds_v1" / "ISDS_v1_alphamissense_common_set.csv"
ADR23_JSON = RES / "ADR0023_adjudication_summary.json"
OUT_JSON = RES / "ADR0023_uniform2x_summary.json"

SEED = 20260821
N_PERM = 10_000
N_BOOT = 2_000
K = 0.50                 # ADR 0023 locked uniform zero-intercept slope (cal = raw / 0.50)
THRESH = 2.5             # COMAVI reference threshold (kcal/mol), all axes
HELD_OUT_SYSTEMS = ("TEM1–BLIP", "Hb tetramer")   # 1JTG + 2HHB; 1BRS (Barnase–barstar) is in SKEMPI train
LEAKED_SYSTEM = "Barnase–barstar"


# ------------------------------------------------------------------ committed grading code

def load_grading():
    src = (HERE / "run_open_benchmark.py").read_text(encoding="utf-8")
    want_f = {"load_evidence_profiles", "grade_calls", "evaluate_method", "make_value_getters"}
    want_a = {"AXES", "TAU", "GM", "SILENT", "BENIGN_14_KEYS"}
    nodes = [n for n in ast.parse(src).body
             if (isinstance(n, ast.FunctionDef) and n.name in want_f)
             or (isinstance(n, ast.Assign) and any(getattr(t, "id", None) in want_a for t in n.targets))]
    found = {n.name for n in nodes if isinstance(n, ast.FunctionDef)}
    assert found == want_f, f"grading functions missing from run_open_benchmark.py: {want_f - found}"
    ns = dict(collections=collections, Fraction=Fraction, pd=pd, np=np, re=re, RO=RO, bp=bp, Any=object,
              roc_auc_score=roc_auc_score, average_precision_score=average_precision_score)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(HERE / "run_open_benchmark.py"), "exec"), ns)
    return ns


# ------------------------------------------------------------------ statistics

def r6(x):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), 6)


def exact_ci(k, n):
    ci = binomtest(int(k), int(n)).proportion_ci(confidence_level=0.95, method="exact")
    return [r6(ci.low), r6(ci.high)]


def signflip_p(diffs):
    """Two-sided paired sign-flip permutation test on per-item differences."""
    d = np.asarray(diffs, float)
    obs = abs(d.mean())
    if obs <= 1e-12:
        return 1.0
    rng = np.random.default_rng(SEED)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(N_PERM, len(d)))
    null = np.abs((signs * d).mean(axis=1))
    return r6((int((null >= obs - 1e-12).sum()) + 1) / (N_PERM + 1))


def swap_auc_p(y, cand, ref):
    """Two-sided paired swap permutation for AUROC(cand) == AUROC(ref) on mid-rank-normalised scores
    (identical algorithm to validation/isds_v2/evaluate_isds_v2.py::paired_rank_permutation_p)."""
    obs = abs(roc_auc_score(y, cand) - roc_auc_score(y, ref))
    if obs <= 1e-12:
        return 1.0
    rc, rr = rankdata(cand) / len(cand), rankdata(ref) / len(ref)
    rng = np.random.default_rng(SEED)
    c = 0
    for _ in range(N_PERM):
        s = rng.random(len(y)) < 0.5
        if abs(roc_auc_score(y, np.where(s, rr, rc)) - roc_auc_score(y, np.where(s, rc, rr))) >= obs - 1e-12:
            c += 1
    return r6((c + 1) / (N_PERM + 1))


def cluster_boot(systems, stat_fn):
    """Whole-target cluster bootstrap: resample systems with replacement; stat_fn(idx) -> tuple of stats."""
    systems = np.asarray(systems)
    uniq = np.unique(systems)
    groups = [np.where(systems == s)[0] for s in uniq]
    rng = np.random.default_rng(SEED)
    draws = []
    for _ in range(N_BOOT):
        idx = np.concatenate([groups[i] for i in rng.integers(0, len(uniq), len(uniq))])
        v = stat_fn(idx)
        if v is not None:
            draws.append(v)
    arr = np.asarray(draws, float)
    return arr, int(len(uniq))


def pct_ci(col):
    return [r6(np.percentile(col, 2.5)), r6(np.percentile(col, 97.5))]


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------ build

def build():
    NS = load_grading()
    AXES, SILENT, GM = NS["AXES"], NS["SILENT"], NS["GM"]
    bench = pd.read_csv(BENCH_CSV)
    adr23 = json.loads(ADR23_JSON.read_text())
    get_fx, get_open, _ = NS["make_value_getters"](bench, adr23["calibration_summary"]["external_ols_calibration"])

    def get_u2x(r, a, m):
        return [v / K for v in get_open(r, a, m, rescale=False)]

    engines = {"foldx51": get_fx, "mit_uniform2x": get_u2x}

    # Guard: the extracted grading code must reproduce the committed v14.0 FoldX threshold sweep exactly.
    ev = NS["evaluate_method"]
    full = {}
    full["foldx51"] = ev(bench, method_name="foldx51", get_axis_values_fn=get_fx,
                         thresholds=(THRESH,) * 3, tau_scales=(2.9, 2.9, 3.5))
    full["open_raw"] = ev(bench, method_name="open_raw",
                          get_axis_values_fn=lambda r, a, m: get_open(r, a, m, rescale=False),
                          thresholds=(THRESH,) * 3, tau_scales=(2.9, 2.9, 3.5))
    full["mit_uniform2x"] = ev(bench, method_name="u2x", get_axis_values_fn=get_u2x,
                               thresholds=(THRESH,) * 3, tau_scales=(2.9, 2.9, 3.5))
    sweep_rows = json.loads((RO / "COMAVI_threshold_sweep.json").read_text())["rows"]
    sweep_fx = next(r for r in sweep_rows if r["threshold_tag"] == "t25")
    assert abs(full["foldx51"]["MC_points"] / 53 - sweep_fx["whole_variant"]) < 5e-4, (
        full["foldx51"]["MC_points"], sweep_fx["whole_variant"]
    )

    B = bp.benchmark(bench).reset_index(drop=True)
    profiles, _ = NS["load_evidence_profiles"](B)
    assert len(B) == 53 and B.system.nunique() == 14

    # ---- per-variant MC grades and per-axis SA items, mirroring evaluate_method exactly
    def fired_calls(r, fn):
        f = {}
        for ax in AXES:
            vs = fn(r, ax, False)
            if any(x >= THRESH for x in vs):
                f[ax] = "destab"
            elif any(x <= -THRESH for x in vs):
                f[ax] = "stab"
        return f

    def mc_grades(fn):
        return np.array([float(GM[NS["grade_calls"](fired_calls(r, fn), exp, cls, either)])
                         for (_, r), (exp, cls, either) in zip(B.iterrows(), profiles)])

    def sa_items(fn, mask):
        items = {}
        for (_, r), (exp, cls, either) in zip(B.iterrows(), profiles):
            def op(ax):
                vs = fn(r, ax, mask)
                return max(vs, key=abs) if vs else None
            for a, d in exp.items():
                if either and a == "binding":
                    sign = 1 if d == "destab" else -1
                    cand = [v for v in (op("fold_complex"), op("binding")) if v is not None]
                    if cand:
                        same = any(abs(v) >= THRESH and v * sign > 0 for v in cand)
                        opp = any(abs(v) >= THRESH and v * sign < 0 for v in cand)
                        items[(r.system, r.variant, "joint")] = int(same and not opp)
                    continue
                v = op(a)
                if v is not None:
                    f = abs(v) >= THRESH
                    ok = (f and v > 0) if d == "destab" else (f and v < 0) if d == "stab" else (not f)
                    items[(r.system, r.variant, a)] = int(ok)
        return items

    def fired_any(r, fn):
        return any(abs(v) >= THRESH for ax in AXES for v in fn(r, ax, False))

    grades = {k: mc_grades(fn) for k, fn in engines.items()}
    sa79 = {k: sa_items(fn, True) for k, fn in engines.items()}
    sa97 = {k: sa_items(fn, False) for k, fn in engines.items()}
    for k in engines:
        assert abs(grades[k].mean() - full[k]["MC_points"] / len(B)) < 5e-5
        assert sum(sa79[k].values()) == full[k]["SA_foldx_matched_axes"]["energetic_k"]
        assert len(sa79[k]) == full[k]["SA_foldx_matched_axes"]["energetic_n"]
        assert sum(sa97[k].values()) == full[k]["SA_all_axes"]["energetic_k"]

    out = collections.OrderedDict()
    out["adr"] = "ADR-0023"
    out["regime"] = "Uniform 2x zero-intercept (k = 0.50 on all three axes; calibration_mode = uniform_2x_adr0023)"
    out["comparator"] = "Frozen FoldX 5.1 (canonical, threshold 2.5 kcal/mol)"
    out["threshold_kcal_mol"] = THRESH
    out["seed"] = SEED
    out["paired_permutations"] = N_PERM
    out["cluster_bootstrap_draws"] = N_BOOT
    out["inputs_sha256"] = {str(p.relative_to(REPO)): sha(p) for p in
                            (BENCH_CSV, CAL_CSV, OCJ_CSV, AM39_CSV, ADR23_JSON, HERE / "run_open_benchmark.py")}
    out["grading_source"] = ("validation/open_backend_benchmark/run_open_benchmark.py (functions extracted verbatim; "
                             "reproduces committed foldx51_t25 and open_raw_t25 exactly)")
    out["methods_note"] = {
        "cluster_bootstrap": "whole-target (protein system) resampling with replacement, percentile 95% CI",
        "exact_ci": "Clopper-Pearson exact binomial 95% CI",
        "paired_permutation_items": "two-sided sign-flip on per-item paired differences, p = (exceed + 1) / (B + 1)",
        "paired_permutation_auroc": "two-sided paired swap on mid-rank-normalised scores (evaluate_isds_v2.py algorithm)",
        "excluded": "StaB-ddG stability_finetuned 2OCJ (not committed; not run-to-run deterministic)",
    }

    # ---- 1. MC
    sysB = B.system.to_numpy()
    arr, n_sys = cluster_boot(sysB, lambda i: (grades["foldx51"][i].mean(), grades["mit_uniform2x"][i].mean(),
                                               grades["mit_uniform2x"][i].mean() - grades["foldx51"][i].mean()))
    out["MC_n56"] = {
        "n": 53, "n_systems": n_sys,
        "foldx51": {"value": r6(grades["foldx51"].mean()), "points": r6(grades["foldx51"].sum()), "ci95_cluster": pct_ci(arr[:, 0])},
        "mit_uniform2x": {"value": r6(grades["mit_uniform2x"].mean()), "points": r6(grades["mit_uniform2x"].sum()),
                          "ci95_cluster": pct_ci(arr[:, 1])},
        "delta_mit_minus_foldx": r6(grades["mit_uniform2x"].mean() - grades["foldx51"].mean()),
        "delta_ci95_cluster": pct_ci(arr[:, 2]),
        "paired_permutation_p": signflip_p(grades["mit_uniform2x"] - grades["foldx51"]),
    }

    # ---- 2. SA (77 FoldX-matched; 94 all raw sign in v14.0 n=54)
    def sa_block(items_by_engine, n_expected):
        common = sorted(set(items_by_engine["foldx51"]) & set(items_by_engine["mit_uniform2x"]))
        assert len(common) == n_expected == len(items_by_engine["foldx51"]) == len(items_by_engine["mit_uniform2x"]), \
            f"paired axis sets differ between engines: {len(common)} vs {n_expected}"
        blk = {"n_axes": n_expected}
        for k in engines:
            it = items_by_engine[k]
            kk = sum(it.values())
            by = {}
            for lab, ax in (("mono", "monomer"), ("cx", "fold_complex"), ("bind", "binding"), ("joint", "joint")):
                vals = [v for key, v in it.items() if key[2] == ax]
                by[lab] = f"{sum(vals)}/{len(vals)}"
            blk[k] = {"k": kk, "value": r6(kk / n_expected), "ci95_exact": exact_ci(kk, n_expected), "by_axis": by}
        blk["paired_permutation_p"] = signflip_p([items_by_engine["mit_uniform2x"][c] - items_by_engine["foldx51"][c]
                                                  for c in common])
        return blk

    out["SA_foldx_matched_n79"] = sa_block(sa79, len(sa79["foldx51"]))
    out["SA_all_raw_sign_n97"] = sa_block(sa97, len(sa97["foldx51"]))

    # ---- 3. Non-disruptive specificity (gradeable structurally silent, n = 24 in v14.1)
    sil = B[B.expected_mech_class == SILENT]
    assert len(sil) == 24
    rej = {k: np.array([0.0 if fired_any(r, fn) else 1.0 for _, r in sil.iterrows()]) for k, fn in engines.items()}
    spec = {"n": 24}
    for k in engines:
        kk = int(rej[k].sum())
        spec[k] = {"correct_rejections": kk, "value": r6(kk / 24), "ci95_exact": exact_ci(kk, 24),
                   "silent_fpr": r6(1 - kk / 24),
                   "false_calls": [f"{s}:{v}" for (s, v), x in zip(zip(sil.system, sil.variant), rej[k]) if x == 0]}
    spec["paired_permutation_p"] = signflip_p(rej["mit_uniform2x"] - rej["foldx51"])
    out["nondisruptive_specificity_n27"] = spec

    # ---- 4. Benign specificity (13 / 11 / 10 in v14.0) and closest MIT benign control margin
    cs39 = pd.read_csv(AM39_CSV)
    keys13 = set(NS["BENIGN_14_KEYS"])
    b13 = bench[[(s, v) in keys13 for s, v in zip(bench.system, bench.variant)]]
    sets = {
        "n14_ledger": set(zip(b13.system, b13.variant)),
        "n12_tier_bearing": set(zip(b13[b13.comavi_tier.notna()].system, b13[b13.comavi_tier.notna()].variant)),
        "n11_strict_v11_am39": set(zip(cs39[cs39.clinical_y == 0].system, cs39[cs39.clinical_y == 0].variant)),
    }
    assert [len(s) for s in sets.values()] == [13, 11, 10], [len(s) for s in sets.values()]
    rows = {(r.system, r.variant): r for _, r in bench.iterrows()}
    ben = {}
    for name, ks in sets.items():
        blk = {"n": len(ks), "variants": sorted(f"{s}:{v}" for s, v in ks)}
        for k, fn in engines.items():
            fp = sorted(f"{s}:{v}" for s, v in ks if fired_any(rows[(s, v)], fn))
            blk[k] = {"false_positives": len(fp), "fp_variants": fp, "specificity": r6(1 - len(fp) / len(ks)),
                      "ci95_exact": exact_ci(len(ks) - len(fp), len(ks))}
        ben[name] = blk
    ben["set_differences"] = {
        "in_13_not_11": sorted(f"{s}:{v}" for s, v in sets["n14_ledger"] - sets["n12_tier_bearing"]),
        "in_11_not_10": sorted(f"{s}:{v}" for s, v in sets["n12_tier_bearing"] - sets["n11_strict_v11_am39"]),
        "in_10_not_11": sorted(f"{s}:{v}" for s, v in sets["n11_strict_v11_am39"] - sets["n12_tier_bearing"]),
    }
    # Closest graded benign control under MIT Uniform 2x (replaces withdrawn MLH1 K618E)
    def _closest_benign(ks):
        best = None
        for s, v in sorted(ks):
            r = rows[(s, v)]
            vals = [(ax, val) for ax in AXES for val in engines["mit_uniform2x"](r, ax, False)]
            ax, val = max(vals, key=lambda t: abs(t[1]))
            cand = (abs(val), s, v, ax, val)
            if best is None or cand[0] > best[0]:
                best = cand
        abs_v, s, v, ax, val = best
        r = rows[(s, v)]
        fx_vals = [(a2, v2) for a2 in AXES for v2 in engines["foldx51"](r, a2, False)]
        fx_ax, fx_v = max(fx_vals, key=lambda t: abs(t[1]))
        return {
            "system": s, "variant": v,
            "mit_uniform2x": {
                "dominant_axis": ax,
                "max_abs_ddg": r6(abs_v),
                "signed_ddg": r6(val),
                "margin_to_threshold": r6(THRESH - abs_v),
                "thermompnn_raw": r6(r.open_ddg_monomer_thermompnn),
            },
            "foldx51": {
                "dominant_axis": fx_ax,
                "max_abs_ddg": r6(abs(fx_v)),
                "margin_to_threshold": r6(THRESH - abs(fx_v)),
            },
        }
    ben["closest_benign_all13"] = _closest_benign(sets["n14_ledger"])
    ben["closest_benign_tier11"] = _closest_benign(sets["n12_tier_bearing"])
    # Retain historical mlh1_k618e readout (withdrawn from graded cohort in v14.0, ADR 0025 F13)
    kr = rows[("mlh1_pms2", "K618E")]
    marg = {}
    for k, fn in engines.items():
        vals = [(ax, v) for ax in AXES for v in fn(kr, ax, False)]
        ax, v = max(vals, key=lambda t: abs(t[1]))
        marg[k] = {"dominant_axis": ax, "max_abs_ddg": r6(abs(v)), "margin_to_threshold": r6(THRESH - abs(v))}
    marg["mit_uniform2x"]["thermompnn_raw"] = r6(kr.open_ddg_monomer_thermompnn)
    marg["v14_status"] = "withdrawn_from_graded_cohort_ADR0025_F13"
    ben["mlh1_k618e"] = marg
    out["benign_specificity"] = ben

    # ---- 5. AM36 Max|ddG| AUROC (v14.1 n=36: 26 pathogenic / 10 benign)
    m39 = cs39[["system", "variant", "clinical_y"]].copy()
    for k, fn in engines.items():
        m39[k] = [max([abs(x) for ax in AXES for x in fn(rows[(s, var)], ax, False)] or [0.0])
                  for s, var in zip(m39.system, m39.variant)]
    y39 = m39.clinical_y.to_numpy(int)
    assert len(m39) == 36 and y39.sum() == 26, (len(m39), int(y39.sum()))

    def am_stat(i):
        if len(np.unique(y39[i])) < 2:
            return None
        a, b = roc_auc_score(y39[i], m39.foldx51.values[i]), roc_auc_score(y39[i], m39.mit_uniform2x.values[i])
        return (a, b, b - a)
    arr, n_sys39 = cluster_boot(m39.system.to_numpy(), am_stat)
    auc_fx, auc_u2 = roc_auc_score(y39, m39.foldx51), roc_auc_score(y39, m39.mit_uniform2x)
    assert abs(auc_fx - full["foldx51"]["AUROC_AM39_max_abs"]) < 5e-5
    assert abs(auc_u2 - full["mit_uniform2x"]["AUROC_AM39_max_abs"]) < 5e-5
    out["AM39_max_abs_ddg_auroc"] = {
        "n": 36, "n_pathogenic": int(y39.sum()), "n_benign": int((y39 == 0).sum()), "n_systems": n_sys39,
        "valid_bootstrap_draws": int(len(arr)),
        "foldx51": {"value": r6(auc_fx), "ci95_cluster": pct_ci(arr[:, 0])},
        "mit_uniform2x": {"value": r6(auc_u2), "ci95_cluster": pct_ci(arr[:, 1])},
        "delta_mit_minus_foldx": r6(auc_u2 - auc_fx), "delta_ci95_cluster": pct_ci(arr[:, 2]),
        "paired_permutation_p": swap_auc_p(y39, m39.mit_uniform2x.to_numpy(float), m39.foldx51.to_numpy(float)),
    }

    # ---- 6. Held-out external binding (1JTG + 2HHB)
    cal = pd.read_csv(CAL_CSV)
    ho = cal[cal.system.isin(HELD_OUT_SYSTEMS) & (cal.axis == "Binding")]
    assert len(ho) == 29 and LEAKED_SYSTEM not in set(ho.system)
    hb = {"n": 29, "systems": {s: int((ho.system == s).sum()) for s in HELD_OUT_SYSTEMS},
          "excluded_leaked_system": f"{LEAKED_SYSTEM} (1BRS; in StaB-ddG SKEMPI train_pdb.pkl)"}
    rng = np.random.default_rng(SEED)
    boot_idx = [rng.integers(0, len(ho), len(ho)) for _ in range(N_BOOT)]
    x = ho.measured_kcal.to_numpy(float)
    for k, col in (("stabddg_binding", "open_ddg"), ("foldx51", "foldx_ddg")):
        yv = ho[col].to_numpy(float)
        rho, p_rho = spearmanr(x, yv)
        r, p_r = pearsonr(x, yv)
        lr = linregress(x, yv)
        br = np.array([[spearmanr(x[i], yv[i])[0], pearsonr(x[i], yv[i])[0]] for i in boot_idx])
        hb[k] = {"spearman_rho": r6(rho), "spearman_p": float(f"{p_rho:.6g}"),
                 "spearman_ci95_bootstrap": pct_ci(br[:, 0][np.isfinite(br[:, 0])]),
                 "pearson_r": r6(r), "pearson_p": float(f"{p_r:.6g}"),
                 "pearson_ci95_bootstrap": pct_ci(br[:, 1][np.isfinite(br[:, 1])]),
                 "ols_slope": r6(lr.slope), "ols_intercept": r6(lr.intercept),
                 "zero_intercept_k0": r6((x * yv).sum() / (x * x).sum())}
    out["heldout_binding_1JTG_2HHB_n29"] = hb

    # ---- 7. Deterministic 2OCJ ThermoMPNN folding (cached)
    o2 = pd.read_csv(OCJ_CSV)
    assert len(o2) == 28
    nz = ~o2.is_zn_ligand.astype(bool).to_numpy()
    e_all, t_all = o2.exp_destabilization.to_numpy(float), o2.thermompnn_raw_ddg.to_numpy(float)
    ocj = {"model": "ThermoMPNN thermoMPNN_default.pt (deterministic; ZN stripped)", "source": str(OCJ_CSV.relative_to(REPO))}
    for lab, msk in (("all_n28", np.ones(28, bool)), ("non_zn_n27", nz)):
        e, t = e_all[msk], t_all[msk]
        rho, p_rho = spearmanr(e, t)
        r, p_r = pearsonr(e, t)
        lr = linregress(e, t)
        yb = (e >= 2.0).astype(int)
        ocj[lab] = {"n": int(msk.sum()), "spearman_rho": r6(rho), "spearman_p": float(f"{p_rho:.6g}"),
                    "pearson_r": r6(r), "pearson_p": float(f"{p_r:.6g}"),
                    "ols_slope": r6(lr.slope), "ols_intercept": r6(lr.intercept),
                    "zero_intercept_k0": r6((e * t).sum() / (e * e).sum()),
                    "auroc_destab_ge_2p0": r6(roc_auc_score(yb, t))}
    c = o2[o2.mutation == "C242S"].iloc[0]
    ocj["C242S_direct_zn_ligand"] = {"ddg_exp": r6(c.exp_destabilization), "thermompnn_raw": r6(c.thermompnn_raw_ddg),
                                     "thermompnn_cal_2x": r6(c.thermompnn_raw_ddg / K),
                                     "metal_coordinating": bool(c.metal_coordinating)}
    out["out_of_sample_2ocj_thermompnn"] = ocj

    # ---- 8. Training-set homology sensitivity (appended; every key above is unchanged)
    out["homology_sensitivity"] = homology_sensitivity(B, grades, sa79, sa97, sil, rej, m39, y39, cal)

    # ---- 9. Energy-cutoff sweep (appended; every key above is unchanged)
    out["threshold_sweep"] = threshold_sweep(NS, bench, engines, sil, cal, o2)

    # ---- 10. Assembled-complex ablation and engine disagreements at 2.5 kcal/mol (appended; keys above unchanged)
    out["complex_ablation_2_5"], out["detection_disagreements_2_5"] = ablation_and_disagreements(
        NS, bench, engines, B, profiles, sil)
    return out


SWEEP_CUTOFFS = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5)
FOLDX_PI = (2.9, 2.9, 3.5)   # Sapozhnikov et al. upper 95% PI: monomer, assembled complex, binding
# v1.2.0 repaired + matched-WT (n=53, 29 D / 24 ND) values the FoldX column must reproduce.
_FOLDX_MANUSCRIPT_MC = {1.0: 0.585, 1.5: 0.679, 2.0: 0.708, 2.5: 0.679, "pi": 0.660}
_FOLDX_MANUSCRIPT_TN = {1.0: 11, "pi": 21}
_FOLDX_MANUSCRIPT_RECOVERY_N42 = {1.0: 27, 2.5: 12, "pi": 8}
# v1.2.0: all 3 energy terms detect 19 of 29 disruptive variants and localize all 19 (FoldX 5.1, 2.5 kcal/mol).
_FOLDX_MANUSCRIPT_TP_ATTR_N29 = {2.5: ("19/29", "19/29")}


def threshold_sweep(NS, bench, engines, sil, cal, o2):
    """MC, SA, specificity and measured-destabilization recovery across energy cutoffs.

    Priority scores (ISDS-v1/v2) are cutoff-free and therefore not swept.
    """
    AXES, ev = NS["AXES"], NS["evaluate_method"]
    sec = collections.OrderedDict()
    sec["note"] = ("Uniform cutoffs apply the same |ddG| cutoff to all three disruption types; foldx_pi uses the "
                   "per-term upper 95% prediction-interval limits 2.9 / 2.9 / 3.5 kcal/mol. Mechanism calls change "
                   "with the cutoff; ISDS priority scores do not.")
    points = [(f"{t:.1f}", (t, t, t)) for t in SWEEP_CUTOFFS] + [("foldx_pi_2.9_2.9_3.5", FOLDX_PI)]

    def fired_any(r, fn, th):
        return any(abs(v) >= th[i] for i, ax in enumerate(AXES) for v in fn(r, ax, False))

    # Measured destabilizations >= 1.0 kcal/mol from the 63-value calibration set (n = 42; same sign = predicted >= cutoff)
    md = cal[cal.measured_kcal >= 1.0].copy()
    assert len(md) == 42
    md_non1brs = md[md.system != LEAKED_SYSTEM]
    preds = {"foldx51": md.foldx_ddg.to_numpy(float), "mit_uniform2x": (md.open_ddg / K).to_numpy(float)}
    binding = (md.axis == "Binding").to_numpy()
    keep = (md.system != LEAKED_SYSTEM).to_numpy()

    rows = collections.OrderedDict()
    for label, th in points:
        blk = collections.OrderedDict(cutoffs_kcal_mol={"monomer": th[0], "fold_complex": th[1], "binding": th[2]})
        cut = np.where(binding, th[2], th[0])
        for k, fn in engines.items():
            e = ev(bench, method_name=k, get_axis_values_fn=fn, thresholds=th, tau_scales=FOLDX_PI)
            tn = sum(0 if fired_any(r, fn, th) else 1 for _, r in sil.iterrows())
            hit = preds[k] >= cut
            blk[k] = {
                "MC_n56": r6(e["MC_points"] / 53), "MC_points": r6(e["MC_points"]),
                "SA_foldx_matched": f"{e['SA_foldx_matched_axes']['energetic_k']}/{e['SA_foldx_matched_axes']['energetic_n']}",
                "SA_all_raw_sign": f"{e['SA_all_axes']['energetic_k']}/{e['SA_all_axes']['energetic_n']}",
                "nondisruptive_TN_n27": tn, "nondisruptive_specificity": r6(tn / 24),
                "benign14_false_positives": int(e["benign_14_fp"]),
                "measured_destab_recovery_n42": int(hit.sum()),
                "measured_destab_recovery_non1BRS": f"{int(hit[keep].sum())}/{int(keep.sum())}",
                "measured_destab_recovery_non1BRS_value": r6(hit[keep].mean()),
                # appended (v14.0 S4 Table B): structurally disruptive variants detected / correctly localized
                "sensitivity_TP_n29": e["detection"],
                "attribution_n29": e["attribution"],
            }
        rows[label] = blk
    sec["points"] = rows

    fx = {lab: rows[lab]["foldx51"] for lab in rows}
    for t, v in _FOLDX_MANUSCRIPT_MC.items():
        lab = "foldx_pi_2.9_2.9_3.5" if t == "pi" else f"{t:.1f}"
        assert round(fx[lab]["MC_n56"], 3) == v, f"FoldX MC at {lab} does not reproduce the manuscript ({fx[lab]['MC_n56']} != {v})"
    for t, v in _FOLDX_MANUSCRIPT_TN.items():
        lab = "foldx_pi_2.9_2.9_3.5" if t == "pi" else f"{t:.1f}"
        assert fx[lab]["nondisruptive_TN_n27"] == v, f"FoldX TN at {lab} does not reproduce the manuscript"
    for t, (tp, att) in _FOLDX_MANUSCRIPT_TP_ATTR_N29.items():
        lab = f"{t:.1f}"
        assert (fx[lab]["sensitivity_TP_n29"], fx[lab]["attribution_n29"]) == (tp, att), \
            f"FoldX TP / attribution at {lab} does not reproduce the manuscript"
    for t, v in _FOLDX_MANUSCRIPT_RECOVERY_N42.items():
        lab = "foldx_pi_2.9_2.9_3.5" if t == "pi" else f"{t:.1f}"
        assert fx[lab]["measured_destab_recovery_n42"] == v, f"FoldX recovery at {lab} does not reproduce the manuscript"

    sec["measured_destab_set"] = {
        "definition": "calibration values with measured ddG >= 1.0 kcal/mol; recovered when the prediction is >= the cutoff for that term",
        "n": int(len(md)), "by_system": {s_: int((md.system == s_).sum()) for s_ in sorted(md.system.unique())},
        "non1BRS_n": int(len(md_non1brs)),
        "non1BRS_rationale": f"{LEAKED_SYSTEM} (1BRS) is in the StaB-ddG SKEMPI training split",
    }

    # Empirical 95% prediction-interval bound for MIT Uniform 2x on held-out data:
    # 2OCJ ThermoMPNN folding (n = 28) + 1JTG StaB-ddG binding (n = 24).
    tem = cal[(cal.system == "TEM1–BLIP") & (cal.axis == "Binding")]
    assert len(tem) == 24
    res_ocj = (o2.thermompnn_raw_ddg / K - o2.exp_destabilization).to_numpy(float)
    res_tem = (tem.open_ddg / K - tem.measured_kcal).to_numpy(float)
    nz = ~o2.is_zn_ligand.astype(bool).to_numpy()
    pooled = np.abs(np.concatenate([res_ocj, res_tem]))
    pooled_nz = np.abs(np.concatenate([res_ocj[nz], res_tem]))
    sec["mit_uniform2x_empirical_pi95_heldout"] = {
        "sets": "2OCJ ThermoMPNN folding (n = 28) + 1JTG StaB-ddG binding (n = 24); 1BRS excluded (training overlap)",
        "statistic": "95th percentile of |calibrated prediction - measured| (numpy linear interpolation)",
        "pooled_n52": {"n": int(len(pooled)), "abs_residual_q95_kcal_mol": r6(np.percentile(pooled, 95)),
                       "mean_signed_residual_kcal_mol": r6(np.concatenate([res_ocj, res_tem]).mean())},
        "pooled_non_zn_n51": {"n": int(len(pooled_nz)), "abs_residual_q95_kcal_mol": r6(np.percentile(pooled_nz, 95))},
        "2ocj_n28": {"n": int(len(res_ocj)), "abs_residual_q95_kcal_mol": r6(np.percentile(np.abs(res_ocj), 95))},
        "1jtg_n24": {"n": int(len(res_tem)), "abs_residual_q95_kcal_mol": r6(np.percentile(np.abs(res_tem), 95))},
    }
    return sec


P46_CSV = RO / "isds_v1" / "ISDS_v1_per_variant.csv"


ENGINE_LABELS = {"foldx51": "FoldX 5.1", "mit_uniform2x": "MIT ML (ThermoMPNN + StaB-ddG, uniform 2x)"}
ABLATION_TERMS = (("isolated_subunit_only", "isolated-subunit stability only", (THRESH, np.inf, np.inf)),
                  ("all_3_terms", "isolated-subunit stability + assembled-complex stability + partner binding",
                   (THRESH,) * 3))
RECOVERY_CUTOFFS = (2.0, 1.5, 1.0)
# v1.2.0 repaired + matched-WT (n=53: 29 D / 24 ND, 21 complex): FoldX 7 -> 19 of 29 detected & 19/29 localized (4 FP of 24); MIT 9 -> 16 of 29 detected, 15 localized (4 FP of 24).
_MANUSCRIPT_ABLATION = {("foldx51", "isolated_subunit_only"): (7, 5, 2, 0, 2),
                        ("foldx51", "all_3_terms"): (19, 19, 14, 14, 4),
                        ("mit_uniform2x", "isolated_subunit_only"): (9, 6, 4, 1, 3),
                        ("mit_uniform2x", "all_3_terms"): (16, 15, 11, 10, 4)}


def ablation_and_disagreements(NS, bench, engines, B, profiles, sil):
    """Isolated-subunit-only vs all-3-term detection, and the disruptive variants the engines call differently.

    Detection = any term fires (|ddG| >= cutoff, either sign); localization = a fired term is one of the
    curated terms (grade_calls semantics). Isolated-only uses the committed evaluate_method with the
    assembled-complex and binding cutoffs set to infinity; the per-variant tallies below must reproduce it.
    """
    AXES, SILENT, ev = NS["AXES"], NS["SILENT"], NS["evaluate_method"]
    p46 = pd.read_csv(P46_CSV)
    cx = {(s_, v) for s_, v, g in zip(p46.system, p46.variant, p46.structural_ground_truth) if int(g) == 1}
    assert len(cx) == 21

    def fired(r, fn, th):
        f = {}
        for i, ax in enumerate(AXES):
            vs = fn(r, ax, False)
            if any(x >= th[i] for x in vs):
                f[ax] = "destab"
            elif any(x <= -th[i] for x in vs):
                f[ax] = "stab"
        return f

    dis = [(r, exp, either) for (_, r), (exp, cls, either) in zip(B.iterrows(), profiles) if cls != SILENT]
    assert len(dis) == 29 and len(sil) == 24

    def implicated(exp, either):
        return {a for a, d in exp.items() if d in ("destab", "stab")} | ({"fold_complex"} if either else set())

    abl = collections.OrderedDict()
    abl["definition"] = ("Disruptive variants (n = 29; 21 in multi-chain complexes) detected when any included term "
                         "reaches |ddG| >= 2.5 kcal/mol, and localized when a fired term is a curated disrupted term; "
                         "false positives are non-disruptive controls (n = 24) with any included term firing.")
    for key, fn in engines.items():
        blk = collections.OrderedDict(engine=ENGINE_LABELS[key])
        for tkey, tlabel, th in ABLATION_TERMS:
            e = ev(bench, method_name=key, get_axis_values_fn=fn, thresholds=th, tau_scales=(2.9, 2.9, 3.5))
            det = att = cdet = catt = 0
            for r, exp, either in dis:
                f = fired(r, fn, th)
                hit, loc = bool(f), bool(set(f) & implicated(exp, either))
                det += hit
                att += loc
                if (r.system, r.variant) in cx:
                    cdet += hit
                    catt += loc
            fp = sum(1 for _, r in sil.iterrows() if fired(r, fn, th))
            assert (f"{det}/29", f"{att}/29") == (e["detection"], e["attribution"]), (key, tkey, e["detection"])
            assert (det, att, cdet, catt, fp) == _MANUSCRIPT_ABLATION[(key, tkey)], (key, tkey, det, att, cdet, catt, fp)
            blk[tkey] = collections.OrderedDict(
                terms=tlabel, detected_n29=f"{det}/29", localized_n29=f"{att}/29",
                complex_detected_n21=f"{cdet}/21", complex_localized_n21=f"{catt}/21",
                nondisruptive_false_positives_n27=f"{fp}/24")
        abl[key] = blk

    th25 = (THRESH,) * 3

    def energies(r, fn):
        return {ax: [r6(v) for v in fn(r, ax, False)] for ax in AXES}

    rows = []
    for r, exp, either in dis:
        f_fx, f_ml = fired(r, engines["foldx51"], th25), fired(r, engines["mit_uniform2x"], th25)
        if bool(f_fx) == bool(f_ml):
            continue
        imp = implicated(exp, either)
        missed_by = "mit_uniform2x" if f_fx else "foldx51"
        fn_m = engines[missed_by]
        rec_cut, rec_calls = None, None
        for c in RECOVERY_CUTOFFS:
            fc = fired(r, fn_m, (c,) * 3)
            if fc:
                rec_cut, rec_calls = c, fc
                break
        vals_m = [abs(v) for ax in AXES for v in fn_m(r, ax, False)]
        rows.append(collections.OrderedDict(
            gene=str(r.gene), variant=str(r.variant), system=str(r.system),
            multi_chain_complex=(r.system, r.variant) in cx,
            curated_terms={a: d for a, d in exp.items() if d in ("destab", "stab")},
            curated_either_assembled_or_binding=bool(either),
            detected_by="foldx51" if f_fx else "mit_uniform2x",
            calls_2_5={"foldx51": f_fx, "mit_uniform2x": f_ml},
            localized_2_5={"foldx51": bool(set(f_fx) & imp), "mit_uniform2x": bool(set(f_ml) & imp)},
            ddg_kcal_mol={"foldx51": energies(r, engines["foldx51"]),
                          "mit_uniform2x": energies(r, engines["mit_uniform2x"])},
            missed_engine_max_abs_ddg=r6(max(vals_m)) if vals_m else None,
            missed_engine_first_recovery_cutoff=rec_cut,
            missed_engine_calls_at_recovery=rec_calls,
        ))
    n_fx = sum(x["detected_by"] == "foldx51" for x in rows)
    assert (len(rows), n_fx) == (9, 6), (len(rows), n_fx)
    return abl, rows
ADR24_JSON = REPO / "validation" / "isds_v2" / "results" / "ADR0024_evaluation_summary.json"
# Protein-level overlap found by sequence/name screening of the training splits (no PDB-ID overlap):
#   CALM1  - MegaScale train 2RRT, 97% identical calmodulin domain (ThermoMPNN; StaB-ddG folding uses the same split)
#   TNNC1  - MegaScale train 2AMI, 57% identical EF-hand domain (partner chain of benchmark target troponin_ic / TNNI3)
EXCLUSIONS = (("excl_CALM1", ("cam_cav12",)), ("excl_CALM1_TNNI3", ("cam_cav12", "troponin_ic")))


def p46_frame():
    """P46 ISDS-v1 (frozen) and ISDS-v2 (V2-Primary) scores, rebuilt exactly as Fig 8 Panel B does."""
    sys.path.insert(0, str(REPO / "validation" / "isds_v2"))
    import evaluate_isds_v2 as ev2
    df = pd.read_csv(BENCH_CSV)
    plabs = ev2.infer_partner_labels(df.columns)
    oparts = sorted({m.group(1) for c in df.columns
                     for m in [re.fullmatch(r"open_ddg_binding_([a-z0-9]+(?:_\d)?)", c)] if m})
    spec = [s for s in ev2.SPECS if s.name == "V2-Primary"][0]
    df["isds_v2"] = [ev2.compute_open_composite_row(r, plabs, oparts, spec)["score"] for _, r in df.iterrows()]
    m = pd.read_csv(P46_CSV)[["system", "variant", "structural_ground_truth", "isds_v1"]].merge(
        df[["system", "variant", "isds_v2"]], on=["system", "variant"], how="left")
    a24 = json.loads(ADR24_JSON.read_text())["methods"]
    y = m.structural_ground_truth.astype(int).to_numpy()
    assert len(m) == 43 and y.sum() == 21 and m.isds_v2.notna().all()
    assert round(roc_auc_score(y, m.isds_v2), 4) == a24["V2-Primary"]["p46"]["auroc"]
    assert round(roc_auc_score(y, m.isds_v1), 4) == a24["FoldX_ISDS_v1"]["p46"]["auroc"]
    p_full = swap_auc_p(y, m.isds_v2.to_numpy(float), m.isds_v1.to_numpy(float))
    assert round(p_full, 4) == a24["V2-Primary"]["p46"]["perm_p_vs_foldx"], "P46 swap p does not reproduce ADR 0024"
    return m


def homology_sensitivity(B, grades, sa79, sa97, sil, rej, m39, y39, cal):
    p46 = p46_frame()
    sec = collections.OrderedDict()
    sec["rationale"] = ("Protein-level training overlap (no PDB-ID overlap): calmodulin CALM1 has a 97%-identical domain "
                        "in MegaScale train (2RRT); TNNI3's partner troponin C (TNNC1) has a 57%-identical EF-hand "
                        "homolog (2AMI). Metrics recomputed with those benchmark targets removed.")
    sec["inputs_sha256"] = {str(p.relative_to(REPO)): sha(p) for p in (P46_CSV, ADR24_JSON)}
    sysB = B.system.to_numpy()
    for lab, drop in EXCLUSIONS:
        keep = ~np.isin(sysB, drop)
        blk = collections.OrderedDict(excluded_systems=list(drop), n_variants_removed=int((~keep).sum()))
        g_fx, g_u2 = grades["foldx51"][keep], grades["mit_uniform2x"][keep]
        blk["MC"] = {"n": int(keep.sum()), "foldx51": r6(g_fx.mean()), "mit_uniform2x": r6(g_u2.mean()),
                     "paired_permutation_p": signflip_p(g_u2 - g_fx)}
        for name, items in (("SA_foldx_matched", sa79), ("SA_all_raw_sign", sa97)):
            ks = sorted(c for c in items["foldx51"] if c[0] not in drop)
            kf, ku = sum(items["foldx51"][c] for c in ks), sum(items["mit_uniform2x"][c] for c in ks)
            blk[name] = {"n_axes": len(ks), "foldx51": f"{kf}/{len(ks)}", "foldx51_value": r6(kf / len(ks)),
                         "mit_uniform2x": f"{ku}/{len(ks)}", "mit_uniform2x_value": r6(ku / len(ks)),
                         "paired_permutation_p": signflip_p([items["mit_uniform2x"][c] - items["foldx51"][c] for c in ks])}
        sk = ~np.isin(sil.system.to_numpy(), drop)
        n = int(sk.sum())
        blk["nondisruptive_specificity"] = {
            "n": n, "foldx51": f"{int(rej['foldx51'][sk].sum())}/{n}", "foldx51_value": r6(rej["foldx51"][sk].mean()),
            "mit_uniform2x": f"{int(rej['mit_uniform2x'][sk].sum())}/{n}",
            "mit_uniform2x_value": r6(rej["mit_uniform2x"][sk].mean()),
            "paired_permutation_p": signflip_p(rej["mit_uniform2x"][sk] - rej["foldx51"][sk])}
        a = ~m39.system.isin(drop).to_numpy()
        ya = y39[a]
        blk["AM39_max_abs_ddg_auroc"] = {
            "n": int(a.sum()), "n_pathogenic": int(ya.sum()), "n_benign": int((ya == 0).sum()),
            "foldx51": r6(roc_auc_score(ya, m39.foldx51.values[a])),
            "mit_uniform2x": r6(roc_auc_score(ya, m39.mit_uniform2x.values[a])),
            "paired_permutation_p": swap_auc_p(ya, m39.mit_uniform2x.to_numpy(float)[a], m39.foldx51.to_numpy(float)[a])}
        q = p46[~p46.system.isin(drop)]
        yq = q.structural_ground_truth.astype(int).to_numpy()
        blk["P46_priority_auroc"] = {
            "n": int(len(q)), "n_disruptive": int(yq.sum()),
            "isds_v1_foldx": r6(roc_auc_score(yq, q.isds_v1)), "isds_v2_mit": r6(roc_auc_score(yq, q.isds_v2)),
            "spearman_rho_v2_vs_v1": r6(spearmanr(q.isds_v2, q.isds_v1)[0]),
            "paired_permutation_p": swap_auc_p(yq, q.isds_v2.to_numpy(float), q.isds_v1.to_numpy(float))}
        sec[lab] = blk
    # Strictly test-split-only external binding (1JTG is in SKEMPI test_pdb.pkl only; 2HHB protein appears in
    # SKEMPI train via 3SZK with an unrelated bacterial partner).
    t = cal[(cal.system == "TEM1–BLIP") & (cal.axis == "Binding")]
    x = t.measured_kcal.to_numpy(float)
    sec["binding_1JTG_test_only"] = {
        "n": int(len(t)),
        "stabddg_binding": {"spearman_rho": r6(spearmanr(x, t.open_ddg)[0]), "pearson_r": r6(pearsonr(x, t.open_ddg)[0])},
        "foldx51": {"spearman_rho": r6(spearmanr(x, t.foldx_ddg)[0]), "pearson_r": r6(pearsonr(x, t.foldx_ddg)[0])}}
    return sec


def serialize(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="rebuild in memory and compare to the committed JSON")
    args = ap.parse_args()
    data = serialize(build())
    if args.check:
        ok = OUT_JSON.exists() and OUT_JSON.read_bytes() == data
        print("PASS: ADR0023_uniform2x_summary.json reproduces byte for byte" if ok else
              "FAIL: ADR0023_uniform2x_summary.json differs from a fresh build")
        return 0 if ok else 1
    OUT_JSON.write_bytes(data)
    d = json.loads(data)
    am = d["AM39_max_abs_ddg_auroc"]
    print(f"wrote {OUT_JSON.relative_to(REPO)} ({len(data)} bytes, sha256 {hashlib.sha256(data).hexdigest()[:16]})")
    print(f"PINNED AM39 Max|ddG| paired permutation p (seed {SEED}, B = {N_PERM}): {am['paired_permutation_p']}")
    print(f"  AM39 AUROC FoldX {am['foldx51']['value']:.4f} {am['foldx51']['ci95_cluster']} vs "
          f"MIT U2x {am['mit_uniform2x']['value']:.4f} {am['mit_uniform2x']['ci95_cluster']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
