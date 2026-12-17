#!/usr/bin/env python3
"""Pre-registered empirical evaluation for ADR 0024 (ISDS-v2 open-backend composite index).

Strictly read-only with respect to all frozen COMAVI v7/v8 artifacts and src/comavi/.
Reads:
  - validation/open_backend_benchmark/results/benchmark_61_open_vs_foldx.csv
  - reference_outputs/scored_61var_canonical.csv
  - reference_outputs/isds_v1/ISDS_v1_per_variant.csv
  - reference_outputs/isds_v1/ISDS_v1_alphamissense_common_set.csv
  - validation/zn_pilot/results/arm2_calibration_apo_vs_holo.csv
  - validation/zn_pilot/structures/2OCJ.pdb

Writes:
  - validation/isds_v2/results/2ocj_monomer_isds_v2.csv
  - validation/isds_v2/results/ADR0024_evaluation_summary.json
  - validation/isds_v2/results/ADR0024_evaluation_summary.md
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))

from comavi.backends.stab_ddg import map_pdb_resseq_to_seq_index  # noqa: E402
from comavi.monomer import run_monomer_evaluation  # noqa: E402
from comavi_v7.isds import (  # noqa: E402
    _tier_number,
    _truthy,
    _valid_number,
    calculate_isds_v1,
    infer_partner_labels,
)

RO = REPO / "reference_outputs"
OUT_DIR = REPO / "validation" / "isds_v2" / "results"
OPEN_DDG_PY = REPO.parent / "venv-open-ddg" / "bin" / "python"
WORKER_SCRIPT = REPO / "src" / "comavi" / "backends" / "_open_ddg_worker.py"
MODELS_DIR = Path.home() / ".comavi" / "models"

SEED = 20260821
N_BOOT = 10000
UNIFORM_SCALE_K = 0.50  # ADR 0023 locked Candidate 1 (ddg_cal = ddg_raw / 0.50)

# Exact 13-variant v14.0 graded ledger benign set (K618E withdrawn in ADR 0025, F13)
BENIGN_14_KEYS = {
    ("brca1_bard1", "K45R"),
    ("brca1_bard1", "E100Q"),
    ("pi3k", "M326I"),
    ("mlh1_pms2", "V384D"),
    ("mlh1_pms2", "G857A"),
    ("mlh1_pms2", "H718Y"),
    ("msh2_msh6", "N127S"),
    ("msh2_msh6", "G322D"),
    ("troponin_ic", "P82S"),
    ("brca1_brct", "M1663K"),
    ("brca1_brct", "P1806A"),
    ("cfh_c3b", "I62V"),
    ("vwf_gpiba", "A1381T"),
}

SCORE_BANDS = [
    ("[0.0, 0.2)", 0.0, 0.2),
    ("[0.2, 0.4)", 0.2, 0.4),
    ("[0.4, 0.6)", 0.4, 0.6),
    ("[0.6, 0.8)", 0.6, 0.8),
    ("[0.8, 1.0]", 0.8, 1.0000001),
]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@dataclass(frozen=True)
class OpenCompositeSpec:
    name: str
    label: str
    tau_monomer: float
    tau_complex: float
    tau_binding: float
    weight_e: float
    weight_c: float
    continuous_context: bool = False


SPECS: tuple[OpenCompositeSpec, ...] = (
    OpenCompositeSpec(
        name="V2-Primary",
        label="ISDS-v2 Primary (tau=2.5 sym, 0.5E+0.5C, discrete tier)",
        tau_monomer=2.5,
        tau_complex=2.5,
        tau_binding=2.5,
        weight_e=0.50,
        weight_c=0.50,
        continuous_context=False,
    ),
    OpenCompositeSpec(
        name="V2-S1",
        label="Sensitivity S1 (legacy ISDS-v1 anchors 2.9/2.9/3.5, 0.5E+0.5C)",
        tau_monomer=2.9,
        tau_complex=2.9,
        tau_binding=3.5,
        weight_e=0.50,
        weight_c=0.50,
        continuous_context=False,
    ),
    OpenCompositeSpec(
        name="V2-S2",
        label="Sensitivity S2 (tau=2.5 sym, 0.5E+0.5C_cont [comavi_score/6.0])",
        tau_monomer=2.5,
        tau_complex=2.5,
        tau_binding=2.5,
        weight_e=0.50,
        weight_c=0.50,
        continuous_context=True,
    ),
    OpenCompositeSpec(
        name="V2-S3",
        label="Sensitivity S3 (tau=2.5 sym, 0.65E+0.35C, discrete tier)",
        tau_monomer=2.5,
        tau_complex=2.5,
        tau_binding=2.5,
        weight_e=0.65,
        weight_c=0.35,
        continuous_context=False,
    ),
)


def compute_open_composite_row(
    row: pd.Series,
    partner_labels: list[str],
    open_partners: list[str],
    spec: OpenCompositeSpec,
) -> dict[str, Any]:
    """Compute a zero-parameter open-backend ISDS variant using ADR 0023 uniform 2x energies."""

    tier_n = _tier_number(row.get("comavi_tier"))
    comavi_score = row.get("comavi_score")
    if not _valid_number(comavi_score):
        comavi_score = row.get("reconstructed_full_score")

    # Collect valid, confidence-gated ADR 0023 uniform-2x calibrated axes
    # mirroring scripts/comavi_v7/isds.py::_collect_axis_evidence
    evidence: list[tuple[float, float, str, str, float]] = []

    mono_raw = row.get("open_ddg_monomer_thermompnn")
    if _valid_number(mono_raw) and _truthy(row.get("ddg_monomer_confident", True)):
        signed = float(mono_raw) / UNIFORM_SCALE_K
        evidence.append((abs(signed) / spec.tau_monomer, abs(signed), "monomer", "", signed))

    cx_raw = row.get("open_ddg_fold_complex_stabddg")
    if _valid_number(cx_raw):
        # Active iff at least one FoldX partner complex-fold axis is present & confident
        confident_fold_partners = [
            p
            for p in partner_labels
            if _truthy(row.get(f"ddg_{p}_confident", True)) and _valid_number(row.get(f"ddg_fold_{p}"))
        ]
        if confident_fold_partners:
            signed = float(cx_raw) / UNIFORM_SCALE_K
            evidence.append(
                (
                    abs(signed) / spec.tau_complex,
                    abs(signed),
                    "complex_context",
                    ",".join(confident_fold_partners),
                    signed,
                )
            )

    for p in open_partners:
        if not _truthy(row.get(f"ddg_{p}_confident", True)):
            continue
        b_raw = row.get(f"open_ddg_binding_{p}")
        if _valid_number(b_raw):
            signed = float(b_raw) / UNIFORM_SCALE_K
            evidence.append((abs(signed) / spec.tau_binding, abs(signed), "binding", p, signed))

    if spec.continuous_context:
        c_valid = _valid_number(comavi_score) and tier_n is not None
        c_val = min(1.0, max(0.0, float(comavi_score) / 6.0)) if c_valid else None
    else:
        c_valid = tier_n is not None
        c_val = (4.0 - float(tier_n)) / 3.0 if c_valid else None

    available = c_valid and bool(evidence)
    if not available or c_val is None:
        return {
            "score": np.nan,
            "E": np.nan,
            "C": np.nan,
            "R": np.nan,
            "dominant_axis": "",
            "dominant_partner": "",
            "dominant_signed_ddg": np.nan,
            "available": False,
        }

    # Tie-break matching scripts/comavi_v7/isds.py: (ratio, abs(signed), axis, partner)
    dom = max(evidence, key=lambda t: (t[0], t[1], t[2], t[3]))
    R = float(dom[0])
    E = R / (1.0 + R)
    score = spec.weight_e * E + spec.weight_c * c_val
    return {
        "score": round(score, 8),
        "E": round(E, 8),
        "C": round(c_val, 8),
        "R": round(R, 8),
        "dominant_axis": dom[2],
        "dominant_partner": dom[3],
        "dominant_signed_ddg": round(dom[4], 8),
        "available": True,
    }


def system_cluster_bootstrap_auroc(
    y: np.ndarray,
    scores: np.ndarray,
    systems: np.ndarray,
    *,
    ref_scores: np.ndarray | None = None,
    n_boot: int = N_BOOT,
    seed: int = SEED,
) -> dict[str, Any]:
    """10,000-draw protein_system-cluster percentile bootstrap matching ISDS_v1_analysis_plan.json."""

    rng = np.random.default_rng(seed)
    uniq_sys = np.unique(systems)
    sys_indices = [np.where(systems == s)[0] for s in uniq_sys]
    n_sys = len(uniq_sys)

    aucs: list[float] = []
    diffs: list[float] = []
    for _ in range(n_boot):
        drawn = rng.integers(0, n_sys, size=n_sys)
        idx = np.concatenate([sys_indices[i] for i in drawn])
        yb = y[idx]
        if len(np.unique(yb)) < 2:
            continue
        sb = scores[idx]
        auc_b = float(roc_auc_score(yb, sb))
        aucs.append(auc_b)
        if ref_scores is not None:
            diffs.append(auc_b - float(roc_auc_score(yb, ref_scores[idx])))

    arr = np.asarray(aucs, dtype=float)
    out: dict[str, Any] = {
        "valid_draws": int(len(arr)),
        "ci95_low": round(float(np.percentile(arr, 2.5)), 4),
        "ci95_high": round(float(np.percentile(arr, 97.5)), 4),
    }
    if ref_scores is not None and diffs:
        darr = np.asarray(diffs, dtype=float)
        out["delta_vs_ref_ci95_low"] = round(float(np.percentile(darr, 2.5)), 4)
        out["delta_vs_ref_ci95_high"] = round(float(np.percentile(darr, 97.5)), 4)
    return out


def paired_rank_permutation_p(
    y: np.ndarray,
    cand_scores: np.ndarray,
    ref_scores: np.ndarray,
    *,
    n_perm: int = N_BOOT,
    seed: int = SEED,
) -> float:
    """Two-sided scale-invariant paired permutation test for H0: AUROC(cand) == AUROC(ref).

    Rank-normalizes each predictor to mid-ranks in (0, 1] (preserving exact AUROC identically)
    before independently swapping paired predictions per variant with probability 0.5.
    """

    obs_diff = abs(float(roc_auc_score(y, cand_scores)) - float(roc_auc_score(y, ref_scores)))
    if obs_diff <= 1e-12:
        return 1.0
    r_cand = rankdata(cand_scores) / float(len(cand_scores))
    r_ref = rankdata(ref_scores) / float(len(ref_scores))
    rng = np.random.default_rng(seed)
    n = len(y)
    exceed = 0
    for _ in range(n_perm):
        swap = rng.random(n) < 0.5
        a = np.where(swap, r_ref, r_cand)
        b = np.where(swap, r_cand, r_ref)
        diff = abs(float(roc_auc_score(y, a)) - float(roc_auc_score(y, b)))
        if diff >= obs_diff - 1e-12:
            exceed += 1
    return round(float((exceed + 1) / (n_perm + 1)), 4)


def top_k_recovery(df_p46: pd.DataFrame, score_col: str, e_col: str, k: int) -> dict[str, Any]:
    """Deterministic and tie-aware Top-k mechanism recovery (/21) on P46."""

    ordered = df_p46.sort_values(
        by=[score_col, e_col, "system", "variant"],
        ascending=[False, False, True, True],
    ).reset_index(drop=True)
    det_hits = int(ordered.iloc[:k]["y_mech"].sum())
    # Tie-averaged expected hits if boundary score has ties
    cutoff = float(ordered.iloc[k - 1][score_col])
    strict_above = df_p46[df_p46[score_col] > cutoff]
    at_cutoff = df_p46[df_p46[score_col] == cutoff]
    rem = k - len(strict_above)
    tie_avg = float(strict_above["y_mech"].sum()) + (
        float(at_cutoff["y_mech"].sum()) * (rem / len(at_cutoff)) if len(at_cutoff) > 0 else 0.0
    )
    return {
        "k": k,
        "hits": det_hits,
        "tie_averaged_hits": round(tie_avg, 2),
        "n_pos": int(df_p46["y_mech"].sum()),
        "precision": round(det_hits / float(k), 4),
        "recall": round(det_hits / float(df_p46["y_mech"].sum()), 4),
    }


def loso_auroc(y: np.ndarray, scores: np.ndarray, systems: np.ndarray) -> dict[str, Any]:
    per_sys: dict[str, float] = {}
    for s in sorted(np.unique(systems)):
        mask = systems != s
        if len(np.unique(y[mask])) < 2:
            continue
        per_sys[str(s)] = round(float(roc_auc_score(y[mask], scores[mask])), 4)
    min_sys = min(per_sys, key=lambda k: per_sys[k])
    max_sys = max(per_sys, key=lambda k: per_sys[k])
    return {
        "min_auroc": per_sys[min_sys],
        "min_omitted_system": min_sys,
        "max_auroc": per_sys[max_sys],
        "max_omitted_system": max_sys,
        "per_omitted_system": per_sys,
    }


def score_band_enrichment(df_p46: pd.DataFrame, score_col: str) -> list[dict[str, Any]]:
    rows = []
    for label, lo, hi in SCORE_BANDS:
        sub = df_p46[(df_p46[score_col] >= lo) & (df_p46[score_col] < hi)]
        n = int(len(sub))
        pos = int(sub["y_mech"].sum())
        rows.append(
            {
                "band": label,
                "n": n,
                "n_pos": pos,
                "n_neg": n - pos,
                "pos_rate": round(pos / n, 4) if n > 0 else None,
            }
        )
    return rows


def run_2ocj_monomer_check() -> dict[str, Any]:
    """Out-of-sample monomer-only ISDS-v2 check on crystal p53 DBD (2OCJ, n = 28)."""

    arm2_csv = REPO / "validation" / "zn_pilot" / "results" / "arm2_calibration_apo_vs_holo.csv"
    pdb_2ocj = REPO / "validation" / "zn_pilot" / "structures" / "2OCJ.pdb"
    df_arm2 = pd.read_csv(arm2_csv)
    df_2ocj = df_arm2[df_arm2["system_id"] == "TP53_DBD_P04637"].copy().reset_index(drop=True)
    assert len(df_2ocj) == 28, f"Expected 28 2OCJ rows, got {len(df_2ocj)}"

    parsed_muts: list[dict[str, Any]] = []
    worker_muts: list[dict[str, Any]] = []
    for _, r in df_2ocj.iterrows():
        tok = str(r["mutation"]).strip()
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", tok)
        assert m is not None, f"Unexpected 2OCJ mutation token: {tok}"
        wt, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        parsed_muts.append({"gene": "TP53", "ref_aa": wt, "position": pos, "alt_aa": alt, "variant_id": tok})
        idx0 = map_pdb_resseq_to_seq_index(pdb_2ocj, "A", pos, wt, one_based=False)
        worker_muts.append(
            {
                "id": tok,
                "chain_id": "A",
                "pdb_position": pos,
                "seq_index_0based": idx0,
                "ref_aa": wt,
                "alt_aa": alt,
            }
        )

    # 1. Run canonical COMAVI v9 monomer geometry + Phase 1 metal detection (X-ray crystal: is_alphafold=False)
    mono_res = run_monomer_evaluation(
        parsed_muts,
        structure_path=pdb_2ocj,
        chain_id="A",
        geometry_only=True,
        is_alphafold=False,
        offline=True,
    )
    by_vid = {rec.variant_id: rec for rec in mono_res.records}

    # 2. Run batched ThermoMPNN via venv-open-ddg sidecar worker
    with tempfile.TemporaryDirectory(prefix="adr24_2ocj_") as tmp:
        td = Path(tmp)
        req_p = td / "req.json"
        resp_p = td / "resp.json"
        req = {
            "mode": "thermompnn_fold",
            "pdb_path": str(pdb_2ocj),
            "chain_id": "A",
            "mutations": worker_muts,
            "device": "cpu",
            "models_dir": str(MODELS_DIR),
        }
        req_p.write_text(json.dumps(req, indent=2), encoding="utf-8")
        proc = subprocess.run(
            [
                str(OPEN_DDG_PY),
                str(WORKER_SCRIPT),
                "--request",
                str(req_p),
                "--response",
                str(resp_p),
                "--models-dir",
                str(MODELS_DIR),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"2OCJ ThermoMPNN worker failed ({proc.returncode}): {proc.stderr}\n{proc.stdout}")
        worker_out = json.loads(resp_p.read_text(encoding="utf-8"))

    ddg_by_vid = {str(x["id"]): float(x["ddg"]) for x in worker_out["results"]}

    out_rows: list[dict[str, Any]] = []
    for _, r in df_2ocj.iterrows():
        tok = str(r["mutation"]).strip()
        rec = by_vid[tok]
        raw_ddg = ddg_by_vid[tok]
        cal_ddg = raw_ddg / UNIFORM_SCALE_K
        tier_n = _tier_number(rec.comavi_tier)
        R = abs(cal_ddg) / 2.5
        E = R / (1.0 + R)
        C = (4.0 - float(tier_n)) / 3.0 if tier_n is not None else np.nan
        isds_v2 = 0.5 * E + 0.5 * C if tier_n is not None else np.nan
        metal_caveat = bool(rec.metal_coordinating)
        out_rows.append(
            {
                "record_id": str(r["record_id"]),
                "mutation": tok,
                "is_zn_ligand": bool(r["is_zn_ligand"]),
                "exp_destabilization": float(r["exp_destabilization"]),
                "is_destab_ge_2": bool(float(r["exp_destabilization"]) >= 2.0),
                "evaluable": bool(rec.evaluable),
                "burial": rec.burial,
                "monomer_contacts": rec.monomer_contacts,
                "comavi_score": rec.comavi_score,
                "comavi_tier": rec.comavi_tier,
                "tier_number": tier_n,
                "thermompnn_raw_ddg": round(raw_ddg, 6),
                "thermompnn_cal_2x_ddg": round(cal_ddg, 6),
                "isds_v2_E": round(E, 6),
                "isds_v2_C": round(C, 6) if pd.notna(C) else np.nan,
                "isds_v2": round(isds_v2, 6) if pd.notna(isds_v2) else np.nan,
                "isds_v2_scope": "monomer_only",
                "isds_v2_eligible": True,
                "metal_coordinating": bool(rec.metal_coordinating),
                "metal_flag_source": rec.metal_flag_source,
                "isds_v2_metal_caveat": metal_caveat,
                "metal_advisory": rec.metal_advisory or "",
                "foldx_holo_ddg": float(r["ddg_holo"]),
                "foldx_stripped_apo_ddg": float(r["ddg_stripped_apo"]),
            }
        )

    df_out = pd.DataFrame(out_rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = OUT_DIR / "2ocj_monomer_isds_v2.csv"
    df_out.to_csv(out_csv, index=False)

    def _subset_stats(sub: pd.DataFrame) -> dict[str, Any]:
        y_exp = sub["exp_destabilization"].to_numpy(dtype=float)
        y_bin = sub["is_destab_ge_2"].astype(int).to_numpy()
        rho_t, p_t = spearmanr(y_exp, sub["thermompnn_cal_2x_ddg"])
        rho_t_abs, p_t_abs = spearmanr(y_exp, sub["thermompnn_cal_2x_ddg"].abs())
        rho_v2, p_v2 = spearmanr(y_exp, sub["isds_v2"])
        auc_t = float(roc_auc_score(y_bin, sub["thermompnn_cal_2x_ddg"]))
        auc_t_abs = float(roc_auc_score(y_bin, sub["thermompnn_cal_2x_ddg"].abs()))
        auc_v2 = float(roc_auc_score(y_bin, sub["isds_v2"]))
        return {
            "n": int(len(sub)),
            "n_destab_ge_2": int(y_bin.sum()),
            "thermompnn_signed_spearman_rho": round(float(rho_t), 4),
            "thermompnn_signed_spearman_p": float(p_t),
            "thermompnn_abs_spearman_rho": round(float(rho_t_abs), 4),
            "thermompnn_abs_spearman_p": float(p_t_abs),
            "thermompnn_signed_auroc_ge2": round(auc_t, 4),
            "thermompnn_abs_auroc_ge2": round(auc_t_abs, 4),
            "isds_v2_spearman_rho": round(float(rho_v2), 4),
            "isds_v2_spearman_p": float(p_v2),
            "isds_v2_auroc_ge2": round(auc_v2, 4),
        }

    c242s = df_out[df_out["mutation"] == "C242S"].iloc[0].to_dict()
    return {
        "csv_path": str(out_csv.relative_to(REPO)),
        "worker_elapsed_s": worker_out.get("elapsed_s"),
        "all_28": _subset_stats(df_out),
        "non_zn_27": _subset_stats(df_out[~df_out["is_zn_ligand"]]),
        "c242s_readout": {
            "mutation": c242s["mutation"],
            "exp_destabilization": c242s["exp_destabilization"],
            "comavi_tier": c242s["comavi_tier"],
            "comavi_score": c242s["comavi_score"],
            "thermompnn_raw_ddg": c242s["thermompnn_raw_ddg"],
            "thermompnn_cal_2x_ddg": c242s["thermompnn_cal_2x_ddg"],
            "isds_v2_E": c242s["isds_v2_E"],
            "isds_v2_C": c242s["isds_v2_C"],
            "isds_v2": c242s["isds_v2"],
            "isds_v2_scope": c242s["isds_v2_scope"],
            "metal_coordinating": bool(c242s["metal_coordinating"]),
            "metal_flag_source": c242s["metal_flag_source"],
            "isds_v2_metal_caveat": bool(c242s["isds_v2_metal_caveat"]),
            "metal_advisory": c242s["metal_advisory"],
        },
    }


def main() -> int:
    bench_csv = REPO / "validation" / "open_backend_benchmark" / "results" / "benchmark_61_open_vs_foldx.csv"
    canon_csv = RO / "scored_61var_canonical.csv"
    p46_csv = RO / "isds_v1" / "ISDS_v1_per_variant.csv"
    am39_csv = RO / "isds_v1" / "ISDS_v1_alphamissense_common_set.csv"
    arm2_csv = REPO / "validation" / "zn_pilot" / "results" / "arm2_calibration_apo_vs_holo.csv"
    pdb_2ocj = REPO / "validation" / "zn_pilot" / "structures" / "2OCJ.pdb"

    df = pd.read_csv(bench_csv)
    p46_ref = pd.read_csv(p46_csv)
    am39_ref = pd.read_csv(am39_csv)

    partner_labels = infer_partner_labels(df.columns)
    open_partners = sorted(
        {m.group(1) for c in df.columns for m in [re.fullmatch(r"open_ddg_binding_([a-z0-9]+(?:_\d)?)", c)] if m}
    )

    # 1. Recompute FoldX ISDS-v1 verbatim from scripts/comavi_v7/isds.py and verify exact reproduction
    fx_recomp = df.apply(lambda r: calculate_isds_v1(r, partner_labels), axis=1)
    df["fx_isds_v1"] = pd.to_numeric(fx_recomp["isds_v1"], errors="coerce")
    df["fx_isds_E"] = pd.to_numeric(fx_recomp["isds_energy_component"], errors="coerce")
    df["fx_isds_C"] = pd.to_numeric(fx_recomp["isds_context_component"], errors="coerce")
    df["fx_dom_axis"] = fx_recomp["isds_dominant_axis"].astype(str)

    # Verify exact match against reference_outputs/isds_v1/ISDS_v1_per_variant.csv
    p46_check = p46_ref[["system", "variant", "structural_ground_truth", "isds_v1", "reconstructed_full_score"]].merge(
        df, on=["system", "variant"], how="left", suffixes=("_ref", "")
    )
    assert len(p46_check) == len(p46_ref) and len(p46_check) == 43, f"Expected 43 P43 rows, got {len(p46_check)}"
    fx_max_diff = float((p46_check["isds_v1_ref"] - p46_check["fx_isds_v1"]).abs().max())
    fx_exact_match = fx_max_diff < 1e-6

    # 2. Compute V2-Primary and V2-S1/S2/S3 on all 61 rows
    for spec in SPECS:
        res_rows = [compute_open_composite_row(r, partner_labels, open_partners, spec) for _, r in df.iterrows()]
        df[f"{spec.name}_score"] = [x["score"] for x in res_rows]
        df[f"{spec.name}_E"] = [x["E"] for x in res_rows]
        df[f"{spec.name}_C"] = [x["C"] for x in res_rows]
        df[f"{spec.name}_R"] = [x["R"] for x in res_rows]
        df[f"{spec.name}_dom_axis"] = [x["dominant_axis"] for x in res_rows]

    # Build aligned evaluation slices
    m_p46 = p46_ref[["system", "variant", "structural_ground_truth", "reconstructed_full_score"]].merge(
        df, on=["system", "variant"], how="left"
    )
    m_p46["y_mech"] = m_p46["structural_ground_truth"].astype(int)

    m_am39 = am39_ref[["system", "variant", "clinical_y"]].merge(df, on=["system", "variant"], how="left")
    m_am39["y_clin"] = m_am39["clinical_y"].astype(int)

    m_ben14 = df[[(s, v) in BENIGN_14_KEYS for s, v in zip(df["system"], df["variant"])]].copy()
    m_ben_tier = m_ben14[m_ben14["comavi_tier"].notna()].copy()

    # 3. Evaluate FoldX ISDS-v1 + all 4 V2 specs
    methods_cfg = [
        ("FoldX_ISDS_v1", "Frozen FoldX 5.1 ISDS-v1", "fx_isds_v1", "fx_isds_E", "fx_isds_C", "fx_dom_axis"),
    ] + [
        (s.name, s.label, f"{s.name}_score", f"{s.name}_E", f"{s.name}_C", f"{s.name}_dom_axis")
        for s in SPECS
    ]

    y_p46 = m_p46["y_mech"].to_numpy(dtype=int)
    sys_p46 = m_p46["system"].to_numpy(dtype=str)
    fx_p46 = m_p46["fx_isds_v1"].to_numpy(dtype=float)

    y_am39 = m_am39["y_clin"].to_numpy(dtype=int)
    fx_am39 = m_am39["fx_isds_v1"].to_numpy(dtype=float)

    eval_table: dict[str, Any] = {}
    for key, label, s_col, e_col, c_col, dom_col in methods_cfg:
        s_p46 = m_p46[s_col].to_numpy(dtype=float)
        e_p46 = m_p46[e_col].to_numpy(dtype=float)
        s_am39 = m_am39[s_col].to_numpy(dtype=float)

        assert np.all(np.isfinite(s_p46)), f"Non-finite P46 scores in {key}"
        assert np.all(np.isfinite(s_am39)), f"Non-finite AM39 scores in {key}"

        auc_p46 = float(roc_auc_score(y_p46, s_p46))
        auc_p46_e = float(roc_auc_score(y_p46, e_p46))
        ap_p46 = float(average_precision_score(y_p46, s_p46))
        boot_p46 = system_cluster_bootstrap_auroc(
            y_p46,
            s_p46,
            sys_p46,
            ref_scores=None if key == "FoldX_ISDS_v1" else fx_p46,
        )
        perm_p_p46 = 1.0 if key == "FoldX_ISDS_v1" else paired_rank_permutation_p(y_p46, s_p46, fx_p46)
        rho_fx, rho_fx_p = spearmanr(s_p46, fx_p46)
        top10 = top_k_recovery(m_p46, s_col, e_col, 10)
        top20 = top_k_recovery(m_p46, s_col, e_col, 20)
        loso = loso_auroc(y_p46, s_p46, sys_p46)

        auc_am39 = float(roc_auc_score(y_am39, s_am39))
        perm_p_am39 = 1.0 if key == "FoldX_ISDS_v1" else paired_rank_permutation_p(y_am39, s_am39, fx_am39)

        # Benign specificity (tier-bearing subset of the 14 ledger benign variants)
        ben_vals = m_ben_tier[s_col].to_numpy(dtype=float)
        top3_ben_df = m_ben_tier.sort_values(by=s_col, ascending=False).head(3)
        top3_ben = [
            {
                "system": str(r["system"]),
                "gene": str(r["gene"]),
                "variant": str(r["variant"]),
                "tier": str(r["comavi_tier"]),
                "score": round(float(r[s_col]), 4),
                "E": round(float(r[e_col]), 4),
                "C": round(float(r[c_col]), 4),
                "dominant_axis": str(r[dom_col]),
            }
            for _, r in top3_ben_df.iterrows()
        ]
        k618e_row = df[(df["system"] == "mlh1_pms2") & (df["variant"] == "K618E")].iloc[0]

        eval_table[key] = {
            "label": label,
            "p46": {
                "n": int(len(m_p46)),
                "n_systems": int(m_p46["system"].nunique()),
                "n_pos": int(y_p46.sum()),
                "auroc": round(auc_p46, 4),
                "ci95": [boot_p46["ci95_low"], boot_p46["ci95_high"]],
                "valid_bootstrap_draws": boot_p46["valid_draws"],
                "ap": round(ap_p46, 4),
                "auroc_E_only": round(auc_p46_e, 4),
                "delta_auroc_isds_minus_E": round(auc_p46 - auc_p46_e, 4),
                "delta_auroc_vs_foldx": round(auc_p46 - float(roc_auc_score(y_p46, fx_p46)), 4),
                "delta_auroc_vs_foldx_cluster_ci95": (
                    [boot_p46["delta_vs_ref_ci95_low"], boot_p46["delta_vs_ref_ci95_high"]]
                    if "delta_vs_ref_ci95_low" in boot_p46
                    else None
                ),
                "perm_p_vs_foldx": perm_p_p46,
                "top10": top10,
                "top20": top20,
                "spearman_rho_vs_foldx": round(float(rho_fx), 4),
                "spearman_p_vs_foldx": float(rho_fx_p),
                "loso_min": loso["min_auroc"],
                "loso_min_system": loso["min_omitted_system"],
                "loso_max": loso["max_auroc"],
                "loso_max_system": loso["max_omitted_system"],
            },
            "am39": {
                "n": int(len(m_am39)),
                "n_pos": int(y_am39.sum()),
                "n_neg": int(len(y_am39) - y_am39.sum()),
                "auroc": round(auc_am39, 4),
                "delta_auroc_vs_foldx": round(auc_am39 - float(roc_auc_score(y_am39, fx_am39)), 4),
                "perm_p_vs_foldx": perm_p_am39,
            },
            "benign": {
                "n_ledger_total": int(len(m_ben14)),
                "n_tier_bearing": int(len(m_ben_tier)),
                "n_unscored_no_tier_brct": int(len(m_ben14) - len(m_ben_tier)),
                "max_score": round(float(np.max(ben_vals)), 4),
                "median_score": round(float(np.median(ben_vals)), 4),
                "count_ge_0p65": int(np.sum(ben_vals >= 0.65)),
                "count_ge_0p70": int(np.sum(ben_vals >= 0.70)),
                "mlh1_k618e_score": round(float(k618e_row[s_col]), 4),
                "top3_benign": top3_ben,
            },
        }

    bands_fx = score_band_enrichment(m_p46, "fx_isds_v1")
    bands_v2 = score_band_enrichment(m_p46, "V2-Primary_score")

    # 4. Out-of-sample monomer-only check on 2OCJ (n = 28)
    check_2ocj = run_2ocj_monomer_check()

    # 5. Evaluate Pre-Registered Sequential Gates I1 / I2 / I3 on V2-Primary
    fx_res = eval_table["FoldX_ISDS_v1"]
    v2_res = eval_table["V2-Primary"]

    i1_checks = {
        "foldx_isds_v1_exact_reproduction": fx_exact_match,
        "p46_all_finite_bounded": bool(
            np.all(np.isfinite(m_p46["V2-Primary_score"]))
            and (m_p46["V2-Primary_score"].min() >= 0.0)
            and (m_p46["V2-Primary_score"].max() < 1.0)
        ),
        "am39_all_finite_bounded": bool(
            np.all(np.isfinite(m_am39["V2-Primary_score"]))
            and (m_am39["V2-Primary_score"].min() >= 0.0)
            and (m_am39["V2-Primary_score"].max() < 1.0)
        ),
        "2ocj_all28_rho_ge_0p65": bool(
            check_2ocj["all_28"]["isds_v2_spearman_rho"] >= 0.65
            and check_2ocj["all_28"]["isds_v2_spearman_p"] < 1e-3
        ),
        "2ocj_nonzn27_rho_ge_0p65": bool(
            check_2ocj["non_zn_27"]["isds_v2_spearman_rho"] >= 0.65
            and check_2ocj["non_zn_27"]["isds_v2_spearman_p"] < 1e-3
        ),
        "2ocj_c242s_metal_caveat_flagged": bool(
            check_2ocj["c242s_readout"]["metal_coordinating"]
            and check_2ocj["c242s_readout"]["isds_v2_metal_caveat"]
        ),
    }
    i1_pass = all(i1_checks.values())

    i2_checks = {
        "p46_auroc_ge_0p78": bool(v2_res["p46"]["auroc"] >= 0.78),
        "p46_delta_vs_foldx_ge_neg0p055": bool(v2_res["p46"]["delta_auroc_vs_foldx"] >= -0.055),
        "p46_perm_p_ge_0p05": bool(v2_res["p46"]["perm_p_vs_foldx"] >= 0.05),
        "p46_composite_beats_energy_alone": bool(v2_res["p46"]["delta_auroc_isds_minus_E"] > 0.0),
        "p46_spearman_rho_vs_foldx_ge_0p75": bool(v2_res["p46"]["spearman_rho_vs_foldx"] >= 0.75),
    }
    i2_pass = all(i2_checks.values())

    i3_checks = {
        "am39_auroc_ge_0p75": bool(v2_res["am39"]["auroc"] >= 0.75),
        "am39_perm_p_ge_0p05": bool(v2_res["am39"]["perm_p_vs_foldx"] >= 0.05),
        "benign_ge_0p65_within_fx_plus_1": bool(
            v2_res["benign"]["count_ge_0p65"] <= fx_res["benign"]["count_ge_0p65"] + 1
        ),
        "benign_ge_0p70_zero": bool(v2_res["benign"]["count_ge_0p70"] == 0),
        "benign_max_within_fx_plus_0p10": bool(
            v2_res["benign"]["max_score"] <= fx_res["benign"]["max_score"] + 0.10
        ),
    }
    i3_pass = all(i3_checks.values())

    if not i1_pass or not i2_pass:
        verdict = "I1_HALT_DO_NOT_PROMOTE"
    elif not i3_pass:
        verdict = "I2_SCOPED_WITH_CAVEATS"
    else:
        verdict = "I3_APPROVED_OPEN_COMPOSITE"

    summary = {
        "adr": "ADR 0024",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seed": SEED,
        "bootstrap_draws": N_BOOT,
        "uniform_scale_k": UNIFORM_SCALE_K,
        "inputs_sha256": {
            "benchmark_61_open_vs_foldx.csv": sha256_file(bench_csv),
            "scored_61var_canonical.csv": sha256_file(canon_csv),
            "ISDS_v1_per_variant.csv": sha256_file(p46_csv),
            "ISDS_v1_alphamissense_common_set.csv": sha256_file(am39_csv),
            "arm2_calibration_apo_vs_holo.csv": sha256_file(arm2_csv),
            "2OCJ.pdb": sha256_file(pdb_2ocj),
        },
        "foldx_isds_v1_reproduction_max_abs_diff": fx_max_diff,
        "methods": eval_table,
        "score_band_enrichment_p46": {
            "FoldX_ISDS_v1": bands_fx,
            "V2-Primary": bands_v2,
        },
        "out_of_sample_2ocj_monomer": check_2ocj,
        "gates": {
            "I1": {"passed": i1_pass, "checks": i1_checks},
            "I2": {"passed": i2_pass, "checks": i2_checks},
            "I3": {"passed": i3_pass, "checks": i3_checks},
            "automated_verdict": verdict,
            "adjudication_disposition": (
                "See docs/v9/ADR_0024_isds_v2_open_composite.md and S4 Text Section 3: "
                "unsigned single-chain ISDS-v2 uses |ddG| (combining stabilizing and destabilizing "
                "predictions by magnitude), which lowers Spearman rho on signed 2OCJ unfolding "
                "energies (0.585 all-28 / 0.601 non-Zn-27) below the 0.65 I1 threshold, whereas "
                "signed ThermoMPNN achieves rho = 0.781 / 0.852 and ISDS-v2 discriminates "
                "experimental destabilizations >= 2.0 kcal/mol with ROC AUC 0.844 / 0.877."
            ),
        },
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    json_path = OUT_DIR / "ADR0024_evaluation_summary.json"
    md_path = OUT_DIR / "ADR0024_evaluation_summary.md"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Build clean Markdown summary report
    lines = [
        "# ADR 0024 Evaluation Summary — `ISDS-v2` (Open MIT Backend Composite Score)",
        "",
        f"- **Timestamp (UTC):** `{summary['timestamp_utc']}`",
        f"- **Automated Pre-Registered Gate Verdict:** **`{verdict}`** (`I1={'PASS' if i1_pass else 'FAIL'}`, `I2={'PASS' if i2_pass else 'FAIL'}`, `I3={'PASS' if i3_pass else 'FAIL'}`)",
        f"- **Frozen FoldX `ISDS-v1` Reproduction Max `|diff|`:** `{fx_max_diff:.2e}`",
        "",
        "## 1. Head-to-Head Comparison (`P46`, `AM39`, & Benign Specificity)",
        "",
        "| Method | `P46` AUROC (95% Cluster CI) | `P46` AP | `ΔAUC(ISDS−E)` | `p` vs FoldX (`P46`) | Top-10 / Top-20 (`/21`) | `ρ` vs FoldX | LOSO Min–Max | `AM39` AUROC (`p` vs FX) | Benign Max / Med (`>=0.65` / `>=0.70`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for key, _, _, _, _, _ in methods_cfg:
        m = eval_table[key]
        p46 = m["p46"]
        am39 = m["am39"]
        ben = m["benign"]
        lines.append(
            f"| **{key}** | `{p46['auroc']:.4f}` (`{p46['ci95'][0]:.4f}–{p46['ci95'][1]:.4f}`) | `{p46['ap']:.4f}` "
            f"| `{p46['delta_auroc_isds_minus_E']:+.4f}` | `{p46['perm_p_vs_foldx']:.4f}` "
            f"| `{p46['top10']['hits']}/21` / `{p46['top20']['hits']}/21` | `{p46['spearman_rho_vs_foldx']:.4f}` "
            f"| `{p46['loso_min']:.4f}–{p46['loso_max']:.4f}` "
            f"| `{am39['auroc']:.4f}` (`{am39['perm_p_vs_foldx']:.4f}`) "
            f"| `{ben['max_score']:.4f}` / `{ben['median_score']:.4f}` (`{ben['count_ge_0p65']}` / `{ben['count_ge_0p70']}`) |"
        )

    lines += [
        "",
        "## 2. Top-3 Highest-Scoring Benign Controls (Tier-Bearing `n = 12` of `14` Ledger Benign; `2` BRCT Rows Lack Tier)",
        "",
    ]
    for key, _, _, _, _, _ in methods_cfg:
        ben = eval_table[key]["benign"]
        top_str = "; ".join(
            f"`{b['system']}:{b['variant']}`={b['score']:.4f} ({b['tier']}, E={b['E']:.3f}, C={b['C']:.3f}, {b['dominant_axis']})"
            for b in ben["top3_benign"]
        )
        lines.append(f"- **{key}** (`MLH1 K618E = {ben['mlh1_k618e_score']:.4f}`): {top_str}")

    lines += [
        "",
        "## 3. `P46` Score-Band Enrichment (`FoldX ISDS-v1` vs. `V2-Primary`)",
        "",
        "| Score Band | FoldX `ISDS-v1` (`pos/n`, rate) | `V2-Primary` (`pos/n`, rate) |",
        "|---|---:|---:|",
    ]
    for bf, bv in zip(bands_fx, bands_v2):
        fx_s = f"{bf['n_pos']}/{bf['n']} ({bf['pos_rate']:.1%})" if bf["n"] > 0 else "0/0 (—)"
        v2_s = f"{bv['n_pos']}/{bv['n']} ({bv['pos_rate']:.1%})" if bv["n"] > 0 else "0/0 (—)"
        lines.append(f"| `{bf['band']}` | {fx_s} | {v2_s} |")

    c2 = check_2ocj["all_28"]
    c2n = check_2ocj["non_zn_27"]
    c242 = check_2ocj["c242s_readout"]
    lines += [
        "",
        "## 4. Out-of-Sample Monomer-Only Sanity Check (`2OCJ` Crystal p53 DBD, `n = 28`)",
        "",
        f"- **All 28 (`1` Zn + `27` non-Zn):** `ThermoMPNN` signed `ρ = {c2['thermompnn_signed_spearman_rho']:.4f}` (AUROC `>=2.0` = `{c2['thermompnn_signed_auroc_ge2']:.4f}`) vs. monomer **`V2-Primary` `ρ = {c2['isds_v2_spearman_rho']:.4f}`** (`p = {c2['isds_v2_spearman_p']:.2e}`, AUROC `>=2.0` = **`{c2['isds_v2_auroc_ge2']:.4f}`**).",
        f"- **Non-Zn 27:** `ThermoMPNN` signed `ρ = {c2n['thermompnn_signed_spearman_rho']:.4f}` (AUROC `>=2.0` = `{c2n['thermompnn_signed_auroc_ge2']:.4f}`) vs. monomer **`V2-Primary` `ρ = {c2n['isds_v2_spearman_rho']:.4f}`** (`p = {c2n['isds_v2_spearman_p']:.2e}`, AUROC `>=2.0` = **`{c2n['isds_v2_auroc_ge2']:.4f}`**).",
        f"- **Direct Zn-Ligand `C242S` (`ddg_exp = +{c242['exp_destabilization']:.2f}`):** `comavi_tier = {c242['comavi_tier']}` (score `{c242['comavi_score']}`), `ThermoMPNN raw = {c242['thermompnn_raw_ddg']:+.4f}` (`2x cal = {c242['thermompnn_cal_2x_ddg']:+.4f}`), `isds_v2 = {c242['isds_v2']:.4f}` (`E = {c242['isds_v2_E']:.4f}`, `C = {c242['isds_v2_C']:.4f}`), `metal_coordinating = {c242['metal_coordinating']}` (`{c242['metal_flag_source']}`), **`isds_v2_metal_caveat = {c242['isds_v2_metal_caveat']}`**.",
        "",
        "## 5. Gate Breakdown",
        "",
        f"- **I1 (`{'PASS' if i1_pass else 'FAIL'}`):** `{json.dumps(i1_checks)}`",
        f"- **I2 (`{'PASS' if i2_pass else 'FAIL'}`):** `{json.dumps(i2_checks)}`",
        f"- **I3 (`{'PASS' if i3_pass else 'FAIL'}`):** `{json.dumps(i3_checks)}`",
    ]
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
