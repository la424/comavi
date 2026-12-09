"""Generic multi-system variant collapse with automatic QC axis gating (COMAVI v9 PR-2)."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd

from ..qc import check_replicate_ci, check_wt_clash, normalize_gene_key
from ..scoring import ISDS_V2_REQUIRED_BACKEND, ISDS_V2_REQUIRED_CALIBRATION

_TIER_ORDER = {
    "tier 1": 1,
    "tier 2": 2,
    "tier 3": 3,
    "tier 4": 4,
    "not evaluable": 5,
    "": 6,
}

_AXIS_NORMALIZE = {
    "monomer": "monomer_folding",
    "monomer_folding": "monomer_folding",
    "complex_context": "complex_folding",
    "complex_folding": "complex_folding",
    "binding": "protein_protein_binding",
    "protein_protein_binding": "protein_protein_binding",
}

_ISDS_V1_INELIGIBLE_BACKENDS = frozenset({"stab_ddg", "geometry_only"})


class MixedBackendError(ValueError):
    """Raised when a results table mixes incompatible energy backends, calibration modes, or cofactor modes."""


def _norm_meta_token(val: Any, *, normalize_hyphens: bool = False) -> str | None:
    if val is None:
        return None
    try:
        if pd.isna(val):
            return None
    except (TypeError, ValueError):
        pass
    s = str(val).strip().lower()
    if not s or s in ("nan", "none"):
        return None
    if normalize_hyphens:
        s = s.replace("-", "_")
    return s


def _extract_backend_series(df: pd.DataFrame) -> list[str | None]:
    has_eb = "energy_backend" in df.columns
    has_b = "backend" in df.columns
    if not has_eb and not has_b:
        return [None] * len(df)
    out: list[str | None] = []
    for idx in range(len(df)):
        eb_v = _norm_meta_token(df["energy_backend"].iloc[idx], normalize_hyphens=True) if has_eb else None
        b_v = _norm_meta_token(df["backend"].iloc[idx], normalize_hyphens=True) if has_b else None
        out.append(eb_v if eb_v is not None else b_v)
    return out


def validate_backend_consistency(
    df: pd.DataFrame,
    *,
    allow_mixed_backends: bool = False,
) -> dict[str, Any]:
    """Validate that a results table uses a single consistent backend, calibration, and cofactor mode.

    Inspects optional columns ``energy_backend`` (or alias ``backend``), ``calibration_mode``,
    and ``cofactor_mode`` (case-insensitive, ignoring NaN/blank). Legacy tables omitting
    ``energy_backend`` are treated cleanly as uniform ``"legacy_unspecified"``.
    """

    if df is None or len(df) == 0:
        return {
            "mixed": False,
            "energy_backend": "legacy_unspecified",
            "calibration_mode": "",
            "cofactor_mode": "",
            "conflicts": {},
        }

    conflicts: dict[str, dict[str, int]] = {}

    # 1. energy_backend (or alias backend)
    backend_vals = [v for v in _extract_backend_series(df) if v is not None]
    backend_counts: dict[str, int] = {}
    for v in backend_vals:
        backend_counts[v] = backend_counts.get(v, 0) + 1
    if len(backend_counts) > 1:
        conflicts["energy_backend"] = backend_counts
    resolved_backend = (
        "mixed"
        if len(backend_counts) > 1
        else (next(iter(backend_counts)) if len(backend_counts) == 1 else "legacy_unspecified")
    )

    # 2. calibration_mode & cofactor_mode
    resolved_meta: dict[str, str] = {}
    for col in ("calibration_mode", "cofactor_mode"):
        counts: dict[str, int] = {}
        if col in df.columns:
            for raw in df[col]:
                tok = _norm_meta_token(raw, normalize_hyphens=False)
                if tok is not None:
                    counts[tok] = counts.get(tok, 0) + 1
        if len(counts) > 1:
            conflicts[col] = counts
            resolved_meta[col] = "mixed"
        elif len(counts) == 1:
            resolved_meta[col] = next(iter(counts))
        else:
            resolved_meta[col] = ""

    if conflicts and not allow_mixed_backends:
        parts = []
        for col, cmap in conflicts.items():
            detail = ", ".join(
                f"{val!r} ({cnt} {'row' if cnt == 1 else 'rows'})"
                for val, cnt in sorted(cmap.items())
            )
            parts.append(f"{col}: {detail}")
        raise MixedBackendError(
            "Refusing to collapse mixed energetic scoring regimes — "
            + "; ".join(parts)
            + ". Summarize each backend/calibration/cofactor mode separately, "
            "or pass --allow-mixed-backends (which flags mixed_backend_override "
            "and suppresses clean_max_isds_v1)."
        )

    return {
        "mixed": bool(conflicts),
        "energy_backend": resolved_backend,
        "calibration_mode": resolved_meta["calibration_mode"],
        "cofactor_mode": resolved_meta["cofactor_mode"],
        "conflicts": conflicts,
    }


def _row_isds_v1_eligible(row: pd.Series, *, table_mixed: bool = False) -> bool:
    """Enforce the ISDS-v1 eligibility firewall on a single input row."""

    if table_mixed:
        return False
    if "isds_v1_eligible" in row.index:
        raw_elig = row.get("isds_v1_eligible")
        if raw_elig is not None and not (isinstance(raw_elig, float) and math.isnan(raw_elig)):
            try:
                is_na = pd.isna(raw_elig)
            except (TypeError, ValueError):
                is_na = False
            if not is_na and str(raw_elig).strip() != "":
                if not _sb(raw_elig):
                    return False

    backend = _norm_meta_token(
        row.get("energy_backend", row.get("backend")),
        normalize_hyphens=True,
    )
    if backend in _ISDS_V1_INELIGIBLE_BACKENDS:
        return False

    cofactor = _norm_meta_token(row.get("cofactor_mode"))
    if cofactor == "holo_zn":
        return False

    return True


def _row_isds_v2_eligible(row: pd.Series, *, table_mixed: bool = False) -> bool:
    """Enforce the ISDS-v2 eligibility firewall (ADR 0024 I3-Scoped) on a single input row."""

    if table_mixed:
        return False

    explicit_elig: bool | None = None
    if "isds_v2_eligible" in row.index:
        raw_elig = row.get("isds_v2_eligible")
        if raw_elig is not None and not (isinstance(raw_elig, float) and math.isnan(raw_elig)):
            try:
                is_na = pd.isna(raw_elig)
            except (TypeError, ValueError):
                is_na = False
            if not is_na and str(raw_elig).strip() != "":
                explicit_elig = _sb(raw_elig)
                if not explicit_elig:
                    return False

    backend = _norm_meta_token(
        row.get("energy_backend", row.get("backend")),
        normalize_hyphens=True,
    )
    if backend != ISDS_V2_REQUIRED_BACKEND:
        return False

    cal = _norm_meta_token(row.get("calibration_mode"))
    if cal == ISDS_V2_REQUIRED_CALIBRATION:
        return True
    if cal is None and explicit_elig is True:
        return True
    return False


def _sf(val: Any) -> float | None:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return None
    try:
        if pd.isna(val):
            return None
    except (TypeError, ValueError):
        pass
    try:
        f = float(val)
        return None if (math.isnan(f) or math.isinf(f)) else f
    except (TypeError, ValueError):
        return None


def _sb(val: Any) -> bool:
    if val is None:
        return False
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    return s in ("true", "1", "yes", "y")


def _tier_rank(val: Any) -> int:
    if val is None:
        return 6
    s = str(val).strip().lower()
    return _TIER_ORDER.get(s, 6)


def _canonical_tier_label(val: Any) -> str:
    r = _tier_rank(val)
    return {1: "Tier 1", 2: "Tier 2", 3: "Tier 3", 4: "Tier 4", 5: "Not Evaluable"}.get(r, "Not Evaluable")


def _row_evaluable(row: pd.Series) -> bool:
    for col in ("evaluable", "structure_evaluable"):
        if col in row.index and pd.notna(row[col]):
            return _sb(row[col])
    plddt = _sf(row.get("best_plddt", row.get("plddt")))
    return plddt is not None and plddt >= 50.0


def _extract_row_axes_and_qc(
    row: pd.Series,
    *,
    qc_strict: bool = True,
) -> tuple[list[dict[str, Any]], list[str], float | None, float | None, dict[str, bool]]:
    """Evaluate all energetic axes on a single variant x system row with automated QC gating."""

    flags: list[str] = []
    system_name = str(row.get("system", row.get("system_id", "monomer")) or "monomer")

    # Existing string or list[dict] flags passed in input table (e.g., in-session monomer DataFrames)
    raw_qc = row.get("qc_flags")
    if isinstance(raw_qc, (list, tuple)):
        for item in raw_qc:
            if isinstance(item, dict):
                st_tok = str(item.get("status", "") or "").strip().lower()
                if st_tok and st_tok not in ("ok", "pass"):
                    flags.append(f"{item.get('gate', 'qc')}:{st_tok}({system_name})")
            else:
                t = str(item).strip()
                if t:
                    flags.append(t)
    elif raw_qc is not None and pd.notna(raw_qc) and str(raw_qc).strip():
        for tok in str(raw_qc).split(";"):
            t = tok.strip()
            if t:
                flags.append(t)

    # Construct/WT & B-factor flags
    c_status = str(row.get("qc_construct_status", "") or "").strip().lower()
    if c_status and c_status not in ("ok", "pass"):
        flags.append(f"construct:{c_status}({system_name})")
    bf_status = str(row.get("qc_bfactor_status", "") or "").strip().lower()
    if bf_status in ("warn", "fail"):
        flags.append(f"bfactor:{bf_status}({system_name})")

    # 1. WT clash gate (excludes binding axis ONLY on fail)
    binding_excluded = _sb(row.get("qc_binding_excluded", False))
    wt_ie = _sf(row.get("wt_interaction_energy"))
    wt_vdw = _sf(row.get("wt_vdw_clash"))
    wt_clash_explicit = str(row.get("wt_clash_status", "") or "").strip().lower()
    if wt_clash_explicit == "fail":
        binding_excluded = True
        flags.append(f"wt_clash_fail({system_name})")
    elif wt_clash_explicit == "warn":
        flags.append(f"wt_clash_warn({system_name})")
    elif wt_ie is not None or wt_vdw is not None:
        clash_res = check_wt_clash(wt_ie, wt_vdw)
        if clash_res.status == "fail":
            binding_excluded = True
            flags.append(f"wt_clash_fail({system_name})")
        elif clash_res.status == "warn":
            flags.append(f"wt_clash_warn({system_name})")

    if binding_excluded and not any(f.startswith("wt_clash_fail") for f in flags):
        flags.append(f"wt_clash_fail({system_name})")

    # 2. Extract candidate axes (generic column names + v7/v8 partner-specific columns)
    candidates: list[tuple[str, float, float | None]] = []

    mono_ddg = _sf(row.get("ddg_monomer", row.get("foldx_monomer_ddg")))
    mono_sd = _sf(row.get("ddg_monomer_sd", row.get("foldx_monomer_sd")))
    if mono_ddg is not None:
        candidates.append(("monomer_folding", mono_ddg, mono_sd))

    comp_ddg = _sf(row.get("ddg_complex_folding", row.get("ddg_fold")))
    comp_sd = _sf(row.get("ddg_complex_folding_sd", row.get("ddg_fold_sd")))
    if comp_ddg is not None:
        candidates.append(("complex_folding", comp_ddg, comp_sd))

    bind_ddg = _sf(row.get("ddg_binding", row.get("ddg_ppi_binding")))
    bind_sd = _sf(row.get("ddg_binding_sd", row.get("ddg_ppi_binding_sd")))
    if bind_ddg is not None:
        candidates.append(("protein_protein_binding", bind_ddg, bind_sd))

    # Also inspect any v7/v8 partner columns (ddg_fold_<partner>, ddg_binding_<partner>)
    for col in row.index:
        if col.startswith("ddg_fold_") and not col.endswith("_sd"):
            val = _sf(row[col])
            if val is not None:
                sd_v = _sf(row.get(f"{col}_sd"))
                candidates.append(("complex_folding", val, sd_v))
        elif col.startswith("ddg_binding_") and not col.endswith("_sd"):
            val = _sf(row[col])
            if val is not None:
                sd_v = _sf(row.get(f"{col}_sd"))
                candidates.append(("protein_protein_binding", val, sd_v))

    # Filter axes through QC gates (binding clash + replicate CI)
    passing_axes: list[dict[str, Any]] = []
    ci_excludes_zero: dict[str, bool] = {}
    for axis_name, ddg_val, sd_val in candidates:
        if qc_strict and axis_name == "protein_protein_binding" and binding_excluded:
            continue
        ci_passed = True
        if sd_val is not None:
            ci = check_replicate_ci(ddg_val, sd_val)
            ci_passed = ci.passed
            ci_key = f"qc_{axis_name}_ci_excludes_zero"
            ci_excludes_zero[ci_key] = ci_excludes_zero.get(ci_key, True) and bool(ci_passed)
            if qc_strict and not ci_passed:
                # Always exclude zero-straddling axes from strict energetic voting, but only
                # emit a qc_flags warning when the axis carries a putative signal (|ddg| >= 1.0)
                # so near-zero neutral variants (e.g. 0.12 ± 0.15) aren't counted as QC failures.
                if abs(ddg_val) >= 1.0:
                    flags.append(f"ci_fail:{axis_name}({system_name})")
                continue
        passing_axes.append(
            {
                "axis": axis_name,
                "system": system_name,
                "ddg": ddg_val,
                "sd": sd_val,
                "ci_passed": ci_passed,
            }
        )

    # 3. Evaluate clean ISDS-v1 on this row (exclude if driven by a QC-excluded binding axis or failed CI)
    raw_isds = _sf(row.get("isds_v1"))
    raw_dom_axis = _AXIS_NORMALIZE.get(
        str(row.get("isds_dominant_axis", "") or "").strip().lower(), ""
    )
    clean_isds: float | None = raw_isds
    if clean_isds is not None and qc_strict:
        if raw_dom_axis == "protein_protein_binding" and binding_excluded:
            clean_isds = None
        elif raw_dom_axis and not any(ax["axis"] == raw_dom_axis for ax in passing_axes) and candidates:
            # Dominant ISDS axis failed CI or clash gate -> do not propagate raw ISDS-v1
            clean_isds = None
        elif not _row_evaluable(row):
            clean_isds = None

    # 4. Evaluate clean ISDS-v2 on this row (ADR 0024; strictly gated by evaluable & QC)
    raw_isds_v2 = _sf(row.get("isds_v2"))
    raw_v2_dom_axis = _AXIS_NORMALIZE.get(
        str(row.get("isds_v2_dominant_axis", "") or "").strip().lower(), ""
    )
    clean_isds_v2: float | None = raw_isds_v2
    if clean_isds_v2 is not None and qc_strict:
        if c_status and c_status not in ("ok", "pass"):
            clean_isds_v2 = None
        elif raw_v2_dom_axis == "protein_protein_binding" and binding_excluded:
            clean_isds_v2 = None
        elif raw_v2_dom_axis and not any(ax["axis"] == raw_v2_dom_axis for ax in passing_axes) and candidates:
            clean_isds_v2 = None
        elif not _row_evaluable(row):
            clean_isds_v2 = None

    return passing_axes, flags, clean_isds, clean_isds_v2, ci_excludes_zero


def collapse_variant_results(
    df: pd.DataFrame,
    *,
    qc_strict: bool = True,
    allow_mixed_backends: bool = False,
) -> pd.DataFrame:
    """Collapse any variant x system COMAVI table to 1 clean QC-gated row per variant.

    Works identically on monomer-only and multi-system multimer tables for any gene set.
    Enforces single-backend/calibration/cofactor consistency (fail-closed via
    ``MixedBackendError`` unless ``allow_mixed_backends=True``) and the ``ISDS-v1``
    eligibility firewall (masking ``clean_max_isds_v1`` to ``NaN`` for ``stab_ddg``,
    ``geometry_only``, ``holo_zn``, explicit ``isds_v1_eligible=False``, or mixed tables).
    """

    out_cols = [
        "gene",
        "variant",
        "energy_backend",
        "isds_v1_eligible",
        "isds_v2_eligible",
        "evaluation_scope",
        "n_systems_evaluated",
        "n_systems_evaluable",
        "best_tier",
        "max_comavi_score",
        "best_plddt",
        "clean_max_isds_v1",
        "clean_max_isds_v2",
        "isds_v2_metal_caveat",
        "dominant_axis",
        "dominant_system",
        "dominant_ddg",
        "dominant_ddg_sd",
        "qc_flags",
        "metal_coordinating",
        "metal_flag_source",
        "idr_functional_motifs",
        "partner_breakdown",
    ]
    if df is None or len(df) == 0:
        return pd.DataFrame(columns=out_cols)

    consistency = validate_backend_consistency(df, allow_mixed_backends=allow_mixed_backends)
    table_mixed = bool(consistency["mixed"])
    table_backend = str(consistency["energy_backend"])

    work = df.copy()
    if "gene" not in work.columns:
        work["gene"] = "unknown"
    work["_gene_norm"] = work["gene"].map(normalize_gene_key)

    if "variant" in work.columns:
        work["_var_key"] = work["variant"].astype(str).str.strip()
    elif {"ref_aa", "position", "alt_aa"}.issubset(work.columns):
        work["_var_key"] = (
            work["ref_aa"].astype(str).str.upper()
            + work["position"].astype(str)
            + work["alt_aa"].astype(str).str.upper()
        )
    elif "variant_id" in work.columns:
        work["_var_key"] = work["variant_id"].astype(str).str.strip()
    else:
        raise ValueError("Input DataFrame must contain 'variant', 'variant_id', or (ref_aa, position, alt_aa).")

    collapsed_rows: list[dict[str, Any]] = []
    for (gene_norm, var_key), grp in work.groupby(["_gene_norm", "_var_key"], sort=False):
        n_eval_total = len(grp)
        eval_flags = [_row_evaluable(r) for _, r in grp.iterrows()]
        n_evaluable = sum(eval_flags)

        # Scope determination
        scopes = {
            str(r.get("evaluation_scope", "")).strip()
            for _, r in grp.iterrows()
            if pd.notna(r.get("evaluation_scope")) and str(r.get("evaluation_scope")).strip()
        }
        if len(scopes) == 1:
            eval_scope = next(iter(scopes))
        elif n_eval_total == 1 and str(grp.iloc[0].get("system", "")).strip().lower() in ("", "monomer"):
            eval_scope = "monomer_only"
        else:
            eval_scope = "multi_system"

        # Best tier, max comavi_score, best pLDDT
        tier_vals = [r.get("comavi_tier", r.get("min_tier", r.get("tier"))) for _, r in grp.iterrows()]
        best_tier_raw = min(tier_vals, key=_tier_rank)
        best_tier = _canonical_tier_label(best_tier_raw)

        scores = [_sf(r.get("comavi_score")) for _, r in grp.iterrows()]
        scores_clean = [s for s in scores if s is not None]
        max_score = round(max(scores_clean), 3) if scores_clean else None

        plddts = [_sf(r.get("best_plddt", r.get("plddt"))) for _, r in grp.iterrows()]
        plddts_clean = [p for p in plddts if p is not None]
        best_plddt = round(max(plddts_clean), 2) if plddts_clean else None

        # Aggregate QC-gated axes, clean ISDS-v1/v2, flags, features, and partner breakdown
        all_passing_axes: list[dict[str, Any]] = []
        all_flags: list[str] = []
        clean_isds_vals: list[float] = []
        clean_isds_v2_vals: list[float] = []
        row_elig_flags: list[bool] = []
        row_v2_elig_flags: list[bool] = []
        v2_metal_caveat_any = False
        metal_any = False
        metal_sources_seen: list[str] = []
        motifs_seen: list[str] = []
        breakdown: list[dict[str, Any]] = []

        if table_mixed:
            all_flags.append("mixed_backend_override")

        for _, row in grp.iterrows():
            sys_name = str(row.get("system", row.get("system_id", "monomer")) or "monomer")
            axes_ok, row_flags, row_clean_isds, row_clean_isds_v2, row_ci_map = _extract_row_axes_and_qc(
                row, qc_strict=qc_strict
            )
            row_elig = _row_isds_v1_eligible(row, table_mixed=table_mixed)
            row_v2_elig = _row_isds_v2_eligible(row, table_mixed=table_mixed)
            row_elig_flags.append(row_elig)
            row_v2_elig_flags.append(row_v2_elig)
            if not row_elig:
                row_clean_isds = None
            if not row_v2_elig:
                row_clean_isds_v2 = None
            all_passing_axes.extend(axes_ok)
            for fl in row_flags:
                if fl not in all_flags:
                    all_flags.append(fl)
            if row_clean_isds is not None:
                clean_isds_vals.append(row_clean_isds)
            if row_clean_isds_v2 is not None:
                clean_isds_v2_vals.append(row_clean_isds_v2)

            row_metal = _sb(row.get("metal_coordinating"))
            if row_metal:
                metal_any = True
            raw_m_src = row.get("metal_flag_source")
            if raw_m_src is not None and pd.notna(raw_m_src):
                for tok in str(raw_m_src).split(";"):
                    t_src = tok.strip()
                    if t_src and t_src.lower() not in ("none", "nan", "unknown", "residue_not_found"):
                        if t_src not in metal_sources_seen:
                            metal_sources_seen.append(t_src)
            if row_v2_elig and (row_metal or _sb(row.get("isds_v2_metal_caveat"))):
                v2_metal_caveat_any = True

            raw_motifs = row.get("idr_functional_motifs")
            if isinstance(raw_motifs, (list, tuple)):
                for m in raw_motifs:
                    lbl = m.get("description") or m.get("type") if isinstance(m, dict) else str(m)
                    if lbl and lbl not in motifs_seen:
                        motifs_seen.append(lbl)
            elif raw_motifs is not None and pd.notna(raw_motifs):
                s_m = str(raw_motifs).strip()
                if s_m and s_m not in ("[]", "none") and s_m not in motifs_seen:
                    motifs_seen.append(s_m)

            best_sys_ax = max(axes_ok, key=lambda a: abs(a["ddg"])) if axes_ok else None
            entry = {
                "system": sys_name,
                "tier": _canonical_tier_label(row.get("comavi_tier", row.get("min_tier", row.get("tier")))),
                "clean_isds_v1": round(row_clean_isds, 4) if row_clean_isds is not None else None,
                "isds_v1_eligible": row_elig,
                "clean_isds_v2": round(row_clean_isds_v2, 4) if row_clean_isds_v2 is not None else None,
                "isds_v2_eligible": row_v2_elig,
                "dominant_axis": best_sys_ax["axis"] if best_sys_ax else "none",
                "dominant_ddg": round(best_sys_ax["ddg"], 3) if best_sys_ax else None,
            }
            entry.update(row_ci_map)
            breakdown.append(entry)

        variant_isds_eligible = bool(not table_mixed and any(row_elig_flags))
        clean_max_isds = (
            round(max(clean_isds_vals), 4)
            if (variant_isds_eligible and clean_isds_vals)
            else float("nan")
        )
        variant_isds_v2_eligible = bool(not table_mixed and any(row_v2_elig_flags))
        clean_max_isds_v2 = (
            round(max(clean_isds_v2_vals), 4)
            if (variant_isds_v2_eligible and clean_isds_v2_vals)
            else float("nan")
        )

        # Choose dominant passing energetic axis across all systems by max |ddg|
        # (only when at least one system is structurally evaluable)
        if n_evaluable > 0 and all_passing_axes:
            dom = max(all_passing_axes, key=lambda a: abs(a["ddg"]))
            dom_axis = dom["axis"]
            dom_sys = dom["system"]
            dom_ddg = round(dom["ddg"], 3)
            dom_sd = round(dom["sd"], 3) if dom["sd"] is not None else None
        else:
            dom_axis = "none"
            dom_sys = ""
            dom_ddg = None
            dom_sd = None

        collapsed_rows.append(
            {
                "gene": gene_norm,
                "variant": var_key,
                "energy_backend": table_backend,
                "isds_v1_eligible": variant_isds_eligible,
                "isds_v2_eligible": variant_isds_v2_eligible,
                "evaluation_scope": eval_scope,
                "n_systems_evaluated": n_eval_total,
                "n_systems_evaluable": n_evaluable,
                "best_tier": best_tier,
                "max_comavi_score": max_score,
                "best_plddt": best_plddt,
                "clean_max_isds_v1": clean_max_isds,
                "clean_max_isds_v2": clean_max_isds_v2,
                "isds_v2_metal_caveat": v2_metal_caveat_any,
                "dominant_axis": dom_axis,
                "dominant_system": dom_sys,
                "dominant_ddg": dom_ddg,
                "dominant_ddg_sd": dom_sd,
                "qc_flags": ";".join(all_flags),
                "metal_coordinating": metal_any,
                "metal_flag_source": ";".join(metal_sources_seen) if metal_sources_seen else "none",
                "idr_functional_motifs": "; ".join(motifs_seen),
                "partner_breakdown": json.dumps(breakdown, separators=(",", ":")),
            }
        )

    return pd.DataFrame(collapsed_rows, columns=out_cols)


def write_collapsed_summary(
    collapsed_df: pd.DataFrame,
    out_csv: str | Path,
    *,
    json_path: str | Path | None = None,
    markdown_path: str | Path | None = None,
) -> dict[str, str]:
    """Write collapsed variant summary to CSV and optional JSON / Markdown reports."""

    csv_p = Path(out_csv)
    csv_p.parent.mkdir(parents=True, exist_ok=True)
    collapsed_df.to_csv(csv_p, index=False)
    written = {"csv": str(csv_p)}

    if json_path is not None:
        jp = Path(json_path)
        jp.parent.mkdir(parents=True, exist_ok=True)
        records = json.loads(collapsed_df.to_json(orient="records"))
        jp.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
        written["json"] = str(jp)

    if markdown_path is not None:
        mp = Path(markdown_path)
        mp.parent.mkdir(parents=True, exist_ok=True)
        cols = [
            "gene", "variant", "best_tier", "best_plddt", "clean_max_isds_v1",
            "dominant_axis", "dominant_system", "dominant_ddg", "qc_flags",
        ]
        hdr = "| " + " | ".join(cols) + " |\n"
        sep = "| " + " | ".join(["---"] * len(cols)) + " |\n"
        body = []
        for _, r in collapsed_df.iterrows():
            vals = ["" if pd.isna(r.get(c)) else str(r.get(c)) for c in cols]
            body.append("| " + " | ".join(vals) + " |\n")
        mp.write_text("# COMAVI Collapsed Variant Summary\n\n" + hdr + sep + "".join(body), encoding="utf-8")
        written["markdown"] = str(mp)

    return written
