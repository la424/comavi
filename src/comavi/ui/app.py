"""COMAVI v9 local Streamlit researcher GUI (`comavi ui`).

All pure-Python data/state helpers in this module intentionally avoid importing
`streamlit` at module load time so core COMAVI stays lightweight and every helper
can be unit-tested offline without installing Streamlit.
"""

from __future__ import annotations

import importlib.util
import io
import json
import os
import re
import sys
import tempfile
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pandas as pd

# Allow `streamlit run src/comavi/ui/app.py` even outside an editable install.
if importlib.util.find_spec("comavi") is None:
    _src_root = str(Path(__file__).resolve().parents[2])
    if _src_root not in sys.path:
        sys.path.insert(0, _src_root)

from comavi.backends import MissingBackendDependencyError, get_backend, list_backends
from comavi.features import annotate_variant_features
from comavi.monomer import (
    MONOMER_SCOPE_INTERPRETATION,
    fetch_alphafold_monomer,
    run_monomer_evaluation,
)
from comavi.multimer import (
    MultimerRunConfig,
    inspect_complex_structure,
    run_multimer_pipeline,
)
from comavi.qc import check_bfactor_plddt
from comavi.scoring import compute_isds_v2
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui.viewer3d import build_3dmol_html
from comavi.version import ENGINE_VERSION

UI_INSTALL_HINT = (
    "Optional dependency `streamlit` is not installed. "
    "Install it with: pip install 'comavi[ui]'"
)

HOLO_ZN_ADR0022_ADVISORY = (
    "ADR 0022 (Z2-Scoped holo-Zn mode): retains ZN HETATM ions and audits post-RepairPDB "
    "coordination geometry (1.9-2.7 A); raw FoldX Partial Covalent Bonds spikes (~2.2x on "
    "coordinating Cys/His) are directional/ranking-only and excluded from frozen ISDS-v1."
)


def detect_sidecar_open_ddg_python() -> str | None:
    """Discover optional PyTorch sidecar Python for MIT ThermoMPNN/StaB-ddG inference.

    Resolution order:
      1. ``COMAVI_OPEN_DDG_PYTHON`` environment variable (if pointing to an existing file),
      2. Sibling ``../venv-open-ddg/bin/python`` relative to the repo root or CWD.
    """

    env_val = os.environ.get("COMAVI_OPEN_DDG_PYTHON", "").strip()
    if env_val:
        env_path = Path(env_val).expanduser()
        if env_path.is_file():
            return str(env_path)

    candidates = [
        Path(__file__).resolve().parents[4] / "venv-open-ddg" / "bin" / "python",
        Path.cwd().parent / "venv-open-ddg" / "bin" / "python",
    ]
    for cand in candidates:
        if cand.is_file():
            return str(cand)
    return None

_VARIANT_RE = re.compile(
    r"^(?:(?P<gene>[A-Za-z0-9_.-]+)[:\s]+)?"
    r"(?:p\.)?(?P<ref>[ACDEFGHIKLMNPQRSTVWY])"
    r"(?P<pos>\d+)"
    r"(?P<alt>[ACDEFGHIKLMNPQRSTVWY])$",
    re.IGNORECASE,
)


def parse_variant_list_text(
    raw_text: str,
    *,
    default_gene: str = "UNKNOWN",
) -> list[dict[str, Any]]:
    """Parse comma-, semicolon-, or newline-separated missense variants into records.

    Accepts tokens such as ``C253S``, ``p.H281Y``, or ``ZIC3:C253S``.
    """

    tokens = [t.strip() for t in re.split(r"[,;\n]+", raw_text or "") if t.strip()]
    if not tokens:
        raise ValueError("No variants supplied. Enter e.g. 'C253S, H281Y'.")

    parsed: list[dict[str, Any]] = []
    for tok in tokens:
        m = _VARIANT_RE.match(tok)
        if not m:
            raise ValueError(
                f"Invalid missense variant token {tok!r}. Expected format like 'C253S', 'p.C253S', or 'ZIC3:C253S'."
            )
        gene = (m.group("gene") or default_gene or "UNKNOWN").strip().upper()
        ref_aa = m.group("ref").upper()
        pos = int(m.group("pos"))
        alt_aa = m.group("alt").upper()
        if ref_aa == alt_aa:
            raise ValueError(f"Synonymous token {tok!r} is not a missense substitution.")
        parsed.append(
            {
                "gene": gene,
                "ref_aa": ref_aa,
                "position": pos,
                "alt_aa": alt_aa,
                "variant": f"{ref_aa}{pos}{alt_aa}",
            }
        )
    return parsed


def build_backend_registry_table() -> list[dict[str, Any]]:
    """Return transparent backend registry rows with license and validation status."""

    guidance = {
        "validated_canonical": "Canonical FoldX 5.1 benchmarked engine (ISDS-v1 validated).",
        "triage_only": "Instant geometry/QC/feature triage only; energetic ΔΔG and mechanism calls withheld.",
        "validated_open_alternative": (
            "MIT-licensed open alternative (ThermoMPNN + StaB-ddG; ADR 0023 O3-Scoped with "
            "uniform 2x zero-intercept scale k=0.50; excluded from frozen ISDS-v1; "
            "omits metal ions — check Phase 1 metal_coordinating flag)."
        ),
        "experimental_unbenchmarked": "Experimental MIT neural adapter; not calibrated for ISDS-v1 clinical triage.",
    }
    rows: list[dict[str, Any]] = []
    for key, info in list_backends().items():
        vstatus = str(info["validation_status"])
        rows.append(
            {
                "backend": key,
                "license_type": info["license_type"],
                "validation_status": vstatus,
                "supports_monomer": bool(info["supports_monomer"]),
                "supports_ppi_binding": bool(info["supports_ppi_binding"]),
                "usage_guidance": guidance.get(vstatus, ""),
            }
        )
    return rows


def build_qc_and_feature_inspector_rows(
    records: Sequence[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Normalize per-variant QC gates (pass/warn/fail) and metal/IDR advisories for Tab 3."""

    rows: list[dict[str, Any]] = []
    for rec in records:
        c_status = str(rec.get("qc_construct_status", "pass") or "pass").lower()
        bf_status = str(rec.get("qc_bfactor_status", "pass") or "pass").lower()
        ci_passed = rec.get("qc_ci_passed")
        ci_status = "not_run" if ci_passed is None else ("pass" if bool(ci_passed) else "fail")

        if c_status not in ("ok", "pass") or bf_status == "fail" or ci_status == "fail":
            overall = "fail"
        elif bf_status == "warn" or "wt_clash_warn" in str(rec.get("qc_flags", "")):
            overall = "warn"
        elif "wt_clash_fail" in str(rec.get("qc_flags", "")) or "ci_fail" in str(rec.get("qc_flags", "")):
            overall = "fail"
        else:
            overall = "pass"

        motifs = rec.get("idr_functional_motifs", [])
        if isinstance(motifs, (list, tuple)):
            motif_labels = [
                m.get("description") or m.get("type") if isinstance(m, dict) else str(m)
                for m in motifs
            ]
            motif_str = "; ".join(lbl for lbl in motif_labels if lbl)
        else:
            motif_str = str(motifs or "").strip()

        plddt = rec.get("plddt", rec.get("best_plddt"))
        disordered_motif_flag = bool(motif_str) and (plddt is not None and float(plddt) < 50.0)

        variant_label = rec.get("variant")
        if not variant_label and all(rec.get(k) is not None for k in ("ref_aa", "position", "alt_aa")):
            variant_label = f"{rec['ref_aa']}{rec['position']}{rec['alt_aa']}"
        if not variant_label:
            variant_label = rec.get("variant_id", "")

        rows.append(
            {
                "gene": rec.get("gene", ""),
                "variant": variant_label,
                "overall_qc": overall,
                "construct_wt_gate": "pass" if c_status in ("ok", "pass") else f"fail ({c_status})",
                "bfactor_plddt_gate": bf_status,
                "replicate_ci_gate": ci_status,
                "plddt": plddt,
                "metal_coordinating": bool(rec.get("metal_coordinating", False)),
                "metal_flag_source": rec.get("metal_flag_source", "none"),
                "disordered_idr_motif_flag": disordered_motif_flag,
                "idr_functional_motifs": motif_str,
                "qc_flags": rec.get("qc_flags", ""),
                "advisories": "; ".join(rec.get("advisories", []))
                if isinstance(rec.get("advisories"), (list, tuple))
                else str(rec.get("advisories", "") or ""),
            }
        )
    return rows


def run_monomer_triage_for_ui(
    *,
    variants_text: str,
    gene_name: str = "UNKNOWN",
    uniprot_id: str | None = None,
    structure_path: str | Path | None = None,
    chain_id: str = "A",
    backend_name: str = "geometry_only",
    foldx_binary: str | Path | None = None,
    holo_zn: bool = False,
    stabddg_script: str | Path | None = None,
    python_bin: str | Path | None = None,
    is_alphafold: bool = True,
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
) -> dict[str, Any]:
    """Execute Tab 1 monomer triage/run through PR-1 & PR-2 APIs without Streamlit coupling."""

    parsed = parse_variant_list_text(variants_text, default_gene=gene_name)
    resolved_structure = Path(structure_path) if structure_path else None
    fetch_note = ""

    if resolved_structure is None:
        uid = (uniprot_id or "").strip().upper()
        if not uid:
            raise ValueError("Provide either a UniProt ID or an uploaded .cif/.pdb structure.")
        fetched = fetch_alphafold_monomer(uid, offline=offline)
        resolved_structure = fetched.cif_path
        src_label = "cache" if fetched.from_cache else "AlphaFold DB API"
        fetch_note = f"Fetched AlphaFold DB monomer ({src_label}): {resolved_structure.name}"

    struct_text = resolved_structure.read_text(encoding="utf-8", errors="replace")
    struct_fmt = "pdb" if resolved_structure.suffix.lower() == ".pdb" else "cif"
    highlights = [
        {"position": v["position"], "label": v["variant"], "chain_id": chain_id}
        for v in parsed
    ]

    bname = backend_name.strip().lower().replace("-", "_")
    if bname == "stab_ddg":
        resolved_py = str(python_bin) if python_bin else detect_sidecar_open_ddg_python()
        backend = get_backend(
            "stab_ddg",
            stabddg_script=stabddg_script,
            python_bin=resolved_py,
        )
        uid_clean = (uniprot_id or "").strip().upper() or None
        with tempfile.TemporaryDirectory(prefix="comavi_ui_stab_geom_") as tmp:
            var_csv = Path(tmp) / "variants.csv"
            pd.DataFrame(parsed)[["gene", "ref_aa", "position", "alt_aa"]].to_csv(var_csv, index=False)
            geom_eval = run_monomer_evaluation(
                var_csv,
                structure_path=resolved_structure,
                uniprot_id=uid_clean,
                chain_id=chain_id,
                geometry_only=True,
                is_alphafold=is_alphafold,
                offline=offline,
                feature_json=feature_json,
            )
        geom_by_key = {
            (r.ref_aa.upper(), int(r.position), r.alt_aa.upper()): r
            for r in geom_eval.records
        }
        plddt_qc = check_bfactor_plddt(resolved_structure, chain_id, is_alphafold=is_alphafold)
        plddt_by_pos: dict[int, float] = plddt_qc.details.get("plddt_by_position", {})
        stab_records: list[dict[str, Any]] = []
        advisories = [
            "MIT-licensed open alternative (ThermoMPNN + StaB-ddG; ADR 0023 O3-Scoped, "
            "uniform 2x zero-intercept scale k=0.50; ADR 0024 ISDS-v2 enabled); monomer-only scope. "
            "Neural backend omits coordinated metal ions (e.g., Zn2+); inspect Phase 1 metal_coordinating flag (ADR 0022)."
        ]
        for v in parsed:
            vid = f"{v['gene']}_{v['variant']}"
            try:
                res = backend.score_variant(
                    structure_path=resolved_structure,
                    chain_id=chain_id,
                    position=v["position"],
                    ref_aa=v["ref_aa"],
                    alt_aa=v["alt_aa"],
                    variant_id=vid,
                )
            except MissingBackendDependencyError as exc:
                raise MissingBackendDependencyError(str(exc)) from exc
            grec = geom_by_key.get((v["ref_aa"].upper(), int(v["position"]), v["alt_aa"].upper()))
            plddt_val = grec.plddt if grec is not None else plddt_by_pos.get(v["position"])
            evaluable_v = grec.evaluable if grec is not None else (plddt_val is None or plddt_val >= 50.0)
            tier_v = grec.comavi_tier if grec is not None else "Not Evaluable"
            score_v = grec.comavi_score if grec is not None else None
            cal_mode = str(res.metadata.get("calibration_mode") or "uniform_2x_adr0023")
            cal_ddg = res.metadata.get("calibrated_ddg", res.monomer_ddg)
            if grec is not None:
                metal_coord = grec.metal_coordinating
                metal_src = grec.metal_flag_source
                metal_adv = grec.metal_advisory
                idr_motifs = list(grec.idr_functional_motifs)
                idr_adv = grec.idr_advisory
                qc_construct = grec.qc_construct_status
            else:
                feat = annotate_variant_features(
                    position=v["position"],
                    structure=resolved_structure,
                    chain_id=chain_id,
                    uniprot_id=uid_clean,
                    plddt=plddt_val,
                    offline=offline,
                    feature_json=feature_json,
                )
                metal_coord = feat.metal_coordinating
                metal_src = feat.metal_flag_source
                metal_adv = feat.metal_advisory
                idr_motifs = list(feat.idr_functional_motifs)
                idr_adv = feat.idr_advisory
                qc_construct = "ok"

            v2_res = compute_isds_v2(
                tier_v,
                {"monomer": cal_ddg},
                energy_backend="stab_ddg",
                calibration_mode=cal_mode,
                evaluation_scope="monomer_only",
                metal_coordinating=metal_coord,
                evaluable=evaluable_v,
                qc_pass=(qc_construct in ("ok", "pass") and res.status == "ok"),
            )
            rec_dict = res.to_dict()
            rec_dict.update(
                {
                    "gene": v["gene"],
                    "variant": v["variant"],
                    "ref_aa": v["ref_aa"],
                    "position": v["position"],
                    "alt_aa": v["alt_aa"],
                    "system": "monomer",
                    "evaluation_scope": "monomer_only",
                    "ppi_interfaces_evaluated": False,
                    "energy_backend": "stab_ddg",
                    "calibration_mode": cal_mode,
                    "cofactor_mode": "apo",
                    "isds_v1_eligible": False,
                    "qc_construct_status": qc_construct,
                    "plddt": plddt_val,
                    "evaluable": evaluable_v,
                    "comavi_tier": tier_v,
                    "comavi_score": score_v,
                    "burial": grec.burial if grec is not None else None,
                    "monomer_contacts": grec.monomer_contacts if grec is not None else None,
                    "qc_bfactor_status": plddt_qc.status,
                    "ddg_monomer": cal_ddg,
                    "ddg_monomer_sd": res.monomer_sd,
                    "raw_ddg": res.metadata.get("raw_ddg"),
                    "calibrated_ddg": cal_ddg,
                    "metal_coordinating": metal_coord,
                    "metal_flag_source": metal_src,
                    "metal_advisory": metal_adv,
                    "idr_functional_motifs": idr_motifs,
                    "idr_advisory": idr_adv,
                    **v2_res.to_dict(),
                }
            )
            for extra_adv in (metal_adv, idr_adv):
                if extra_adv and extra_adv not in advisories:
                    advisories.append(extra_adv)
            stab_records.append(rec_dict)
        return {
            "engine_version": ENGINE_VERSION,
            "backend_name": "stab_ddg",
            "validation_status": backend.validation_status,
            "cofactor_mode": "apo",
            "sidecar_python": resolved_py,
            "evaluation_scope": "monomer_only",
            "ppi_interfaces_evaluated": False,
            "scope_banner": MONOMER_SCOPE_INTERPRETATION,
            "fetch_note": fetch_note,
            "structure_text": struct_text,
            "structure_fmt": struct_fmt,
            "chain_id": chain_id,
            "highlight_residues": highlights,
            "records": stab_records,
            "qc_inspector_rows": build_qc_and_feature_inspector_rows(stab_records),
            "advisories": advisories,
        }

    geometry_only = bname == "geometry_only" or not foldx_binary
    cofactor_mode = "holo_zn" if (not geometry_only and holo_zn) else "apo"
    with tempfile.TemporaryDirectory(prefix="comavi_ui_mono_") as tmp:
        var_csv = Path(tmp) / "variants.csv"
        pd.DataFrame(parsed)[["gene", "ref_aa", "position", "alt_aa"]].to_csv(var_csv, index=False)
        eval_res = run_monomer_evaluation(
            var_csv,
            structure_path=resolved_structure,
            uniprot_id=(uniprot_id or "").strip().upper() or None,
            chain_id=chain_id,
            foldx_binary=None if geometry_only else Path(foldx_binary),
            geometry_only=geometry_only,
            is_alphafold=is_alphafold,
            offline=offline,
            feature_json=feature_json,
        )

    rec_dicts = [r.to_dict() for r in eval_res.records]
    advisories: list[str] = []
    if cofactor_mode == "holo_zn":
        advisories.append(HOLO_ZN_ADR0022_ADVISORY)
    for r in rec_dicts:
        for adv in r.get("advisories", []):
            if adv and adv not in advisories:
                advisories.append(adv)

    return {
        "engine_version": ENGINE_VERSION,
        "backend_name": "geometry_only" if geometry_only else "foldx51",
        "validation_status": "triage_only" if geometry_only else "validated_canonical",
        "cofactor_mode": cofactor_mode,
        "evaluation_scope": eval_res.evaluation_scope,
        "ppi_interfaces_evaluated": eval_res.ppi_interfaces_evaluated,
        "scope_banner": eval_res.scope_interpretation,
        "fetch_note": fetch_note,
        "structure_text": struct_text,
        "structure_fmt": struct_fmt,
        "chain_id": chain_id,
        "highlight_residues": highlights,
        "records": rec_dicts,
        "qc_inspector_rows": build_qc_and_feature_inspector_rows(rec_dicts),
        "advisories": advisories,
    }


def _dataframe_to_markdown_report(collapsed_df: pd.DataFrame) -> str:
    cols = [
        "gene",
        "variant",
        "best_tier",
        "best_plddt",
        "clean_max_isds_v1",
        "dominant_axis",
        "dominant_system",
        "dominant_ddg",
        "qc_flags",
    ]
    hdr = "| " + " | ".join(cols) + " |\n"
    sep = "| " + " | ".join(["---"] * len(cols)) + " |\n"
    body = []
    for _, row in collapsed_df.iterrows():
        vals = ["" if pd.isna(row.get(c)) else str(row.get(c)) for c in cols]
        body.append("| " + " | ".join(vals) + " |\n")
    return "# COMAVI Collapsed Variant Summary\n\n" + hdr + sep + "".join(body)


def format_tab1_preview_dataframe(
    records: Sequence[dict[str, Any]],
    *,
    backend_name: str = "geometry_only",
) -> pd.DataFrame:
    """Order high-signal monomer columns first and suppress redundant/all-None multimer columns."""

    df = pd.DataFrame(list(records))
    if df.empty:
        return df

    # Drop redundant scope_interpretation (already shown in the Tab 1 blue banner & full CSV download)
    if "scope_interpretation" in df.columns:
        df = df.drop(columns=["scope_interpretation"])

    # Drop all-None/all-NaN multimer columns in monomer-only preview
    drop_multimer = [
        c
        for c in df.columns
        if (c.startswith("complex_fold_") or c.startswith("binding_")) and df[c].isna().all()
    ]
    if drop_multimer:
        df = df.drop(columns=drop_multimer)

    bname = (backend_name or "").strip().lower().replace("-", "_")
    priority = [
        "variant_id",
        "plddt",
        "comavi_tier",
        "comavi_score",
        "monomer_ddg",
    ]
    if bname == "stab_ddg":
        priority.extend(["isds_v2", "isds_v2_metal_caveat", "raw_ddg", "calibrated_ddg"])
    priority.extend(
        [
            "metal_coordinating",
            "metal_flag_source",
            "idr_functional_motifs",
            "status",
        ]
    )

    ordered = [c for c in priority if c in df.columns]
    remaining = [c for c in df.columns if c not in ordered]
    return df[ordered + remaining]


def format_tab1_multimer_preview_dataframe(
    records: Sequence[dict[str, Any]],
    *,
    backend_name: str = "geometry_only",
) -> pd.DataFrame:
    """Order high-signal 3-axis multimer columns first for clean Tab 1 display."""

    df = pd.DataFrame(list(records))
    if df.empty:
        return df

    if "scope_interpretation" in df.columns:
        df = df.drop(columns=["scope_interpretation"])
    if "advisories" in df.columns:
        df = df.drop(columns=["advisories"])

    bname = (backend_name or "").strip().lower().replace("-", "_")
    priority = [
        "variant_id",
        "plddt",
        "is_interface",
        "inter_contacts",
        "min_partner_dist_A",
        "comavi_tier",
        "comavi_score",
        "burial",
        "ddg_monomer",
        "ddg_complex_folding",
        "ddg_binding",
        "mechanism_call",
        "metal_coordinating",
        "metal_flag_source",
        "qc_flags",
        "status",
    ]
    if bname == "stab_ddg":
        priority.extend(["isds_v2", "isds_v2_metal_caveat", "raw_ddg_monomer", "raw_ddg_complex_folding", "raw_ddg_binding"])
    if bname == "geometry_only":
        # Hide empty energetic columns in instant geometry triage preview
        drop_empty = [
            c
            for c in df.columns
            if (c.startswith("ddg_") or c.startswith("raw_ddg_") or c.startswith("calibrated_ddg_"))
            and df[c].isna().all()
        ]
        if drop_empty:
            df = df.drop(columns=drop_empty)

    ordered = [c for c in priority if c in df.columns]
    remaining = [c for c in df.columns if c not in ordered]
    return df[ordered + remaining]


def run_multimer_triage_for_ui(
    *,
    structure_path: str | Path,
    target_chain: str,
    partner_chains: Sequence[str],
    variants_text: str,
    gene_name: str = "UNKNOWN",
    system_name: str | None = None,
    uniprot_id: str | None = None,
    backend_name: str = "geometry_only",
    open_ddg_python: str | Path | None = None,
    foldx_binary: str | Path | None = None,
    holo_zn: bool = False,
    replicates: int = 3,
    is_alphafold: bool = True,
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
) -> dict[str, Any]:
    """Execute Tab 1 Multimer / PPI Complex pipeline without Streamlit coupling."""

    resolved_path = Path(structure_path)
    bname = (backend_name or "geometry_only").strip().lower().replace("-", "_")
    resolved_py = (
        str(open_ddg_python)
        if open_ddg_python
        else (detect_sidecar_open_ddg_python() if bname == "stab_ddg" else None)
    )
    cofactor_mode = "holo_zn" if (bname == "foldx51" and holo_zn) else "apo"

    cfg = MultimerRunConfig(
        structure_path=resolved_path,
        target_chain=target_chain,
        partner_chains=list(partner_chains),
        variants=variants_text,
        gene=gene_name,
        system_name=system_name or None,
        uniprot_id=(uniprot_id or "").strip().upper() or None,
        backend_name=bname,
        open_ddg_python=resolved_py,
        foldx_binary=Path(foldx_binary) if foldx_binary else None,
        cofactor_mode=cofactor_mode,
        replicates=int(replicates),
        is_alphafold=is_alphafold,
        offline=offline,
        feature_json=feature_json,
    )
    res = run_multimer_pipeline(cfg)
    rec_dicts = [r.to_dict() for r in res.records]
    struct_text = resolved_path.read_text(encoding="utf-8", errors="replace")
    highlights = [
        {"position": r.position, "label": r.variant, "chain_id": res.target_chain}
        for r in res.records
        if r.qc_construct_status in ("ok", "pass")
    ]
    n_interface = sum(1 for r in res.records if r.is_interface)
    n_tier12 = sum(1 for r in res.records if r.comavi_tier in ("Tier 1", "Tier 2"))
    n_metal = sum(1 for r in res.records if r.metal_coordinating)

    return {
        "engine_version": ENGINE_VERSION,
        "evaluation_scope": res.evaluation_scope,
        "ppi_interfaces_evaluated": res.ppi_interfaces_evaluated,
        "backend_name": res.energy_backend,
        "calibration_mode": res.calibration_mode,
        "cofactor_mode": res.cofactor_mode,
        "isds_v1_eligible": res.isds_v1_eligible,
        "system": res.system,
        "target_chain": res.target_chain,
        "partner_chains": list(res.partner_chains),
        "structure_text": struct_text,
        "structure_fmt": res.structure_format,
        "interface_residues_by_chain": res.interface_residues_by_chain,
        "highlight_residues": highlights,
        "records": rec_dicts,
        "preview_df": format_tab1_multimer_preview_dataframe(rec_dicts, backend_name=res.energy_backend),
        "csv_text": res.to_dataframe().to_csv(index=False),
        "qc_inspector_rows": build_qc_and_feature_inspector_rows(rec_dicts),
        "advisories": list(res.advisories),
        "kpi": {
            "n_variants": len(res.records),
            "n_interface": n_interface,
            "n_tier12": n_tier12,
            "n_metal": n_metal,
        },
    }


def summarize_uploaded_results_for_ui(
    df: pd.DataFrame,
    *,
    qc_strict: bool = True,
    allow_mixed_backends: bool = False,
) -> dict[str, Any]:
    """Run PR-2 `collapse_variant_results` and build downloadable CSV/Markdown payloads."""

    has_metal_col = "metal_coordinating" in df.columns and bool(df["metal_coordinating"].notna().any())
    collapsed = collapse_variant_results(
        df,
        qc_strict=qc_strict,
        allow_mixed_backends=allow_mixed_backends,
    )
    csv_text = collapsed.to_csv(index=False)
    md_text = _dataframe_to_markdown_report(collapsed)
    records = json.loads(collapsed.to_json(orient="records"))
    n_flagged = sum(1 for r in records if str(r.get("qc_flags") or "").strip())
    n_metal = sum(1 for r in records if bool(r.get("metal_coordinating")))
    detected_backend = (
        str(collapsed["energy_backend"].iloc[0])
        if len(collapsed) > 0 and "energy_backend" in collapsed.columns
        else "legacy_unspecified"
    )
    isds_eligible = (
        bool(collapsed["isds_v1_eligible"].all())
        if len(collapsed) > 0 and "isds_v1_eligible" in collapsed.columns
        else True
    )
    isds_v2_eligible = (
        bool(collapsed["isds_v2_eligible"].all())
        if len(collapsed) > 0 and "isds_v2_eligible" in collapsed.columns
        else False
    )
    return {
        "collapsed_df": collapsed,
        "records": records,
        "csv_text": csv_text,
        "markdown_text": md_text,
        "n_input_rows": len(df),
        "n_variants": len(collapsed),
        "n_qc_flagged": n_flagged,
        "n_metal_flagged": n_metal,
        "has_metal_coordinating_column": has_metal_col,
        "metal_metric_display": int(n_metal) if has_metal_col else "N/A (not in CSV)",
        "energy_backend": detected_backend,
        "isds_v1_eligible": isds_eligible,
        "isds_v2_eligible": isds_v2_eligible,
        "qc_inspector_rows": build_qc_and_feature_inspector_rows(records),
    }


def render_app() -> None:
    """Render the 4-tab COMAVI v9 local Streamlit researcher interface."""

    try:
        import streamlit as st
        import streamlit.components.v1 as components
    except ImportError as exc:
        raise ImportError(UI_INSTALL_HINT) from exc

    st.set_page_config(
        page_title=f"COMAVI {ENGINE_VERSION} — Local Structural Variant Workbench",
        layout="wide",
    )
    st.title(f"COMAVI {ENGINE_VERSION} — Structural Variant Workbench")
    st.caption(
        "Complex-aware structural and genomic evidence framework | Local researcher UI "
        "(PR-1 QC gates & monomer mode + PR-2 collapse & EnergyBackends)"
    )

    tab1, tab2, tab3, tab4 = st.tabs(
        [
            "1. Quick Triage / Complex Run",
            "2. Multi-System Summary (summarize)",
            "3. QC & Metal/IDR Inspector",
            "4. Backend Registry & Validation Status",
        ]
    )

    with tab1:
        st.subheader("Structural Variant Evaluation (Monomer or Multimer / PPI Complex)")
        tab1_mode = st.radio(
            "Evaluation mode",
            options=["monomer", "multimer"],
            format_func=lambda m: (
                "Monomer (Single Chain / AFDB)" if m == "monomer" else "Multimer / PPI Complex"
            ),
            horizontal=True,
            key="comavi_tab1_mode",
        )

        if tab1_mode == "monomer":
            st.info(MONOMER_SCOPE_INTERPRETATION)

            col_a, col_b = st.columns(2)
            with col_a:
                gene_in = st.text_input("Gene symbol", value="ZIC3")
                uniprot_in = st.text_input(
                    "UniProt accession (auto-fetch AlphaFold DB monomer)",
                    value="O60481",
                )
                uploaded_struct = st.file_uploader(
                    "Or upload local structure (.cif / .pdb)",
                    type=["cif", "mmcif", "pdb"],
                )
                chain_in = st.text_input("Target chain ID", value="A")

            with col_b:
                variants_in = st.text_area(
                    "Missense variants (comma or newline separated)",
                    value="C253S, H281Y",
                    height=100,
                )
                backend_choice = st.selectbox(
                    "Energy backend",
                    options=["geometry_only", "foldx51", "stab_ddg"],
                    format_func=lambda x: {
                        "geometry_only": "geometry_only (instant open triage; default)",
                        "foldx51": "foldx51 (validated canonical; requires local binary)",
                        "stab_ddg": "stab_ddg (validated open alternative; MIT, uniform 2x calibrated)",
                    }[x],
                )
                foldx_path = ""
                holo_zn_flag = False
                stab_path = ""
                sidecar_py_in = ""
                if backend_choice == "foldx51":
                    foldx_path = st.text_input("Local FoldX 5.1 binary path", value="")
                    holo_zn_flag = st.checkbox(
                        "Enable holo-Zn cofactor mode (`holo_zn`, ADR 0022 Z2-Scoped)",
                        value=False,
                    )
                    if holo_zn_flag:
                        st.warning(HOLO_ZN_ADR0022_ADVISORY)
                elif backend_choice == "stab_ddg":
                    detected_py = detect_sidecar_open_ddg_python() or ""
                    st.info(
                        "Validated open alternative (`stab_ddg`, MIT: ThermoMPNN + StaB-ddG; "
                        "ADR 0023 O3-Scoped, uniform 2x zero-intercept scale `k = 0.50`, excluded from frozen ISDS-v1). "
                        "Requires PyTorch sidecar (`COMAVI_OPEN_DDG_PYTHON` or `../venv-open-ddg/bin/python`); "
                        "omits metal ions — inspect Phase 1 `metal_coordinating` flag."
                    )
                    sidecar_py_in = st.text_input(
                        "Sidecar Python binary (`COMAVI_OPEN_DDG_PYTHON` or `../venv-open-ddg/bin/python`)",
                        value=detected_py,
                    )
                    stab_path = st.text_input("Optional local `run_stabddg.py` path", value="")
                offline_flag = st.checkbox("Offline mode (cache / local files only)", value=False)

            if st.button("Run Monomer Evaluation", type="primary"):
                try:
                    tmp_path: Path | None = None
                    if uploaded_struct is not None:
                        suffix = Path(uploaded_struct.name).suffix or ".cif"
                        with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tf:
                            tf.write(uploaded_struct.getvalue())
                            tmp_path = Path(tf.name)

                    res = run_monomer_triage_for_ui(
                        variants_text=variants_in,
                        gene_name=gene_in,
                        uniprot_id=uniprot_in,
                        structure_path=tmp_path,
                        chain_id=chain_in,
                        backend_name=backend_choice,
                        foldx_binary=foldx_path or None,
                        holo_zn=holo_zn_flag,
                        stabddg_script=stab_path or None,
                        python_bin=sidecar_py_in or None,
                        offline=offline_flag,
                    )
                    st.session_state["comavi_last_qc_rows"] = res["qc_inspector_rows"]
                    st.session_state["comavi_last_structure"] = {
                        "structure_text": res["structure_text"],
                        "fmt": res["structure_fmt"],
                        "chain_id": res["chain_id"],
                        "partner_chains": [],
                        "interface_residues": None,
                        "highlight_residues": res["highlight_residues"],
                        "default_color_by": "plddt",
                    }
                    st.success(
                        f"Completed [{res['backend_name']}] | scope=`{res['evaluation_scope']}` "
                        f"| ppi_interfaces_evaluated=`{res['ppi_interfaces_evaluated']}`"
                    )
                    if res["fetch_note"]:
                        st.caption(res["fetch_note"])
                    for adv in res["advisories"]:
                        st.warning(adv)
                    preview_df = format_tab1_preview_dataframe(
                        res["records"], backend_name=res["backend_name"]
                    )
                    st.dataframe(preview_df, hide_index=True, use_container_width=True)
                    full_csv = pd.DataFrame(res["records"]).to_csv(index=False)
                    st.download_button(
                        "Download Full Monomer CSV",
                        data=full_csv,
                        file_name=f"comavi_monomer_{gene_in.strip().lower() or 'results'}.csv",
                        mime="text/csv",
                    )
                except Exception as exc:
                    st.error(f"Monomer evaluation error: {exc}")
        else:
            st.info(
                "Multimer / PPI Complex evaluation (`evaluation_scope = 'multimer_complex'`, "
                "`ppi_interfaces_evaluated = True`): auto-detects protein chains & metal HETATMs, "
                "computes 5.0 Å PPI interface geometry + canonical COMAVI Tiers 1–4 (+1.5 interface bonus), "
                "and runs 3-axis energetics (monomer folding, complex folding, PPI binding)."
            )
            mc1, mc2 = st.columns(2)
            with mc1:
                mm_upload = st.file_uploader(
                    "Upload multi-chain complex (.cif / .pdb)",
                    type=["cif", "mmcif", "pdb"],
                    key="comavi_mm_upload",
                )
                mm_local_path = st.text_input(
                    "Or enter local complex path (.cif / .pdb)",
                    value="",
                    key="comavi_mm_local_path",
                )
                mm_resolved_path: Path | None = None
                if mm_upload is not None:
                    mm_suffix = Path(mm_upload.name).suffix or ".cif"
                    with tempfile.NamedTemporaryFile(delete=False, suffix=mm_suffix) as tf:
                        tf.write(mm_upload.getvalue())
                        mm_resolved_path = Path(tf.name)
                elif mm_local_path.strip():
                    cand = Path(mm_local_path.strip()).expanduser()
                    if cand.is_file():
                        mm_resolved_path = cand
                    else:
                        st.error(f"Local complex file not found: {cand}")

                mm_inspection = None
                if mm_resolved_path is not None:
                    try:
                        mm_inspection = inspect_complex_structure(mm_resolved_path)
                        st.markdown("**Detected Chains & Metal Ions**")
                        chain_cols = [
                            "chain_id",
                            "polymer_type",
                            "residue_count",
                            "resseq_range",
                            "mean_plddt",
                        ]
                        chain_df = pd.DataFrame([c.to_dict() for c in mm_inspection.chains])
                        st.dataframe(
                            chain_df[[c for c in chain_cols if c in chain_df.columns]],
                            hide_index=True,
                            use_container_width=True,
                        )
                        if mm_inspection.metal_ions:
                            metals_lbl = ", ".join(
                                f"{m.element} ({m.chain_id}:{m.resseq})"
                                for m in mm_inspection.metal_ions[:12]
                            )
                            extra_m = (
                                f" (+{len(mm_inspection.metal_ions) - 12} more)"
                                if len(mm_inspection.metal_ions) > 12
                                else ""
                            )
                            st.caption(f"HETATM metal ions ({len(mm_inspection.metal_ions)}): {metals_lbl}{extra_m}")
                        for w_msg in mm_inspection.warnings:
                            st.warning(w_msg)
                    except Exception as exc:
                        st.error(f"Complex inspection error: {exc}")

            with mc2:
                prot_options = list(mm_inspection.protein_chains) if mm_inspection else ["A", "B"]
                mm_target_chain = st.selectbox(
                    "Target chain (mutated protein)",
                    options=prot_options,
                    index=0,
                    key="comavi_mm_target",
                )
                partner_pool = [c for c in prot_options if c != mm_target_chain]
                mm_partner_chains = st.multiselect(
                    "Partner chain(s) for PPI interface",
                    options=partner_pool,
                    default=partner_pool,
                    key="comavi_mm_partners",
                )
                mm_gene = st.text_input("Gene symbol", value="ZIC3", key="comavi_mm_gene")
                mm_system = st.text_input(
                    "System name (optional; defaults to file_target_vs_partners)",
                    value="",
                    key="comavi_mm_system",
                )
                mm_uniprot = st.text_input(
                    "UniProt accession (optional; for Phase 1 motif/metal lookup)",
                    value="",
                    key="comavi_mm_uniprot",
                )
                mm_variants = st.text_area(
                    "Missense variants (comma or newline separated)",
                    value="K405E, S402P, C253S",
                    height=90,
                    key="comavi_mm_variants",
                )
                mm_backend = st.selectbox(
                    "Energy backend",
                    options=["geometry_only", "stab_ddg", "foldx51"],
                    format_func=lambda x: {
                        "geometry_only": "geometry_only (instant 3D interface & Tier 1-4 triage)",
                        "stab_ddg": "stab_ddg (validated open alternative; MIT, 3-axis uniform 2x)",
                        "foldx51": "foldx51 (validated canonical; requires local binary)",
                    }[x],
                    key="comavi_mm_backend",
                )
                mm_sidecar_py = ""
                mm_foldx_path = ""
                mm_holo_zn = False
                if mm_backend == "stab_ddg":
                    mm_detected_py = detect_sidecar_open_ddg_python() or ""
                    st.info(
                        "MIT 3-axis open backend (`ThermoMPNN` monomer + `StaB-ddG` complex fold & PPI binding; "
                        "ADR 0023 uniform 2x scale `k = 0.50`, `isds_v1_eligible = False`)."
                    )
                    mm_sidecar_py = st.text_input(
                        "Sidecar Python binary (`COMAVI_OPEN_DDG_PYTHON` or `../venv-open-ddg/bin/python`)",
                        value=mm_detected_py,
                        key="comavi_mm_sidecar",
                    )
                elif mm_backend == "foldx51":
                    mm_foldx_path = st.text_input("Local FoldX 5.1 binary path", value="", key="comavi_mm_foldx")
                    mm_holo_zn = st.checkbox(
                        "Enable holo-Zn cofactor mode (`holo_zn`, ADR 0022 Z2-Scoped)",
                        value=False,
                        key="comavi_mm_holo_zn",
                    )
                    if mm_holo_zn:
                        st.warning(HOLO_ZN_ADR0022_ADVISORY)
                mm_offline = st.checkbox("Offline mode (cache / local files only)", value=False, key="comavi_mm_offline")

            if st.button("Run Multimer / PPI Evaluation", type="primary", key="comavi_mm_run_btn"):
                if mm_resolved_path is None:
                    st.error("Upload a complex (.cif / .pdb) or provide a valid local file path first.")
                else:
                    try:
                        mm_res = run_multimer_triage_for_ui(
                            structure_path=mm_resolved_path,
                            target_chain=mm_target_chain,
                            partner_chains=mm_partner_chains,
                            variants_text=mm_variants,
                            gene_name=mm_gene,
                            system_name=mm_system.strip() or None,
                            uniprot_id=mm_uniprot.strip() or None,
                            backend_name=mm_backend,
                            open_ddg_python=mm_sidecar_py.strip() or None,
                            foldx_binary=mm_foldx_path.strip() or None,
                            holo_zn=mm_holo_zn,
                            offline=mm_offline,
                        )
                        st.session_state["comavi_last_qc_rows"] = mm_res["qc_inspector_rows"]
                        st.session_state["comavi_last_structure"] = {
                            "structure_text": mm_res["structure_text"],
                            "fmt": mm_res["structure_fmt"],
                            "chain_id": mm_res["target_chain"],
                            "partner_chains": mm_res["partner_chains"],
                            "interface_residues": mm_res["interface_residues_by_chain"],
                            "highlight_residues": mm_res["highlight_residues"],
                            "default_color_by": "chain",
                        }
                        st.success(
                            f"Completed [{mm_res['backend_name']}] | scope=`{mm_res['evaluation_scope']}` "
                            f"| ppi_interfaces_evaluated=`{mm_res['ppi_interfaces_evaluated']}` "
                            f"| isds_v1_eligible=`{mm_res['isds_v1_eligible']}`"
                        )
                        k1, k2, k3, k4 = st.columns(4)
                        k1.metric("Variants", mm_res["kpi"]["n_variants"])
                        k2.metric("PPI Interface Hits", mm_res["kpi"]["n_interface"])
                        k3.metric("Tier 1–2", mm_res["kpi"]["n_tier12"])
                        k4.metric("Metal-Coordinating", mm_res["kpi"]["n_metal"])
                        for adv in mm_res["advisories"]:
                            st.warning(adv)
                        st.dataframe(mm_res["preview_df"], hide_index=True, use_container_width=True)
                        st.download_button(
                            "Download Multimer CSV (Tab 2 summarize compatible)",
                            data=mm_res["csv_text"],
                            file_name=f"comavi_multimer_{mm_res['system']}.csv",
                            mime="text/csv",
                        )
                    except Exception as exc:
                        st.error(f"Multimer evaluation error: {exc}")

        last_struct = st.session_state.get("comavi_last_structure")
        if last_struct:
            st.markdown("#### Interactive 3D Structure Viewer (3Dmol.js)")
            default_mode = last_struct.get("default_color_by", "plddt")
            color_opts = ["chain", "plddt"] if default_mode == "chain" else ["plddt", "chain"]
            color_choice_t1 = st.radio(
                "Color cartoon by",
                options=color_opts,
                format_func=lambda m: "pLDDT (AlphaFold confidence)" if m == "plddt" else "Chain",
                horizontal=True,
                key="comavi_3dmol_color_tab1",
            )
            viewer_html = build_3dmol_html(
                last_struct["structure_text"],
                fmt=last_struct["fmt"],
                chain_id=last_struct["chain_id"],
                highlight_residues=last_struct["highlight_residues"],
                interface_residues=last_struct.get("interface_residues"),
                partner_chains=last_struct.get("partner_chains"),
                color_by=color_choice_t1,
                width=760,
                height=460,
            )
            components.html(viewer_html, height=530, scrolling=False)

    with tab2:
        st.subheader("Multi-System Summary (`comavi summarize`)")
        uploaded_csv = st.file_uploader(
            "Upload COMAVI variant × system results CSV",
            type=["csv"],
            key="summarize_csv_upload",
        )
        qc_strict = st.checkbox(
            "Strict QC gating (exclude WT-clashed binding & failed |ΔΔG| < 1.96 × SD replicate CIs)",
            value=True,
        )
        allow_mixed = st.checkbox(
            "Override: allow mixed backends (suppresses ISDS-v1)",
            value=False,
        )
        if uploaded_csv is not None:
            try:
                raw_df = pd.read_csv(io.BytesIO(uploaded_csv.getvalue()))
                summary = summarize_uploaded_results_for_ui(
                    raw_df,
                    qc_strict=qc_strict,
                    allow_mixed_backends=allow_mixed,
                )
                st.session_state["comavi_last_qc_rows"] = summary["qc_inspector_rows"]

                if summary["isds_v1_eligible"]:
                    st.info(
                        f"Detected backend: `{summary['energy_backend']}` | "
                        "`isds_v1_eligible = True` (canonical ISDS-v1 enabled; `isds_v2_eligible = False`)"
                    )
                elif summary.get("isds_v2_eligible"):
                    st.info(
                        f"Detected backend: `{summary['energy_backend']}` | "
                        "`isds_v2_eligible = True` (ADR 0024 open-backend ISDS-v2 enabled; "
                        "`clean_max_isds_v1` masked to NaN)"
                    )
                else:
                    st.warning(
                        f"Detected backend: `{summary['energy_backend']}` | "
                        "`isds_v1_eligible = False`, `isds_v2_eligible = False` "
                        "(eligibility firewall active: `clean_max_isds_v1` and `clean_max_isds_v2` masked to NaN)"
                    )

                m1, m2, m3, m4 = st.columns(4)
                m1.metric("Input rows", summary["n_input_rows"])
                m2.metric("Collapsed variants", summary["n_variants"])
                m3.metric("QC-flagged variants", summary["n_qc_flagged"])
                m4.metric("Metal-coordinating", summary["metal_metric_display"])

                filt_df = summary["collapsed_df"].copy()
                f1, f2, f3 = st.columns([2, 2, 1])
                all_genes = sorted(str(g) for g in filt_df["gene"].dropna().unique()) if "gene" in filt_df.columns else []
                sel_genes = f1.multiselect("Filter by Gene", options=all_genes, default=[])
                all_tiers = sorted(str(t) for t in filt_df["best_tier"].dropna().unique()) if "best_tier" in filt_df.columns else []
                sel_tiers = f2.multiselect("Filter by Best Tier", options=all_tiers, default=[])
                qc_only = f3.checkbox("QC-flagged only", value=False)

                if sel_genes and "gene" in filt_df.columns:
                    filt_df = filt_df[filt_df["gene"].astype(str).isin(sel_genes)]
                if sel_tiers and "best_tier" in filt_df.columns:
                    filt_df = filt_df[filt_df["best_tier"].astype(str).isin(sel_tiers)]
                if qc_only and "qc_flags" in filt_df.columns:
                    filt_df = filt_df[filt_df["qc_flags"].fillna("").astype(str).str.strip() != ""]

                st.dataframe(filt_df, hide_index=True, use_container_width=True)

                dl1, dl2 = st.columns(2)
                dl1.download_button(
                    "Download Collapsed CSV",
                    data=summary["csv_text"],
                    file_name="comavi_collapsed_summary.csv",
                    mime="text/csv",
                )
                dl2.download_button(
                    "Download Markdown Table",
                    data=summary["markdown_text"],
                    file_name="comavi_collapsed_summary.md",
                    mime="text/markdown",
                )
            except MixedBackendError as exc:
                st.error(
                    f"Mixed backend / calibration / cofactor collision blocked: {exc}"
                )
            except Exception as exc:
                st.error(f"Failed to collapse uploaded CSV: {exc}")

    with tab3:
        st.subheader("QC & Metal / IDR Feature Inspector")
        qc_rows = st.session_state.get("comavi_last_qc_rows", [])
        if not qc_rows:
            st.info(
                "Run Tab 1 (Quick Monomer Triage) or upload a results CSV in Tab 2 to inspect "
                "per-variant QC gates (pass/warn/fail), metal coordination, and pLDDT < 50 UniProt motifs."
            )
        else:
            st.dataframe(pd.DataFrame(qc_rows), use_container_width=True)

        tab3_struct = st.session_state.get("comavi_last_structure")
        if tab3_struct:
            st.markdown("#### 3D Structural Context (Mutated & Metal-Coordinating Sites)")
            color_choice_t3 = st.radio(
                "Color cartoon by",
                options=["plddt", "chain"],
                format_func=lambda m: "pLDDT (AlphaFold confidence)" if m == "plddt" else "Chain",
                horizontal=True,
                key="comavi_3dmol_color_tab3",
            )
            viewer_html_t3 = build_3dmol_html(
                tab3_struct["structure_text"],
                fmt=tab3_struct["fmt"],
                chain_id=tab3_struct["chain_id"],
                highlight_residues=tab3_struct["highlight_residues"],
                interface_residues=tab3_struct.get("interface_residues"),
                partner_chains=tab3_struct.get("partner_chains"),
                color_by=color_choice_t3,
                width=760,
                height=460,
            )
            components.html(viewer_html_t3, height=530, scrolling=False)

    with tab4:
        st.subheader("Backend Registry & Validation Status")
        st.caption(
            "Live output of `comavi.backends.list_backends()` — license and scientific validation "
            "status are disclosed transparently for every registered backend."
        )
        st.dataframe(
            pd.DataFrame(build_backend_registry_table()),
            hide_index=True,
            use_container_width=True,
            column_config={
                "backend": st.column_config.TextColumn("Backend", width="small"),
                "license_type": st.column_config.TextColumn("License", width="small"),
                "validation_status": st.column_config.TextColumn("Validation Status", width="medium"),
                "supports_monomer": st.column_config.CheckboxColumn("Monomer", width="small"),
                "supports_ppi_binding": st.column_config.CheckboxColumn("PPI Binding", width="small"),
                "usage_guidance": st.column_config.TextColumn("Usage Guidance", width="large"),
            },
        )


if __name__ == "__main__":
    render_app()
