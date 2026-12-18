"""COMAVI web workbench (Hugging Face Spaces, Gradio + ZeroGPU).

ZeroGPU startup contract:
  - `import spaces` MUST execute at the very top before any `torch` or CUDA-touching import.
  - Never invoke `torch.cuda.*` at module import time.
  - Only the MIT ML energy run (ThermoMPNN + StaB-ddG) is decorated with `@spaces.GPU(...)`;
    the structural-context check runs strictly on CPU (0 seconds of GPU quota).
  - All pure-Python helpers are importable without `gradio` or `spaces` installed so offline CI
    can test every workflow cleanly.

User-facing text uses plain scientific English that matches the manuscript. Technical provenance
(engine keys, calibration mode, energy cutoff, pinned model commits) stays in the exported CSV.
"""

from __future__ import annotations

try:
    import spaces  # type: ignore[import-not-found]
except ImportError:  # pragma: no cover - local CPU/offline fallback when `spaces` is absent

    class _SpacesFallback:
        @staticmethod
        def GPU(fn=None, *, duration: int = 60, **_kwargs):
            def _decorator(func):
                return func

            return _decorator(fn) if callable(fn) else _decorator

    spaces = _SpacesFallback()  # type: ignore[assignment]

import html
import importlib.util
import io
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd

# Support running `python deploy/spaces_gradio/app.py` directly from a git checkout.
if importlib.util.find_spec("comavi") is None:
    _repo_src = Path(__file__).resolve().parents[2] / "src"
    if _repo_src.is_dir() and str(_repo_src) not in sys.path:
        sys.path.insert(0, str(_repo_src))

from comavi.backends import list_backends
from comavi.backends.stab_ddg import (
    STABDDG_COMMIT,
    STABDDG_REPO_URL,
    THERMOMPNN_COMMIT,
    THERMOMPNN_REPO_URL,
    resolve_models_dir,
    verify_pinned_checkpoints,
)
from comavi.multimer import DEFAULT_ENERGY_CUTOFF_KCAL, inspect_complex_structure, validate_energy_cutoff
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui.app import (
    _dataframe_to_markdown_report,
    build_backend_registry_table,
    build_qc_and_feature_inspector_rows,
    combine_summary_frames,
    format_tab1_preview_dataframe,
    run_monomer_triage_for_ui,
    run_multimer_triage_for_ui,
)
from comavi.ui.demos import load_demo_preset
from comavi.ui.viewer3d import build_3dmol_html
from comavi.version import ENGINE_VERSION

# ---------------------------------------------------------------------------
# User-facing text (plain scientific English, matching the manuscript)
# ---------------------------------------------------------------------------
APP_TITLE = "COMAVI — Structural Variant Workbench"
MODE_MONOMER = "Single protein chain"
MODE_MULTIMER = "Protein complex (two or more chains)"

BTN_DEMO_P53 = "Load example: p53 DNA-binding domain (2OCJ, single chain with Zn²⁺)"
BTN_DEMO_1BRS = "Load example: Barnase–Barstar (1BRS, two-chain complex)"
BTN_CONTEXT = "Check structural context & metal sites (instant, CPU)"
BTN_ENERGY = "Predict stability & binding energies (MIT ML models, GPU)"

AXIS_ISOLATED = "Isolated-subunit stability"
AXIS_ASSEMBLED = "Assembled-complex stability"
AXIS_BINDING = "Partner binding"

# Energy-cutoff slider: any 0.5 kcal/mol step from 1.0 to 3.5, default 2.5 (the benchmark reference).
CUTOFF_MIN_KCAL, CUTOFF_MAX_KCAL, CUTOFF_STEP_KCAL = 1.0, 3.5, 0.5
CUTOFF_DEFAULT_KCAL = float(DEFAULT_ENERGY_CUTOFF_KCAL)
CUTOFF_MODES: tuple[tuple[float, str], ...] = (
    (1.0, "Exploratory"),
    (1.5, "Moderate"),
    (2.0, "Moderate"),
    (2.5, "Balanced (default)"),
    (3.0, "High confidence"),
    (3.5, "Stringent"),
)
CUTOFF_LABEL = "Energy cutoff (kcal/mol)"
CUTOFF_INFO = (
    "1.0 Exploratory · 1.5–2.0 Moderate · 2.5 Balanced (default) · 3.0 High confidence · 3.5 Stringent. "
    "Applies to mechanism calls only; priority scores are cutoff-free."
)
CUTOFF_HELP = (
    "The energy cutoff sets how large a predicted change in stability or binding (|ΔΔG|) must be before "
    "it is called a disruption; priority scores do not depend on it."
)
PRIORITY_HELP = (
    "**Priority score (0–1, ISDS-v2):** Ranks overall likelihood of structural disruption; "
    "not a pathogenicity probability."
)
METAL_HELP = (
    "**Metal-binding site warning:** This residue coordinates a bound metal ion (e.g., Zn²⁺). "
    "Machine-learning models omit metal atoms and may underestimate disruption here."
)

SOURCE_SESSION = "Runs from this session"
SOURCE_UPLOAD = "Upload result CSV files"
INSPECT_LATEST_RUN = "Latest analysis"
INSPECT_LATEST_SUMMARY = "Latest combined summary"

ENGINE_LABELS = {
    "geometry_only": "Structural context only (no energies)",
    "stab_ddg": "MIT ML models (ThermoMPNN + StaB-ddG)",
    "foldx51": "FoldX 5.1",
    "legacy_unspecified": "Unspecified engine",
}
SCOPE_LABELS = {"monomer_only": "single chain", "multimer_complex": "protein complex"}

CALL_LABELS = {
    "fold_and_ppi_destabilization": "Destabilizes fold and partner binding",
    "monomer_silent_ppi_disruption": "Disrupts partner binding (fold intact)",
    "folding_destabilization": "Destabilizes fold",
    "ppi_stabilization": "Strengthens partner binding",
    "folding_stabilization": "Stabilizes fold",
    "interface_variant_ddg_neutral": "Interface site; below cutoff",
    "no_structural_effect_detected": "Below cutoff",
    "geometry_triage_only": "Energies not predicted",
    "geometry_triage_low_confidence": "Low-confidence region; energies not predicted",
    "structure_low_confidence_or_blocked": "Low-confidence region or failed check",
}

# On-screen column names. Only these columns are displayed; the CSV keeps every technical column.
DISPLAY_COLUMNS: dict[str, str] = {
    "variant_id": "Variant",
    "plddt": "Model confidence (pLDDT)",
    "is_interface": "At partner interface",
    "inter_contacts": "Partner contacts",
    "min_partner_dist_A": "Distance to partner (Å)",
    "comavi_tier": "Structural context tier",
    "burial": "Burial",
    "ddg_monomer": f"{AXIS_ISOLATED} ΔΔG (kcal/mol)",
    "ddg_complex_folding": f"{AXIS_ASSEMBLED} ΔΔG (kcal/mol)",
    "ddg_binding": f"{AXIS_BINDING} ΔΔG (kcal/mol)",
    "mechanism_call": "Disruption call",
    "isds_v2": "Priority score (0–1, ISDS-v2)",
    "metal_coordinating": "Metal-binding site",
    "idr_functional_motifs": "Disordered-region motifs",
}
QC_DISPLAY_COLUMNS: dict[str, str] = {
    "gene": "Gene",
    "variant": "Variant",
    "overall_qc": "Overall quality",
    "construct_wt_gate": "Sequence matches structure",
    "bfactor_plddt_gate": "Model confidence check",
    "replicate_ci_gate": "Replicate agreement",
    "plddt": "Model confidence (pLDDT)",
    "metal_coordinating": "Metal-binding site",
    "disordered_idr_motif_flag": "Motif in disordered region",
    "idr_functional_motifs": "Disordered-region motifs",
    "isds_v2": "Priority score (0–1, ISDS-v2)",
    "isds_v2_metal_caveat": "Metal-site caveat on priority score",
    "advisories": "Notes",
}

# Internal terms that must never reach the screen (checked by tests/v9/test_spaces_gradio.py).
JARGON_TERMS: tuple[str, ...] = (
    "ADR 00", "ADR-00", "ADR00", "Phase 1", "uniform_2x_adr0023", "O3-Scoped", "I3-Scoped", "Z2-Scoped",
    "epistemic firewall", "Epistemic Firewall", "MixedBackendError", "geometry_only", "stab_ddg", "foldx51",
    "ZeroGPU", "Tab 1", "Tab 2", "comavi summarize", "qc_strict", "metal_coordinating",
)

_PLAIN_SUBS: tuple[tuple[str, str], ...] = (
    (r"\s*\((?:[^()]*?\b(?:ADR[ -]?\d{4}|[OIZ]\d-Scoped)\b[^()]*?)\)", ""),
    (r"\bADR[ -]?\d{4}\b(?:\s*[,;:]\s*)?", ""),
    (r"\b[OIZ]\d-Scoped\b", ""),
    (r"`?uniform_2x_adr0023`?", "uniform 2× calibration"),
    (r"\bPhase 1\s+", ""),
    (r"`?metal_coordinating`?(?: flag)?", "metal-binding flag"),
    (r"`?geometry_only`?", ENGINE_LABELS["geometry_only"]),
    (r"`?stab_ddg`?", ENGINE_LABELS["stab_ddg"]),
    (r"`?foldx51`?", ENGINE_LABELS["foldx51"]),
    (r"[Ee]pistemic firewall", "separation of the two priority scores"),
    (r"\s{2,}", " "),
    (r"\s+([.,;:])", r"\1"),
)


def plain_text(text: Any) -> str:
    """Strip internal decision-record ids and engine keys from a dynamic message for display."""

    out = str(text or "")
    for pat, repl in _PLAIN_SUBS:
        out = re.sub(pat, repl, out)
    return out.strip()


def cutoff_mode_name(cutoff_kcal: float) -> str:
    """Plain-language operating mode for a slider value (e.g. 2.5 -> 'Balanced (default)')."""

    for value, name in CUTOFF_MODES:
        if abs(float(cutoff_kcal) - value) < 1e-9:
            return name
    return "Custom"


def cutoff_from_label(label: str | float | None) -> float:
    """Return the slider value (or a numeric string such as '2.0 kcal/mol') as a validated cutoff in kcal/mol."""

    if label is None or (isinstance(label, str) and not label.strip()):
        return DEFAULT_ENERGY_CUTOFF_KCAL
    if isinstance(label, str):
        match = re.match(r"\s*([0-9]*\.?[0-9]+)", label)
        if not match:
            raise ValueError(f"Unrecognized energy cutoff: {label!r}")
        label = match.group(1)
    return validate_energy_cutoff(label)


def stability_call(ddg: Any, cutoff: float) -> str:
    """Single-chain call from the isolated-subunit ΔΔG, using the same rule as complex mode."""

    try:
        val = float(ddg)
    except (TypeError, ValueError):
        return "Energies not predicted"
    if not math.isfinite(val):
        return "Energies not predicted"
    if val >= cutoff:
        return "Destabilizes fold"
    if val <= -cutoff:
        return "Stabilizes fold"
    return "Below cutoff"


def to_display_table(preview_df: pd.DataFrame, *, cutoff: float | None = None) -> pd.DataFrame:
    """Rename and filter a results preview for the screen; values for calls become plain phrases."""

    if preview_df is None or len(preview_df) == 0:
        return pd.DataFrame()
    df = preview_df.copy()
    if "mechanism_call" not in df.columns and cutoff is not None and "ddg_monomer" in df.columns:
        if pd.to_numeric(df["ddg_monomer"], errors="coerce").notna().any():
            df["mechanism_call"] = [stability_call(v, cutoff) for v in df["ddg_monomer"]]
    if "mechanism_call" in df.columns:
        df["mechanism_call"] = [CALL_LABELS.get(str(v), str(v)) for v in df["mechanism_call"]]
    if "metal_coordinating" in df.columns:
        df["metal_coordinating"] = ["⚠ yes" if bool(v) else "" for v in df["metal_coordinating"]]
    if "idr_functional_motifs" in df.columns:
        df["idr_functional_motifs"] = [
            "; ".join(str(m.get("description") or m.get("type")) if isinstance(m, dict) else str(m) for m in v)
            if isinstance(v, (list, tuple))
            else ("" if v is None or (isinstance(v, float) and math.isnan(v)) else str(v))
            for v in df["idr_functional_motifs"]
        ]
    if "burial" in df.columns:
        df["burial"] = [str(v).replace("_", " ") if isinstance(v, str) else v for v in df["burial"]]
    keep = [c for c in DISPLAY_COLUMNS if c in df.columns and df[c].notna().any()]
    return df[keep].rename(columns=DISPLAY_COLUMNS)


SUMMARY_DISPLAY_COLUMNS: dict[str, str] = {
    "gene": "Gene",
    "variant": "Variant",
    "n_systems_evaluated": "Structures analyzed",
    "best_tier": "Best structural context tier",
    "best_plddt": "Best model confidence (pLDDT)",
    "clean_max_isds_v1": "Priority score (0–1, ISDS-v1)",
    "clean_max_isds_v2": "Priority score (0–1, ISDS-v2)",
    "dominant_axis": "Largest energy change",
    "dominant_ddg": "Largest ΔΔG (kcal/mol)",
    "dominant_system": "In structure",
    "metal_coordinating": "Metal-binding site",
    "idr_functional_motifs": "Disordered-region motifs",
}
_AXIS_DISPLAY = {
    "monomer": AXIS_ISOLATED, "monomer_folding": AXIS_ISOLATED,
    "complex_context": AXIS_ASSEMBLED, "fold_complex": AXIS_ASSEMBLED, "complex_folding": AXIS_ASSEMBLED,
    "binding": AXIS_BINDING, "protein_protein_binding": AXIS_BINDING, "none": "",
}


def to_summary_display_table(collapsed: pd.DataFrame) -> pd.DataFrame:
    """Screen version of the one-row-per-variant table (the CSV download keeps every column)."""

    if collapsed is None or len(collapsed) == 0:
        return pd.DataFrame()
    df = collapsed.copy()
    if "dominant_axis" in df.columns:
        df["dominant_axis"] = [
            _AXIS_DISPLAY.get(str(v).split(":")[0], "" if v is None or str(v) in ("nan", "None") else str(v))
            for v in df["dominant_axis"]
        ]
    if "metal_coordinating" in df.columns:
        df["metal_coordinating"] = ["⚠ yes" if bool(v) and str(v) != "nan" else "" for v in df["metal_coordinating"]]
    keep = [c for c in SUMMARY_DISPLAY_COLUMNS if c in df.columns and df[c].notna().any()]
    return df[keep].rename(columns=SUMMARY_DISPLAY_COLUMNS)


def to_qc_display_table(rows: list[dict[str, Any]] | pd.DataFrame | None) -> pd.DataFrame:
    df = pd.DataFrame(rows) if not isinstance(rows, pd.DataFrame) else rows.copy()
    if df.empty:
        return df
    if "advisories" in df.columns:
        df["advisories"] = [plain_text(v) for v in df["advisories"]]
    if "metal_coordinating" in df.columns:
        df["metal_coordinating"] = ["⚠ yes" if bool(v) else "" for v in df["metal_coordinating"]]
    keep = [c for c in QC_DISPLAY_COLUMNS if c in df.columns]
    return df[keep].rename(columns=QC_DISPLAY_COLUMNS)


# ---------------------------------------------------------------------------
# Pinned MIT ML models
# ---------------------------------------------------------------------------
REQUIRED_CHECKPOINT_RELPATHS: tuple[str, ...] = (
    "ThermoMPNN/models/thermoMPNN_default.pt",
    "ThermoMPNN/vanilla_model_weights/v_48_020.pt",
    "StaB-ddG/model_ckpts/stability_finetuned.pt",
    "StaB-ddG/model_ckpts/stabddg.pt",
)
_PINNED_REPOS = (
    ("ThermoMPNN", THERMOMPNN_REPO_URL, THERMOMPNN_COMMIT),
    ("StaB-ddG", STABDDG_REPO_URL, STABDDG_COMMIT),
)
MODEL_PROVENANCE = f"ThermoMPNN@{THERMOMPNN_COMMIT[:7]};StaB-ddG@{STABDDG_COMMIT[:7]}"
_MODELS_READY: set[str] = set()


def _missing_checkpoints(models_dir: Path) -> list[str]:
    return [rel for rel in REQUIRED_CHECKPOINT_RELPATHS if not (models_dir / rel).is_file()]


def _checkout_pinned(url: str, commit: str, dest: Path) -> None:
    """Fetch exactly one pinned commit (shallow) into ``dest``."""

    if dest.exists():
        shutil.rmtree(dest, ignore_errors=True)
    dest.mkdir(parents=True)
    for cmd in (
        ["git", "init", "-q"],
        ["git", "remote", "add", "origin", url],
        ["git", "fetch", "-q", "--depth", "1", "origin", commit],
        ["git", "checkout", "-q", "FETCH_HEAD"],
    ):
        subprocess.run(cmd, cwd=dest, check=True)


def _head_commit(repo_dir: Path) -> str | None:
    proc = subprocess.run(
        ["git", "-C", str(repo_dir), "rev-parse", "HEAD"], capture_output=True, text=True, check=False
    )
    return proc.stdout.strip() if proc.returncode == 0 else None


def ensure_open_models(models_dir: str | Path | None = None) -> Path:
    """Check out the pinned ThermoMPNN / StaB-ddG commits once, verify checkpoint SHA-256s, enable dispatch."""

    resolved = resolve_models_dir(models_dir)
    if str(resolved) not in _MODELS_READY:
        resolved.mkdir(parents=True, exist_ok=True)
        for name, url, commit in _PINNED_REPOS:
            repo_dir = resolved / name
            files_missing = any(
                not (resolved / rel).is_file() for rel in REQUIRED_CHECKPOINT_RELPATHS if rel.startswith(f"{name}/")
            )
            if files_missing or _head_commit(repo_dir) != commit:
                _checkout_pinned(url, commit, repo_dir)

        missing = _missing_checkpoints(resolved)
        if missing:
            raise FileNotFoundError(f"Required MIT checkpoints missing under {resolved}: {', '.join(missing)}")
        bad = {rel: st for rel, st in verify_pinned_checkpoints(resolved).items() if st != "ok"}
        if bad:
            raise RuntimeError(f"MIT checkpoints do not match their pinned SHA-256: {bad}")
        _MODELS_READY.add(str(resolved))

    os.environ["COMAVI_MODELS_DIR"] = str(resolved)
    os.environ["COMAVI_OPEN_DDG_IN_PROCESS"] = "1"
    os.environ["COMAVI_SPACES_MODE"] = "1"
    return resolved


# ---------------------------------------------------------------------------
# 3D viewer and structure inspection
# ---------------------------------------------------------------------------
def wrap_3dmol_iframe(html_doc: str, *, height: int = 520) -> str:
    """Wrap self-contained 3Dmol.js HTML inside a responsive iframe srcdoc for Gradio."""

    if not html_doc or not str(html_doc).strip():
        return (
            "<div style='padding:14px;border:1px solid #d0d7de;border-radius:10px;color:#57606a;'>"
            "Run an analysis to show the interactive 3D structure."
            "</div>"
        )
    escaped = html.escape(str(html_doc), quote=True)
    return (
        f'<iframe srcdoc="{escaped}" '
        f'style="width:100%;height:{int(height)}px;border:1px solid #d0d7de;border-radius:10px;background:#ffffff;" '
        'sandbox="allow-scripts allow-same-origin" loading="lazy"></iframe>'
    )


PLDDT_CRYSTAL_NOTE = (
    "pLDDT coloring applies only to AlphaFold models; experimental crystal structures store crystallographic "
    "B-factors in that column, so Chain coloring is shown."
)


def run_supports_plddt_coloring(run_result: dict[str, Any] | None) -> bool:
    """True only for AlphaFold models with at least one pLDDT value.

    Experimental structures (``is_alphafold`` False, or every per-variant pLDDT null, as for the bundled
    1BRS and 2OCJ crystal examples) keep crystallographic B-factors in the pLDDT column, which must never be
    drawn on the pLDDT confidence scale.
    """

    if not run_result or run_result.get("is_alphafold") is False:
        return False
    records = run_result.get("records") or []
    return any(r.get("plddt", r.get("best_plddt")) is not None for r in records)


def resolve_viewer_color(run_result: dict[str, Any] | None, color_choice: str | None) -> tuple[str, str | None]:
    """Map the requested viewer coloring to the one actually drawn: ('plddt' | 'chain', note or None)."""

    wants_plddt = str(color_choice or "").strip().lower() == "plddt"
    if wants_plddt and not run_supports_plddt_coloring(run_result):
        return "chain", PLDDT_CRYSTAL_NOTE
    return ("plddt" if wants_plddt else "chain"), None


def default_viewer_color_mode(run_result: dict[str, Any]) -> str:
    """Default to 'Chain' for crystal structures (no pLDDT) or complexes; 'pLDDT' for AlphaFold monomers."""

    if str(run_result.get("evaluation_scope", "")) == "multimer_complex":
        return "Chain"
    return "pLDDT" if run_supports_plddt_coloring(run_result) else "Chain"


def render_run_3dmol_iframe(
    run_result: dict[str, Any] | None,
    *,
    color_choice: str = "Chain",
    height: int = 520,
) -> str:
    """Build and iframe-wrap the 3Dmol.js viewer for a completed run payload.

    A pLDDT request on a structure without pLDDT (experimental crystal structures) falls back to Chain
    coloring, with a one-line note above the viewer.
    """

    if not run_result or not run_result.get("structure_text"):
        return wrap_3dmol_iframe("", height=height)

    color_by, note = resolve_viewer_color(run_result, color_choice)
    chain_id = str(run_result.get("target_chain") or run_result.get("chain_id") or "A")
    html_doc = build_3dmol_html(
        run_result["structure_text"],
        fmt=str(run_result.get("structure_fmt", "cif")),
        chain_id=chain_id,
        highlight_residues=run_result.get("highlight_residues") or [],
        interface_residues=run_result.get("interface_residues_by_chain"),
        color_by=color_by,
        height=max(360, int(height) - 24),
    )
    frame = wrap_3dmol_iframe(html_doc, height=height)
    if note:
        frame = f'<p class="comavi-viewer-note" style="margin:0 0 6px;font-size:0.9em;color:#57606a;">{html.escape(note)}</p>' + frame
    return frame


def inspect_structure_for_gradio(structure_path: str | Path | None) -> dict[str, Any]:
    """Inspect a local .cif/.pdb file and return chain table, metal summary, and chain choices."""

    empty_cols = ["Chain", "Type", "Residues", "Numbering", "Mean pLDDT"]
    if not structure_path:
        return {
            "chains_df": pd.DataFrame(columns=empty_cols),
            "protein_chains": [],
            "default_target": "A",
            "default_partners": [],
            "summary_md": "_Upload a `.cif` or `.pdb` file, or load an example, to list its chains and metal ions._",
        }

    path = Path(structure_path)
    insp = inspect_complex_structure(path)
    chain_rows = [
        {
            "Chain": c.chain_id,
            "Type": c.polymer_type,
            "Residues": c.residue_count,
            "Numbering": f"{c.resseq_min}..{c.resseq_max}" if c.resseq_min is not None else "n/a",
            "Mean pLDDT": round(c.mean_plddt, 1) if c.mean_plddt is not None else None,
        }
        for c in insp.chains
    ]
    protein_chains = list(insp.protein_chains)
    default_target = protein_chains[0] if protein_chains else "A"
    default_partners = protein_chains[1:] if len(protein_chains) > 1 else []

    metal_desc = (
        ", ".join(f"{m.resname} ({m.chain_id}:{m.resseq})" for m in insp.metal_ions)
        if insp.metal_ions
        else "none detected"
    )
    na_note = (
        f" · **DNA/RNA chains (not scored as protein partners):** {', '.join(insp.nucleic_acid_chains)}"
        if insp.nucleic_acid_chains
        else ""
    )
    summary_md = (
        f"**Structure:** `{path.name}` · **Protein chains:** {', '.join(protein_chains) or 'none'} "
        f"· **Bound metal ions:** {metal_desc}{na_note}"
    )
    return {
        "chains_df": pd.DataFrame(chain_rows, columns=empty_cols),
        "protein_chains": protein_chains,
        "default_target": default_target,
        "default_partners": default_partners,
        "summary_md": summary_md,
    }


def on_structure_upload_for_gradio(file_path: str | Path | None) -> dict[str, Any]:
    """Inspect an uploaded structure and compute updated mode/chain UI state.

    When a multi-chain protein structure (>= 2 protein chains) is uploaded, automatically
    switches to ``MODE_MULTIMER``, selects the first protein chain as target, and resets
    ``partner_chains`` to the remaining protein chains (clearing any stale partner chains
    such as ``['D']`` from a previously loaded example).
    """

    insp = inspect_structure_for_gradio(file_path)
    p_chains = list(insp["protein_chains"])
    mode = MODE_MULTIMER if len(p_chains) >= 2 else MODE_MONOMER
    return {
        "structure_path": str(file_path) if file_path else "",
        "mode": mode,
        "protein_chains": p_chains or ["A"],
        "target_chain": insp["default_target"],
        "partner_chains": list(insp["default_partners"]),
        "summary_md": insp["summary_md"],
        "chains_df": insp["chains_df"],
    }


def load_gradio_demo(preset_key: str) -> dict[str, Any]:
    """Load one of the bundled examples (`p53_2ocj_monomer` or `barnase_barstar_1brs_multimer`)."""

    preset = load_demo_preset(preset_key)
    insp = inspect_structure_for_gradio(preset.structure_path)
    mode = MODE_MULTIMER if preset.mode == "multimer" else MODE_MONOMER
    return {
        "mode": mode,
        "structure_path": str(preset.structure_path),
        "uniprot_id": preset.uniprot_id,
        "gene": preset.gene,
        "variants_text": preset.variants_text,
        "target_chain": preset.target_chain,
        "partner_chains": list(preset.partner_chains),
        "is_alphafold": preset.is_alphafold,
        "system_name": preset.key,
        "title": preset.title,
        "description": preset.description,
        "chains_df": insp["chains_df"],
        "protein_chains": insp["protein_chains"],
        "summary_md": f"**Example loaded:** {plain_text(preset.title)}\n\n{insp['summary_md']}",
    }


def _write_temp_download(content: str, *, prefix: str, suffix: str) -> str:
    fd, path = tempfile.mkstemp(prefix=prefix, suffix=suffix)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(content)
    return path


# ---------------------------------------------------------------------------
# Analysis tab
# ---------------------------------------------------------------------------
def _format_tab1_summary_md(run_res: dict[str, Any]) -> str:
    records = run_res.get("records") or []
    scope = str(run_res.get("evaluation_scope", "monomer_only"))
    backend = str(run_res.get("backend_name", "geometry_only"))
    n_var = len(records)
    n_metal = sum(1 for r in records if bool(r.get("metal_coordinating")))
    n_tier12 = sum(1 for r in records if r.get("comavi_tier") in ("Tier 1", "Tier 2"))
    cutoff = run_res.get("energy_cutoff_kcal")

    lines = [
        f"### Analysis complete — {ENGINE_LABELS.get(backend, 'energy engine')} ({SCOPE_LABELS.get(scope, 'structure')})",
        f"- **Variants analyzed:** {n_var} · **Tier 1–2 structural context (buried or at an interface):** {n_tier12} "
        f"· **Metal-binding sites:** {n_metal}",
    ]
    if scope == "multimer_complex":
        n_if = sum(1 for r in records if bool(r.get("is_interface")))
        partners = ", ".join(run_res.get("partner_chains") or [])
        lines.append(
            f"- **Complex:** chain {run_res.get('target_chain', 'A')} with partner chain(s) {partners} "
            f"· **Variants at the partner interface:** {n_if}"
        )
    if run_res.get("fetch_note"):
        lines.append(f"- **Structure source:** {plain_text(run_res['fetch_note'])}")

    if backend != "geometry_only" and cutoff is not None:
        lines.append(
            f"- **Energy cutoff for disruption calls:** {float(cutoff):g} kcal/mol — {cutoff_mode_name(cutoff)}"
        )

    if run_res.get("isds_v2_eligible"):
        max_v2 = run_res.get("max_isds_v2")
        n_cav = int(run_res.get("n_isds_v2_metal_caveat") or 0)
        v2_str = f"{max_v2:.3f}" if max_v2 is not None else "not available"
        lines.append(f"- **Highest priority score (0–1, ISDS-v2):** {v2_str} · **Scores with a metal-site caveat:** {n_cav}")
        lines.append(f"\n{PRIORITY_HELP}")
    else:
        lines.append(
            "- Energies and priority scores are not computed in this step. "
            f"Use **{BTN_ENERGY}** to predict them."
        )

    if n_metal:
        lines.append(f"\n> {METAL_HELP}")

    advisories = [plain_text(a) for a in (run_res.get("advisories") or [])]
    advisories = [a for a in dict.fromkeys(advisories) if a]
    if advisories:
        lines.append("\n**Notes:**")
        for adv in advisories[:6]:
            lines.append(f"- {adv}")

    return "\n".join(lines)


def execute_tab1_run(
    *,
    mode: str,
    structure_path: str | Path | None,
    uniprot_id: str,
    gene_name: str,
    variants_text: str,
    target_chain: str,
    partner_chains: list[str] | tuple[str, ...] | None,
    is_alphafold: bool,
    backend_name: str,
    offline: bool = False,
    energy_cutoff_kcal: float | str | None = DEFAULT_ENERGY_CUTOFF_KCAL,
) -> dict[str, Any]:
    """Run a single-chain or complex analysis using core COMAVI APIs (returns plain Python objects)."""

    bname = (backend_name or "geometry_only").strip().lower().replace("-", "_")
    cutoff = cutoff_from_label(energy_cutoff_kcal)
    gene_clean = (gene_name or "UNKNOWN").strip().upper()
    t_chain = (target_chain or "A").strip() or "A"
    p_chains = [str(c).strip() for c in (partner_chains or []) if str(c).strip() and str(c).strip() != t_chain]

    resolved_path: Path | None = Path(structure_path) if structure_path else None
    if mode == MODE_MULTIMER:
        if resolved_path is None or not resolved_path.is_file():
            raise ValueError(
                "Protein complex mode needs an uploaded `.cif`/`.pdb` structure or the Barnase–Barstar (1BRS) example."
            )
        if not p_chains:
            insp = inspect_complex_structure(resolved_path)
            p_chains = [c for c in insp.protein_chains if c != t_chain]
        if not p_chains:
            raise ValueError(f"Select at least one partner protein chain different from chain {t_chain!r}.")
        res = run_multimer_triage_for_ui(
            structure_path=resolved_path,
            target_chain=t_chain,
            partner_chains=p_chains,
            variants_text=variants_text,
            gene_name=gene_clean,
            uniprot_id=(uniprot_id or "").strip().upper() or None,
            backend_name=bname,
            is_alphafold=bool(is_alphafold),
            offline=offline,
            energy_cutoff_kcal=cutoff,
        )
        preview_df = res["preview_df"]
        raw_df = pd.read_csv(io.StringIO(res["csv_text"]))
        run_label = f"{res['system']} [{res['backend_name']}]"
    else:
        res = run_monomer_triage_for_ui(
            variants_text=variants_text,
            gene_name=gene_clean,
            uniprot_id=(uniprot_id or "").strip().upper() or None,
            structure_path=resolved_path,
            chain_id=t_chain,
            backend_name=bname,
            is_alphafold=bool(is_alphafold),
            offline=offline,
        )
        res["energy_cutoff_kcal"] = cutoff
        preview_df = format_tab1_preview_dataframe(res["records"], backend_name=res["backend_name"])
        raw_df = pd.DataFrame(res["records"])
        if "ddg_monomer" in raw_df.columns:
            raw_df["stability_call"] = [stability_call(v, cutoff) for v in raw_df["ddg_monomer"]]
        raw_df["energy_cutoff_kcal"] = cutoff
        run_label = f"{gene_clean}_monomer [{res['backend_name']}]"

    # Technical provenance lives in the CSV only.
    raw_df["comavi_version"] = ENGINE_VERSION
    if bname == "stab_ddg":
        raw_df["model_provenance"] = MODEL_PROVENANCE
    csv_text = raw_df.to_csv(index=False)

    res["is_alphafold"] = bool(is_alphafold)
    color_default = default_viewer_color_mode(res)
    viewer_iframe = render_run_3dmol_iframe(res, color_choice=color_default)
    csv_file = _write_temp_download(csv_text, prefix="comavi_results_", suffix=".csv")
    state_payload = {k: v for k, v in res.items() if k != "preview_df"}

    return {
        "run_result": state_payload,
        "run_label": run_label,
        "summary_md": _format_tab1_summary_md(res),
        "preview_df": to_display_table(preview_df, cutoff=cutoff),
        "raw_df": raw_df,
        "csv_file": csv_file,
        "color_default": color_default,
        "viewer_iframe": viewer_iframe,
        "qc_inspector_df": to_qc_display_table(res.get("qc_inspector_rows") or []),
    }


def add_run_to_workspace(
    workspace: list[dict[str, Any]] | None,
    latest_run: dict[str, Any] | None,
) -> tuple[list[dict[str, Any]], str, list[str]]:
    """Append the latest completed analysis to this session's list of runs to combine (`gr.State`)."""

    ws = list(workspace or [])
    if not latest_run or not latest_run.get("records"):
        labels = [item["label"] for item in ws]
        return ws, f"**{len(ws)}** run(s) saved for combining. Run an analysis first.", labels

    records = list(latest_run["records"])
    scope = str(latest_run.get("evaluation_scope", "monomer_only"))
    backend = str(latest_run.get("backend_name", "geometry_only"))
    system = str(latest_run.get("system", "")) or "single chain"
    base_label = (
        f"{system} · {SCOPE_LABELS.get(scope, scope)} · {ENGINE_LABELS.get(backend, 'energy engine')} "
        f"({len(records)} variant{'s' if len(records) != 1 else ''})"
    )
    label = f"#{len(ws) + 1}: {base_label}"
    ws.append({"label": label, "scope": scope, "backend": backend, "n_rows": len(records), "records": records})
    labels = [item["label"] for item in ws]
    return ws, f"Saved **{label}** for combining (**{len(ws)}** run(s) saved).", labels


# ---------------------------------------------------------------------------
# Combine tab
# ---------------------------------------------------------------------------
def execute_tab2_summarize(
    *,
    source_mode: str,
    workspace: list[dict[str, Any]] | None,
    selected_workspace_labels: list[str] | None,
    uploaded_csv_paths: list[str] | None,
    qc_strict: bool = True,
    allow_mixed_backends: bool = False,
) -> dict[str, Any]:
    """Combine runs into one row per variant; ISDS-v1 and ISDS-v2 are never mixed."""

    frames: list[pd.DataFrame] = []
    if source_mode == SOURCE_SESSION:
        ws = list(workspace or [])
        chosen = set(selected_workspace_labels or [item["label"] for item in ws])
        for item in ws:
            if item["label"] in chosen and item.get("records"):
                frames.append(pd.DataFrame(item["records"]))
        if not frames:
            raise ValueError(
                "No saved runs yet. Run an analysis and click 'Save this run for combining', "
                f"or choose '{SOURCE_UPLOAD}'."
            )
    else:
        paths = [p for p in (uploaded_csv_paths or []) if p]
        if not paths:
            raise ValueError("Upload one or more COMAVI result CSV files to combine.")
        for p in paths:
            frames.append(pd.read_csv(p))

    combined_df = combine_summary_frames(frames)
    has_metal_col = "metal_coordinating" in combined_df.columns

    try:
        collapsed = collapse_variant_results(
            combined_df,
            qc_strict=bool(qc_strict),
            allow_mixed_backends=bool(allow_mixed_backends),
        )
    except MixedBackendError as exc:
        return {
            "ok": False,
            "error_md": (
                "### These runs used different energy engines\n\n"
                "Priority scores from different engines are not comparable, so they are not combined by default. "
                "Combine runs from one engine at a time, or tick **Allow mixing energy engines** "
                "(priority scores are then hidden).\n\n"
                f"_Details: {plain_text(exc)}_"
            ),
            "collapsed_df": pd.DataFrame(),
            "csv_file": None,
            "md_file": None,
            "qc_inspector_df": pd.DataFrame(),
        }

    backends_detected = (
        sorted({str(v) for v in collapsed["energy_backend"].dropna().unique()})
        if "energy_backend" in collapsed.columns
        else ["legacy_unspecified"]
    )
    v1_elig = bool(collapsed["isds_v1_eligible"].any()) if "isds_v1_eligible" in collapsed.columns else False
    v2_elig = bool(collapsed["isds_v2_eligible"].any()) if "isds_v2_eligible" in collapsed.columns else False

    metal_display = (
        str(int(collapsed["metal_coordinating"].fillna(False).astype(bool).sum()))
        if (has_metal_col and "metal_coordinating" in collapsed.columns)
        else "not recorded in these files"
    )
    if v1_elig:
        score_line = "Priority scores shown: FoldX 5.1 (ISDS-v1)."
    elif v2_elig:
        score_line = "Priority scores shown: MIT ML models (ISDS-v2)."
    else:
        score_line = "No priority scores (no energies predicted, or engines mixed)."

    banner_lines = [
        f"### Combined {len(combined_df)} result row(s) into {len(collapsed)} variant(s)",
        f"- **Energy engine(s):** {', '.join(ENGINE_LABELS.get(b, b) for b in backends_detected)} "
        f"· **Metal-binding sites:** {metal_display}",
        f"- {score_line}",
    ]
    if v2_elig and "clean_max_isds_v2" in collapsed.columns:
        v2_series = pd.to_numeric(collapsed["clean_max_isds_v2"], errors="coerce").dropna()
        if len(v2_series) > 0:
            banner_lines.append(f"- **Highest priority score (0–1, ISDS-v2):** {v2_series.max():.3f}")
    if v1_elig and "clean_max_isds_v1" in collapsed.columns:
        v1_series = pd.to_numeric(collapsed["clean_max_isds_v1"], errors="coerce").dropna()
        if len(v1_series) > 0:
            banner_lines.append(f"- **Highest priority score (0–1, ISDS-v1):** {v1_series.max():.3f}")

    csv_file = _write_temp_download(collapsed.to_csv(index=False), prefix="comavi_combined_", suffix=".csv")
    md_file = _write_temp_download(_dataframe_to_markdown_report(collapsed), prefix="comavi_combined_", suffix=".md")
    qc_df = to_qc_display_table(build_qc_and_feature_inspector_rows(collapsed.to_dict(orient="records")))

    return {
        "ok": True,
        "status_md": "\n".join(banner_lines),
        "collapsed_df": collapsed,
        "display_df": to_summary_display_table(collapsed),
        "csv_file": csv_file,
        "md_file": md_file,
        "qc_inspector_df": qc_df,
    }


# ---------------------------------------------------------------------------
# About tab
# ---------------------------------------------------------------------------
def get_tab4_registry_df() -> pd.DataFrame:
    """Raw backend registry (technical; used by tests and the CLI, not rendered on screen)."""

    _ = list_backends()
    return pd.DataFrame(build_backend_registry_table())


def get_engine_overview_df() -> pd.DataFrame:
    """Plain-language comparison of the energy engines, rendered in the About tab."""

    return pd.DataFrame(
        [
            {
                "Engine": "Structural context only",
                "Runs here": "Yes (CPU, instant)",
                "What it reports": "Burial, partner-interface contacts, bound metal ions, disordered-region motifs",
                "Priority score": "—",
            },
            {
                "Engine": "MIT ML models (ThermoMPNN + StaB-ddG)",
                "Runs here": "Yes (GPU)",
                "What it reports": f"{AXIS_ISOLATED}, {AXIS_ASSEMBLED.lower()}, {AXIS_BINDING.lower()} (ΔΔG, kcal/mol)",
                "Priority score": "ISDS-v2 (0–1)",
            },
            {
                "Engine": "FoldX 5.1",
                "Runs here": "No (requires a local FoldX licence)",
                "What it reports": "The same three energies; the reference engine of the Paper 1 benchmark",
                "Priority score": "ISDS-v1 (0–1)",
            },
        ]
    )


ABOUT_MD = (
    "### How COMAVI scores a variant\n"
    "COMAVI predicts three energy changes (ΔΔG, kcal/mol; positive = destabilizing): "
    f"**{AXIS_ISOLATED}** of the mutated protein on its own, **{AXIS_ASSEMBLED}** of the whole complex, and "
    f"**{AXIS_BINDING}** between the mutated protein and each partner. A change at or above the energy cutoff "
    "is called a disruption. "
    f"{PRIORITY_HELP}\n\n"
    "**Choosing an energy cutoff:** the slider sets any cutoff from 1.0 to 3.5 kcal/mol in 0.5 kcal/mol steps. "
    "1.0 kcal/mol flags more variants for exploratory screens; 1.5–2.0 kcal/mol is moderate; 2.5 kcal/mol (the "
    "default) is the balanced reference used in the benchmark; 3.0 kcal/mol keeps only stronger, higher-confidence "
    "calls; 3.5 kcal/mol is the most stringent. "
    f"{CUTOFF_HELP}\n\n"
    f"{METAL_HELP} For protein–DNA complexes, DNA chains are shown but not scored as protein partners.\n\n"
    f"**Pinned models:** ThermoMPNN commit `{THERMOMPNN_COMMIT[:12]}`, StaB-ddG commit `{STABDDG_COMMIT[:12]}`; "
    "checkpoint SHA-256 checksums are verified before every run."
)


# ---------------------------------------------------------------------------
# Gradio handlers
# ---------------------------------------------------------------------------
def _tab1_outputs(out: dict[str, Any]):
    return (
        out["summary_md"],
        out["preview_df"],
        out["csv_file"],
        out["color_default"],
        out["viewer_iframe"],
        out["run_result"],
        out["qc_inspector_df"],
    )


def _tab1_validation_warning(exc: ValueError):
    """Return a plain-language UI warning instead of crashing a ZeroGPU worker on input ValueError."""

    msg = plain_text(str(exc)).strip() or "Please check the uploaded structure, chain selection, and variant list."
    return (
        f"**Input check failed:** {msg}",
        pd.DataFrame(),
        None,
        "Chain",
        wrap_3dmol_iframe(""),
        None,
        pd.DataFrame(),
    )


def _run_tab1_cpu_handler(
    mode: str,
    uploaded_file: Any,
    active_struct_path: str,
    uniprot_id: str,
    gene_name: str,
    variants_text: str,
    target_chain: str,
    partner_chains: list[str],
    is_alphafold: bool,
    cutoff_kcal: float = CUTOFF_DEFAULT_KCAL,
):
    struct_path = uploaded_file or active_struct_path or None
    try:
        out = execute_tab1_run(
            mode=mode,
            structure_path=struct_path,
            uniprot_id=uniprot_id,
            gene_name=gene_name,
            variants_text=variants_text,
            target_chain=target_chain,
            partner_chains=partner_chains,
            is_alphafold=is_alphafold,
            backend_name="geometry_only",
            energy_cutoff_kcal=cutoff_kcal,
        )
    except ValueError as exc:
        return _tab1_validation_warning(exc)
    return _tab1_outputs(out)


@spaces.GPU(duration=60)
def _run_tab1_zerogpu_handler(
    mode: str,
    uploaded_file: Any,
    active_struct_path: str,
    uniprot_id: str,
    gene_name: str,
    variants_text: str,
    target_chain: str,
    partner_chains: list[str],
    is_alphafold: bool,
    cutoff_kcal: float = CUTOFF_DEFAULT_KCAL,
):
    ensure_open_models()
    struct_path = uploaded_file or active_struct_path or None
    try:
        out = execute_tab1_run(
            mode=mode,
            structure_path=struct_path,
            uniprot_id=uniprot_id,
            gene_name=gene_name,
            variants_text=variants_text,
            target_chain=target_chain,
            partner_chains=partner_chains,
            is_alphafold=is_alphafold,
            backend_name="stab_ddg",
            energy_cutoff_kcal=cutoff_kcal,
        )
    except ValueError as exc:
        return _tab1_validation_warning(exc)
    return _tab1_outputs(out)


def build_demo():
    """Construct the four-tab Gradio workbench."""

    import gradio as gr  # Lazy import so offline unit tests run without Gradio installed

    with gr.Blocks(title=APP_TITLE) as demo:
        gr.Markdown(
            f"# {APP_TITLE}\n"
            "Predict how missense variants change protein stability and partner binding, and see where they "
            "sit in the 3D structure. This free web version runs the open MIT-licensed machine-learning models "
            "(ThermoMPNN and StaB-ddG). FoldX 5.1 needs its own licence and runs only in a local install "
            "(`pip install 'comavi[ui]'`). "
            f"Version {ENGINE_VERSION}."
        )

        active_struct_state = gr.State("")
        latest_tab1_state = gr.State(None)
        latest_tab2_qc_state = gr.State(None)
        workspace_state = gr.State([])

        with gr.Tabs():
            # ---------------- Analyze ----------------
            with gr.Tab("1. Analyze variants"):
                with gr.Row():
                    demo_p53_btn = gr.Button(BTN_DEMO_P53, variant="secondary")
                    demo_1brs_btn = gr.Button(BTN_DEMO_1BRS, variant="secondary")

                mode_radio = gr.Radio(choices=[MODE_MONOMER, MODE_MULTIMER], value=MODE_MONOMER, label="What are you analyzing?")

                with gr.Row():
                    with gr.Column(scale=1):
                        uniprot_box = gr.Textbox(
                            label="UniProt accession (fetches the AlphaFold model for a single chain)",
                            placeholder="e.g. O60481 (ZIC3)",
                            value="",
                        )
                        struct_upload = gr.File(
                            label="Or upload a structure (.cif / .pdb)",
                            file_types=[".cif", ".mmcif", ".pdb"],
                            type="filepath",
                        )
                        is_af_chk = gr.Checkbox(label="Structure is an AlphaFold model (uses pLDDT confidence)", value=True)
                    with gr.Column(scale=1):
                        gene_box = gr.Textbox(label="Gene symbol", value="TP53")
                        variants_box = gr.Textbox(
                            label="Missense variants (comma- or line-separated)",
                            lines=3,
                            placeholder="e.g. C242S, V157F, R175H, N239Y",
                            value="",
                        )
                        with gr.Row():
                            target_chain_dd = gr.Dropdown(
                                choices=["A"], value="A", allow_custom_value=True, label="Mutated chain"
                            )
                            partner_chains_dd = gr.Dropdown(
                                choices=[],
                                value=[],
                                multiselect=True,
                                allow_custom_value=True,
                                label="Partner chain(s) (complexes only)",
                            )

                cutoff_slider = gr.Slider(
                    minimum=CUTOFF_MIN_KCAL,
                    maximum=CUTOFF_MAX_KCAL,
                    step=CUTOFF_STEP_KCAL,
                    value=CUTOFF_DEFAULT_KCAL,
                    label=CUTOFF_LABEL,
                    info=CUTOFF_INFO,
                )

                inspect_md = gr.Markdown(
                    "_Upload a `.cif` or `.pdb` structure, or load an example above, to list its chains and metal ions._"
                )
                chains_table = gr.Dataframe(
                    value=pd.DataFrame(columns=["Chain", "Type", "Residues", "Numbering", "Mean pLDDT"]),
                    label="Chains in this structure",
                    interactive=False,
                )

                with gr.Row():
                    run_cpu_btn = gr.Button(BTN_CONTEXT, variant="secondary")
                    run_gpu_btn = gr.Button(BTN_ENERGY, variant="primary")

                tab1_summary_md = gr.Markdown("")
                tab1_results_df = gr.Dataframe(label="Results", interactive=False)

                with gr.Row():
                    tab1_csv_download = gr.File(label="Download all results (CSV)")
                    add_ws_btn = gr.Button("Save this run for combining", variant="secondary")
                    ws_badge_md = gr.Markdown("**0** run(s) saved for combining.")

                with gr.Row():
                    viewer_color_radio = gr.Radio(
                        choices=["Chain", "pLDDT"], value="Chain", label="Color the 3D structure by",
                        info="pLDDT coloring is available only for AlphaFold models.",
                    )
                viewer_html = gr.HTML(value=wrap_3dmol_iframe(""))

            # ---------------- Combine ----------------
            with gr.Tab("2. Combine runs"):
                gr.Markdown(
                    "Merge several analyses into one row per variant. Runs from different energy engines "
                    "are kept apart because their priority scores are not comparable."
                )
                tab2_source_radio = gr.Radio(choices=[SOURCE_SESSION, SOURCE_UPLOAD], value=SOURCE_SESSION, label="Combine")
                tab2_ws_select = gr.CheckboxGroup(choices=[], value=[], label="Saved runs")
                with gr.Row():
                    clear_ws_btn = gr.Button("Clear saved runs", variant="secondary")
                tab2_csv_upload = gr.File(
                    label="Upload one or more COMAVI result CSV files",
                    file_count="multiple",
                    file_types=[".csv"],
                    type="filepath",
                )
                with gr.Row():
                    tab2_qc_strict_chk = gr.Checkbox(label="Use only results that pass every quality check", value=True)
                    tab2_allow_mixed_chk = gr.Checkbox(
                        label="Allow mixing energy engines (priority scores are then hidden)", value=False
                    )
                run_tab2_btn = gr.Button("Combine", variant="primary")
                tab2_status_md = gr.Markdown("")
                tab2_collapsed_df = gr.Dataframe(label="One row per variant", interactive=False)
                with gr.Row():
                    tab2_csv_out = gr.File(label="Download combined table (CSV)")
                    tab2_md_out = gr.File(label="Download report (Markdown)")

            # ---------------- Quality ----------------
            with gr.Tab("3. Quality checks & metal-binding sites"):
                tab3_source_radio = gr.Radio(
                    choices=[INSPECT_LATEST_RUN, INSPECT_LATEST_SUMMARY], value=INSPECT_LATEST_RUN, label="Show checks for"
                )
                tab3_refresh_btn = gr.Button("Refresh", variant="secondary")
                tab3_info_md = gr.Markdown(
                    "Per-variant checks: the sequence matches the structure, model confidence (pLDDT) is high enough, "
                    "replicate predictions agree, and whether the residue binds a metal ion or lies in a disordered "
                    f"region.\n\n{METAL_HELP}"
                )
                tab3_qc_df = gr.Dataframe(label="Quality checks per variant", interactive=False)

            # ---------------- About ----------------
            with gr.Tab("4. Energy engines & cutoffs"):
                gr.Markdown(ABOUT_MD)
                gr.Dataframe(value=get_engine_overview_df(), label="Energy engines", interactive=False)

        # ---- Callbacks ----
        def _on_load_demo(preset_key: str):
            d = load_gradio_demo(preset_key)
            return (
                d["mode"],
                d["structure_path"],
                d["uniprot_id"],
                d["gene"],
                d["variants_text"],
                gr.update(choices=d["protein_chains"] or [d["target_chain"]], value=d["target_chain"]),
                gr.update(choices=d["protein_chains"], value=d["partner_chains"]),
                d["is_alphafold"],
                d["summary_md"],
                d["chains_df"],
            )

        demo_outputs = [
            mode_radio,
            active_struct_state,
            uniprot_box,
            gene_box,
            variants_box,
            target_chain_dd,
            partner_chains_dd,
            is_af_chk,
            inspect_md,
            chains_table,
        ]
        demo_p53_btn.click(fn=lambda: _on_load_demo("p53_2ocj_monomer"), outputs=demo_outputs)
        demo_1brs_btn.click(fn=lambda: _on_load_demo("barnase_barstar_1brs_multimer"), outputs=demo_outputs)

        def _on_upload_inspect(file_path: str | None):
            up = on_structure_upload_for_gradio(file_path)
            p_chains = up["protein_chains"]
            return (
                up["structure_path"],
                up["mode"],
                gr.update(choices=p_chains, value=up["target_chain"]),
                gr.update(choices=p_chains, value=up["partner_chains"]),
                up["summary_md"],
                up["chains_df"],
            )

        struct_upload.change(
            fn=_on_upload_inspect,
            inputs=[struct_upload],
            outputs=[active_struct_state, mode_radio, target_chain_dd, partner_chains_dd, inspect_md, chains_table],
        )

        tab1_inputs = [
            mode_radio,
            struct_upload,
            active_struct_state,
            uniprot_box,
            gene_box,
            variants_box,
            target_chain_dd,
            partner_chains_dd,
            is_af_chk,
            cutoff_slider,
        ]
        tab1_outputs = [
            tab1_summary_md,
            tab1_results_df,
            tab1_csv_download,
            viewer_color_radio,
            viewer_html,
            latest_tab1_state,
            tab3_qc_df,
        ]
        run_cpu_btn.click(fn=_run_tab1_cpu_handler, inputs=tab1_inputs, outputs=tab1_outputs)
        run_gpu_btn.click(fn=_run_tab1_zerogpu_handler, inputs=tab1_inputs, outputs=tab1_outputs)

        def _on_color_change(run_res, col):
            return render_run_3dmol_iframe(run_res, color_choice=col)

        viewer_color_radio.change(
            fn=_on_color_change,
            inputs=[latest_tab1_state, viewer_color_radio],
            outputs=[viewer_html],
        )

        def _on_add_workspace(ws, latest_run):
            new_ws, msg, labels = add_run_to_workspace(ws, latest_run)
            return new_ws, msg, gr.update(choices=labels, value=labels)

        add_ws_btn.click(
            fn=_on_add_workspace,
            inputs=[workspace_state, latest_tab1_state],
            outputs=[workspace_state, ws_badge_md, tab2_ws_select],
        )

        def _on_clear_workspace():
            return [], "Saved runs cleared (**0** saved).", gr.update(choices=[], value=[])

        clear_ws_btn.click(fn=_on_clear_workspace, outputs=[workspace_state, ws_badge_md, tab2_ws_select])

        def _on_run_tab2(src_mode, ws, selected_lbls, files, strict_qc, allow_mixed):
            res = execute_tab2_summarize(
                source_mode=src_mode,
                workspace=ws,
                selected_workspace_labels=selected_lbls,
                uploaded_csv_paths=files,
                qc_strict=strict_qc,
                allow_mixed_backends=allow_mixed,
            )
            if not res["ok"]:
                return res["error_md"], res["collapsed_df"], None, None, None
            return (
                res["status_md"],
                res["display_df"],
                res["csv_file"],
                res["md_file"],
                res["qc_inspector_df"],
            )

        run_tab2_btn.click(
            fn=_on_run_tab2,
            inputs=[
                tab2_source_radio,
                workspace_state,
                tab2_ws_select,
                tab2_csv_upload,
                tab2_qc_strict_chk,
                tab2_allow_mixed_chk,
            ],
            outputs=[tab2_status_md, tab2_collapsed_df, tab2_csv_out, tab2_md_out, latest_tab2_qc_state],
        )

        def _on_refresh_tab3(src_choice, latest_t1, latest_t2_df):
            if src_choice == INSPECT_LATEST_SUMMARY:
                if isinstance(latest_t2_df, pd.DataFrame) and len(latest_t2_df) > 0:
                    return latest_t2_df
                return pd.DataFrame()
            if isinstance(latest_t1, dict) and latest_t1.get("qc_inspector_rows"):
                return to_qc_display_table(latest_t1["qc_inspector_rows"])
            return pd.DataFrame()

        tab3_refresh_btn.click(
            fn=_on_refresh_tab3,
            inputs=[tab3_source_radio, latest_tab1_state, latest_tab2_qc_state],
            outputs=[tab3_qc_df],
        )
        tab3_source_radio.change(
            fn=_on_refresh_tab3,
            inputs=[tab3_source_radio, latest_tab1_state, latest_tab2_qc_state],
            outputs=[tab3_qc_df],
        )

    return demo


if __name__ == "__main__":
    ensure_open_models()
    build_demo().launch()
