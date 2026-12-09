"""COMAVI v9.1 Free Hugging Face Spaces Gradio + ZeroGPU Workbench.

ZeroGPU startup contract:
  - `import spaces` MUST execute at the very top before any `torch` or CUDA-touching import.
  - Never invoke `torch.cuda.*` at module import time.
  - Only the MIT ThermoMPNN + StaB-ddG neural run button is decorated with `@spaces.GPU(...)`;
    instant geometry triage runs strictly on CPU (0 seconds of GPU quota).
  - All pure-Python helpers are importable without `gradio` or `spaces` installed so offline CI
    can test every workflow cleanly.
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
import os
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
from comavi.backends.stab_ddg import resolve_models_dir
from comavi.multimer import inspect_complex_structure
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui.app import (
    _dataframe_to_markdown_report,
    build_backend_registry_table,
    build_qc_and_feature_inspector_rows,
    combine_summary_frames,
    format_tab1_multimer_preview_dataframe,
    format_tab1_preview_dataframe,
    run_monomer_triage_for_ui,
    run_multimer_triage_for_ui,
)
from comavi.ui.demos import load_demo_preset
from comavi.ui.viewer3d import build_3dmol_html
from comavi.version import ENGINE_VERSION

MODE_MONOMER = "Monomer (Single Chain / AFDB)"
MODE_MULTIMER = "Multimer / PPI Complex"

THERMOMPNN_REPO_URL = "https://github.com/Kuhlman-Lab/ThermoMPNN.git"
STABDDG_REPO_URL = "https://github.com/LDeng0205/StaB-ddG.git"

REQUIRED_CHECKPOINT_RELPATHS: tuple[str, ...] = (
    "ThermoMPNN/models/thermoMPNN_default.pt",
    "ThermoMPNN/vanilla_model_weights/v_48_020.pt",
    "StaB-ddG/model_ckpts/stability_finetuned.pt",
    "StaB-ddG/model_ckpts/stabddg.pt",
)


def _missing_checkpoints(models_dir: Path) -> list[str]:
    return [rel for rel in REQUIRED_CHECKPOINT_RELPATHS if not (models_dir / rel).is_file()]


def ensure_open_models(models_dir: str | Path | None = None) -> Path:
    """Shallow-clone MIT ThermoMPNN and StaB-ddG checkpoints once and enable in-process dispatch."""

    resolved = resolve_models_dir(models_dir)
    resolved.mkdir(parents=True, exist_ok=True)

    t_dir = resolved / "ThermoMPNN"
    s_dir = resolved / "StaB-ddG"

    need_thermo = any(
        not (resolved / rel).is_file()
        for rel in REQUIRED_CHECKPOINT_RELPATHS
        if rel.startswith("ThermoMPNN/")
    )
    need_stab = any(
        not (resolved / rel).is_file()
        for rel in REQUIRED_CHECKPOINT_RELPATHS
        if rel.startswith("StaB-ddG/")
    )

    if need_thermo:
        if t_dir.exists():
            shutil.rmtree(t_dir, ignore_errors=True)
        subprocess.run(
            ["git", "clone", "--depth", "1", THERMOMPNN_REPO_URL, str(t_dir)],
            check=True,
        )

    if need_stab:
        if s_dir.exists():
            shutil.rmtree(s_dir, ignore_errors=True)
        subprocess.run(
            ["git", "clone", "--depth", "1", STABDDG_REPO_URL, str(s_dir)],
            check=True,
        )

    missing = _missing_checkpoints(resolved)
    if missing:
        raise FileNotFoundError(
            f"Required MIT checkpoints missing under {resolved}: {', '.join(missing)}"
        )

    os.environ["COMAVI_MODELS_DIR"] = str(resolved)
    os.environ["COMAVI_OPEN_DDG_IN_PROCESS"] = "1"
    os.environ["COMAVI_SPACES_MODE"] = "1"
    return resolved


def wrap_3dmol_iframe(html_doc: str, *, height: int = 520) -> str:
    """Wrap self-contained 3Dmol.js HTML inside a responsive iframe srcdoc for Gradio."""

    if not html_doc or not str(html_doc).strip():
        return (
            "<div style='padding:14px;border:1px solid #d0d7de;border-radius:10px;color:#57606a;'>"
            "Run a monomer or multimer analysis to render the interactive 3D structure viewer."
            "</div>"
        )
    escaped = html.escape(str(html_doc), quote=True)
    return (
        f'<iframe srcdoc="{escaped}" '
        f'style="width:100%;height:{int(height)}px;border:1px solid #d0d7de;border-radius:10px;background:#ffffff;" '
        'sandbox="allow-scripts allow-same-origin" loading="lazy"></iframe>'
    )


def default_viewer_color_mode(run_result: dict[str, Any]) -> str:
    """Default to 'Chain' for crystal PDBs (all-null pLDDT) or multimer complexes; 'pLDDT' for AF monomers."""

    if str(run_result.get("evaluation_scope", "")) == "multimer_complex":
        return "Chain"
    records = run_result.get("records") or []
    plddts = [r.get("plddt") for r in records if r.get("plddt") is not None]
    return "pLDDT" if plddts else "Chain"


def render_run_3dmol_iframe(
    run_result: dict[str, Any] | None,
    *,
    color_choice: str = "Chain",
    height: int = 520,
) -> str:
    """Build and iframe-wrap the 3Dmol.js viewer for a completed Tab 1 run payload."""

    if not run_result or not run_result.get("structure_text"):
        return wrap_3dmol_iframe("", height=height)

    color_by = "plddt" if str(color_choice).strip().lower() == "plddt" else "chain"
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
    return wrap_3dmol_iframe(html_doc, height=height)


def inspect_structure_for_gradio(structure_path: str | Path | None) -> dict[str, Any]:
    """Inspect a local .cif/.pdb file and return chain table, metal summary, and chain choices."""

    if not structure_path:
        return {
            "chains_df": pd.DataFrame(
                columns=["chain_id", "polymer_type", "residue_count", "resseq_range", "mean_plddt"]
            ),
            "protein_chains": [],
            "default_target": "A",
            "default_partners": [],
            "summary_md": "_Upload a `.cif`/`.pdb` file or click a demo preset to inspect chains and metal ions._",
        }

    path = Path(structure_path)
    insp = inspect_complex_structure(path)
    chain_rows = [
        {
            "chain_id": c.chain_id,
            "polymer_type": c.polymer_type,
            "residue_count": c.residue_count,
            "resseq_range": f"{c.resseq_min}..{c.resseq_max}" if c.resseq_min is not None else "n/a",
            "mean_plddt": round(c.mean_plddt, 1) if c.mean_plddt is not None else None,
        }
        for c in insp.chains
    ]
    protein_chains = list(insp.protein_chains)
    default_target = protein_chains[0] if protein_chains else "A"
    default_partners = protein_chains[1:] if len(protein_chains) > 1 else []

    metal_desc = (
        ", ".join(f"{m.resname} ({m.chain_id}:{m.resseq})" for m in insp.metal_ions)
        if insp.metal_ions
        else "None detected"
    )
    na_note = (
        f" | **Nucleic acid chains (excluded per ADR 0021):** {', '.join(insp.nucleic_acid_chains)}"
        if insp.nucleic_acid_chains
        else ""
    )
    summary_md = (
        f"**Inspected:** `{path.name}` · **Protein chains:** {', '.join(protein_chains) or 'none'} "
        f"· **HETATM metals:** {metal_desc}{na_note}"
    )
    return {
        "chains_df": pd.DataFrame(chain_rows),
        "protein_chains": protein_chains,
        "default_target": default_target,
        "default_partners": default_partners,
        "summary_md": summary_md,
    }


def load_gradio_demo(preset_key: str) -> dict[str, Any]:
    """Load one of the bundled zero-upload COMAVI demos (`p53_2ocj_monomer` or `barnase_barstar_1brs_multimer`)."""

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
        "summary_md": f"**Loaded Demo:** {preset.title} — {preset.description}\n\n{insp['summary_md']}",
    }


def _write_temp_download(content: str, *, prefix: str, suffix: str) -> str:
    fd, path = tempfile.mkstemp(prefix=prefix, suffix=suffix)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(content)
    return path


def _format_tab1_summary_md(run_res: dict[str, Any]) -> str:
    records = run_res.get("records") or []
    scope = str(run_res.get("evaluation_scope", "monomer_only"))
    backend = str(run_res.get("backend_name", "geometry_only"))
    n_var = len(records)
    n_metal = sum(1 for r in records if bool(r.get("metal_coordinating")))
    n_tier12 = sum(1 for r in records if r.get("comavi_tier") in ("Tier 1", "Tier 2"))

    lines = [
        f"### Run Complete — `{backend}` ({scope})",
        f"- **Variants evaluated:** `{n_var}` · **Tier 1–2 (buried/interface):** `{n_tier12}` · **Metal-coordinating:** `{n_metal}`",
    ]
    if scope == "multimer_complex":
        n_if = sum(1 for r in records if bool(r.get("is_interface")))
        partners = ", ".join(run_res.get("partner_chains") or [])
        lines.append(
            f"- **Complex:** `{run_res.get('system', '')}` (Target `{run_res.get('target_chain', 'A')}` vs. Partner(s) `{partners}`) · **PPI Interface hits:** `{n_if}`"
        )
    if run_res.get("fetch_note"):
        lines.append(f"- **Structure source:** {run_res['fetch_note']}")

    if run_res.get("isds_v2_eligible"):
        max_v2 = run_res.get("max_isds_v2")
        n_cav = int(run_res.get("n_isds_v2_metal_caveat") or 0)
        v2_str = f"{max_v2:.4f}" if max_v2 is not None else "N/A"
        lines.append(
            f"- **ISDS-v2 (ADR 0024, MIT `uniform_2x_adr0023`):** Max `ISDS-v2 = {v2_str}` · Metal-caveat rows: `{n_cav}` · *(Excluded from frozen FoldX `ISDS-v1`)*"
        )
    else:
        lines.append(
            "- **Scoring scope:** Geometry/QC triage only (`ISDS-v1` and `ISDS-v2` withheld until an energetic backend runs)."
        )

    if run_res.get("scope_banner"):
        lines.append(f"\n> **Scope:** {run_res['scope_banner']}")

    advisories = run_res.get("advisories") or []
    if advisories:
        lines.append("\n**Advisories:**")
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
) -> dict[str, Any]:
    """Run Tab 1 Monomer or Multimer analysis using core COMAVI APIs (returns plain Python objects)."""

    bname = (backend_name or "geometry_only").strip().lower().replace("-", "_")
    gene_clean = (gene_name or "UNKNOWN").strip().upper()
    t_chain = (target_chain or "A").strip() or "A"
    p_chains = [str(c).strip() for c in (partner_chains or []) if str(c).strip() and str(c).strip() != t_chain]

    resolved_path: Path | None = Path(structure_path) if structure_path else None
    if mode == MODE_MULTIMER:
        if resolved_path is None or not resolved_path.is_file():
            raise ValueError(
                "Multimer / PPI Complex mode requires an uploaded `.cif`/`.pdb` structure or the Barnase–Barstar (1BRS) demo."
            )
        if not p_chains:
            insp = inspect_complex_structure(resolved_path)
            p_chains = [c for c in insp.protein_chains if c != t_chain]
        if not p_chains:
            raise ValueError(
                f"Select at least one partner protein chain different from target chain {t_chain!r}."
            )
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
        )
        preview_df = res["preview_df"]
        raw_df = pd.DataFrame(res["records"])
        csv_text = res["csv_text"]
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
        preview_df = format_tab1_preview_dataframe(res["records"], backend_name=res["backend_name"])
        raw_df = pd.DataFrame(res["records"])
        csv_text = raw_df.to_csv(index=False)
        run_label = f"{gene_clean}_monomer [{res['backend_name']}]"

    color_default = default_viewer_color_mode(res)
    viewer_iframe = render_run_3dmol_iframe(res, color_choice=color_default)
    csv_file = _write_temp_download(csv_text, prefix="comavi_tab1_", suffix=".csv")
    state_payload = {k: v for k, v in res.items() if k != "preview_df"}

    return {
        "run_result": state_payload,
        "run_label": run_label,
        "summary_md": _format_tab1_summary_md(res),
        "preview_df": preview_df,
        "raw_df": raw_df,
        "csv_file": csv_file,
        "color_default": color_default,
        "viewer_iframe": viewer_iframe,
        "qc_inspector_df": pd.DataFrame(res.get("qc_inspector_rows") or []),
    }


def add_run_to_workspace(
    workspace: list[dict[str, Any]] | None,
    latest_run: dict[str, Any] | None,
) -> tuple[list[dict[str, Any]], str, list[str]]:
    """Append the latest completed Tab 1 run to the per-session Tab 2 workspace (`gr.State`)."""

    ws = list(workspace or [])
    if not latest_run or not latest_run.get("records"):
        labels = [item["label"] for item in ws]
        return ws, f"Workspace currently holds **{len(ws)}** run(s). Complete a Tab 1 run first.", labels

    records = list(latest_run["records"])
    scope = str(latest_run.get("evaluation_scope", "monomer_only"))
    backend = str(latest_run.get("backend_name", "geometry_only"))
    base_label = (
        f"{latest_run.get('system', 'monomer')} · {scope} · {backend} ({len(records)} vars)"
    )
    label = f"#{len(ws) + 1}: {base_label}"
    ws.append(
        {
            "label": label,
            "scope": scope,
            "backend": backend,
            "n_rows": len(records),
            "records": records,
        }
    )
    labels = [item["label"] for item in ws]
    return ws, f"Added **{label}** to Tab 2 workspace (**{len(ws)}** queued run(s)).", labels


def execute_tab2_summarize(
    *,
    source_mode: str,
    workspace: list[dict[str, Any]] | None,
    selected_workspace_labels: list[str] | None,
    uploaded_csv_paths: list[str] | None,
    qc_strict: bool = True,
    allow_mixed_backends: bool = False,
) -> dict[str, Any]:
    """Collapse multi-system COMAVI outputs via `collapse_variant_results` with dual ISDS-v1/v2 firewall."""

    frames: list[pd.DataFrame] = []
    if source_mode == "In-Session Tab 1 Workspace":
        ws = list(workspace or [])
        chosen = set(selected_workspace_labels or [item["label"] for item in ws])
        for item in ws:
            if item["label"] in chosen and item.get("records"):
                frames.append(pd.DataFrame(item["records"]))
        if not frames:
            raise ValueError(
                "No queued runs in the Tab 1 workspace. Run Tab 1 and click 'Add Run to Tab 2 Workspace', "
                "or switch to 'Upload COMAVI CSV(s)'."
            )
    else:
        paths = [p for p in (uploaded_csv_paths or []) if p]
        if not paths:
            raise ValueError("Upload one or more COMAVI CSV files to summarize.")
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
                "### Mixed-Backend Firewall Blocked Collapse (`MixedBackendError`)\n\n"
                f"{exc}\n\n"
                "_Summarize each backend separately, or check **Override: allow mixed backends** "
                "(which suppresses `ISDS-v1` and `ISDS-v2`)._"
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
        else "N/A (not in CSV)"
    )

    banner_lines = [
        f"### Collapsed `{len(collapsed)}` Unique Variant(s) from `{len(combined_df)}` Input Row(s)",
        f"- **Detected backend(s):** `{', '.join(backends_detected)}` · **Metal-coordinating:** `{metal_display}`",
        f"- **Epistemic Firewall:** `ISDS-v1 eligible = {v1_elig}` (FoldX 5.1 apo canonical) · `ISDS-v2 eligible = {v2_elig}` (MIT `stab_ddg` `uniform_2x_adr0023`)",
    ]
    if v2_elig and "clean_max_isds_v2" in collapsed.columns:
        v2_series = pd.to_numeric(collapsed["clean_max_isds_v2"], errors="coerce").dropna()
        if len(v2_series) > 0:
            banner_lines.append(f"- **Max `clean_max_isds_v2`:** `{v2_series.max():.4f}`")
    if v1_elig and "clean_max_isds_v1" in collapsed.columns:
        v1_series = pd.to_numeric(collapsed["clean_max_isds_v1"], errors="coerce").dropna()
        if len(v1_series) > 0:
            banner_lines.append(f"- **Max `clean_max_isds_v1`:** `{v1_series.max():.4f}`")

    csv_file = _write_temp_download(collapsed.to_csv(index=False), prefix="comavi_summary_", suffix=".csv")
    md_file = _write_temp_download(
        _dataframe_to_markdown_report(collapsed), prefix="comavi_summary_", suffix=".md"
    )
    qc_df = pd.DataFrame(build_qc_and_feature_inspector_rows(collapsed.to_dict(orient="records")))

    return {
        "ok": True,
        "status_md": "\n".join(banner_lines),
        "collapsed_df": collapsed,
        "csv_file": csv_file,
        "md_file": md_file,
        "qc_inspector_df": qc_df,
    }


def get_tab4_registry_df() -> pd.DataFrame:
    """Return live backend registry table for Tab 4."""

    _ = list_backends()
    return pd.DataFrame(build_backend_registry_table())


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
):
    struct_path = uploaded_file or active_struct_path or None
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
    )
    return (
        out["summary_md"],
        out["preview_df"],
        out["csv_file"],
        out["color_default"],
        out["viewer_iframe"],
        out["run_result"],
        out["qc_inspector_df"],
    )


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
):
    ensure_open_models()
    struct_path = uploaded_file or active_struct_path or None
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
    )
    return (
        out["summary_md"],
        out["preview_df"],
        out["csv_file"],
        out["color_default"],
        out["viewer_iframe"],
        out["run_result"],
        out["qc_inspector_df"],
    )


def build_demo():
    """Construct the 4-tab Gradio 5 COMAVI v9.1 ZeroGPU Workbench."""

    import gradio as gr  # Lazy import so offline unit tests run without Gradio installed

    with gr.Blocks(title=f"COMAVI v{ENGINE_VERSION} Structural Variant Workbench") as demo:
        gr.Markdown(
            f"# COMAVI v{ENGINE_VERSION} — Structural Variant & PPI Mechanism Workbench\n"
            "**Public Open-Source Workbench (Hugging Face Spaces + ZeroGPU):** "
            "runs instant CPU geometry/QC triage (`geometry_only`) and MIT-licensed "
            "`ThermoMPNN + StaB-ddG` (ADR 0023, uniform 2× zero-intercept scale) with **`ISDS-v2`** "
            "(ADR 0024). Proprietary **FoldX 5.1** is excluded from public Spaces and available locally "
            "via `pip install 'comavi[ui]'`."
        )

        # Per-session isolated states (zero shared globals across concurrent users)
        active_struct_state = gr.State("")
        latest_tab1_state = gr.State(None)
        latest_tab2_qc_state = gr.State(None)
        workspace_state = gr.State([])

        with gr.Tabs():
            # ---------------- TAB 1 ----------------
            with gr.Tab("1. Monomer & Multimer / PPI Run"):
                with gr.Row():
                    demo_p53_btn = gr.Button("Load Demo: p53 DBD (2OCJ, holo Zn²⁺)", variant="secondary")
                    demo_1brs_btn = gr.Button("Load Demo: Barnase–Barstar PPI (1BRS)", variant="secondary")

                mode_radio = gr.Radio(
                    choices=[MODE_MONOMER, MODE_MULTIMER],
                    value=MODE_MONOMER,
                    label="Evaluation Scope",
                )

                with gr.Row():
                    with gr.Column(scale=1):
                        uniprot_box = gr.Textbox(
                            label="UniProt Accession (Monomer AlphaFold DB auto-fetch)",
                            placeholder="e.g. O60481 (ZIC3)",
                            value="",
                        )
                        struct_upload = gr.File(
                            label="Or Upload Structure (.cif / .pdb)",
                            file_types=[".cif", ".mmcif", ".pdb"],
                            type="filepath",
                        )
                        is_af_chk = gr.Checkbox(
                            label="AlphaFold model (B-factor column = pLDDT)",
                            value=True,
                        )
                    with gr.Column(scale=1):
                        gene_box = gr.Textbox(label="Gene Symbol", value="TP53")
                        variants_box = gr.Textbox(
                            label="Missense Variants (comma or newline separated)",
                            lines=3,
                            placeholder="e.g. C242S, V157F, R175H, N239Y",
                            value="",
                        )
                        with gr.Row():
                            target_chain_dd = gr.Dropdown(
                                choices=["A"],
                                value="A",
                                allow_custom_value=True,
                                label="Target Chain",
                            )
                            partner_chains_dd = gr.Dropdown(
                                choices=[],
                                value=[],
                                multiselect=True,
                                allow_custom_value=True,
                                label="Partner Chain(s) (Multimer / PPI)",
                            )

                inspect_md = gr.Markdown(
                    "_Upload a `.cif`/`.pdb` structure or click a demo button above to auto-inspect chains and metal ions._"
                )
                chains_table = gr.Dataframe(
                    value=pd.DataFrame(
                        columns=["chain_id", "polymer_type", "residue_count", "resseq_range", "mean_plddt"]
                    ),
                    label="Detected Chains",
                    interactive=False,
                )

                with gr.Row():
                    run_cpu_btn = gr.Button(
                        "Run Instant Geometry Triage (CPU · 0s GPU)",
                        variant="secondary",
                    )
                    run_gpu_btn = gr.Button(
                        "Run MIT ThermoMPNN + StaB-ddG + ISDS-v2 (ZeroGPU)",
                        variant="primary",
                    )

                tab1_summary_md = gr.Markdown("")
                tab1_results_df = gr.Dataframe(label="Variant Triage & Energetics Results", interactive=False)

                with gr.Row():
                    tab1_csv_download = gr.File(label="Download Full Results CSV")
                    add_ws_btn = gr.Button("Add Run to Tab 2 Workspace", variant="secondary")
                    ws_badge_md = gr.Markdown("Workspace: **0** queued run(s).")

                with gr.Row():
                    viewer_color_radio = gr.Radio(
                        choices=["Chain", "pLDDT"],
                        value="Chain",
                        label="3D Viewer Coloring",
                    )
                viewer_html = gr.HTML(value=wrap_3dmol_iframe(""))

            # ---------------- TAB 2 ----------------
            with gr.Tab("2. Multi-System Summary (comavi summarize)"):
                tab2_source_radio = gr.Radio(
                    choices=["In-Session Tab 1 Workspace", "Upload COMAVI CSV(s)"],
                    value="In-Session Tab 1 Workspace",
                    label="Input Source",
                )
                tab2_ws_select = gr.CheckboxGroup(
                    choices=[],
                    value=[],
                    label="Queued Tab 1 Workspace Runs",
                )
                with gr.Row():
                    clear_ws_btn = gr.Button("Clear Workspace", variant="secondary")
                tab2_csv_upload = gr.File(
                    label="Upload 1 or More COMAVI CSV Files",
                    file_count="multiple",
                    file_types=[".csv"],
                    type="filepath",
                )
                with gr.Row():
                    tab2_qc_strict_chk = gr.Checkbox(label="Strict QC gating (qc_strict)", value=True)
                    tab2_allow_mixed_chk = gr.Checkbox(
                        label="Override: allow mixed backends (suppresses ISDS-v1 and ISDS-v2)",
                        value=False,
                    )
                run_tab2_btn = gr.Button("Run Collapse Summary", variant="primary")
                tab2_status_md = gr.Markdown("")
                tab2_collapsed_df = gr.Dataframe(label="Collapsed 1-Row-Per-Variant Summary", interactive=False)
                with gr.Row():
                    tab2_csv_out = gr.File(label="Download Collapsed CSV")
                    tab2_md_out = gr.File(label="Download Markdown Report")

            # ---------------- TAB 3 ----------------
            with gr.Tab("3. QC & Metal / IDR Inspector"):
                tab3_source_radio = gr.Radio(
                    choices=["Latest Tab 1 Run", "Latest Tab 2 Collapsed Summary"],
                    value="Latest Tab 1 Run",
                    label="Inspect Source",
                )
                tab3_refresh_btn = gr.Button("Refresh QC & Metal/IDR Table", variant="secondary")
                tab3_info_md = gr.Markdown(
                    "Shows pre-flight construct/WT checks, B-factor/pLDDT gates, replicate CI status, "
                    "`metal_coordinating` + `metal_flag_source` (ADR 0022), IDR motifs, and `ISDS-v2` "
                    "signed dominant ΔΔG & metal caveat (ADR 0024)."
                )
                tab3_qc_df = gr.Dataframe(label="Per-Variant QC, Metal/IDR & ISDS-v2 Audit", interactive=False)

            # ---------------- TAB 4 ----------------
            with gr.Tab("4. Backend Registry & Validation"):
                gr.Markdown(
                    "### Energy Backend Registry & Epistemic Firewall\n"
                    "- **`stab_ddg` (Active on ZeroGPU):** MIT-licensed `ThermoMPNN` (Dieckhaus et al., PNAS 2024) + "
                    "`StaB-ddG` (Deng et al., ICML 2025), adjudicated **`O3-Scoped`** (ADR 0023, uniform 2× scale `k = 0.50`) "
                    "and **`ISDS-v2`** eligible (`I3-Scoped`, ADR 0024). Omits coordinated metal ions — always check `metal_coordinating`.\n"
                    "- **`geometry_only` (Active on CPU):** Instant 0s-GPU structure/interface/metal/IDR triage.\n"
                    "- **`foldx51` (Local Only — Excluded from Public Spaces):** Proprietary academic engine (`ISDS-v1` canonical). "
                    "Install locally via `pip install 'comavi[ui]'`."
                )
                gr.Dataframe(value=get_tab4_registry_df(), label="Registered COMAVI Backends", interactive=False)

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
            insp = inspect_structure_for_gradio(file_path)
            p_chains = insp["protein_chains"] or ["A"]
            return (
                file_path or "",
                gr.update(choices=p_chains, value=insp["default_target"]),
                gr.update(choices=p_chains, value=insp["default_partners"]),
                insp["summary_md"],
                insp["chains_df"],
            )

        struct_upload.change(
            fn=_on_upload_inspect,
            inputs=[struct_upload],
            outputs=[active_struct_state, target_chain_dd, partner_chains_dd, inspect_md, chains_table],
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

        viewer_color_radio.change(
            fn=lambda run_res, col: render_run_3dmol_iframe(run_res, color_choice=col),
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
            return [], "Workspace cleared (**0** queued runs).", gr.update(choices=[], value=[])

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
                res["collapsed_df"],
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
            outputs=[
                tab2_status_md,
                tab2_collapsed_df,
                tab2_csv_out,
                tab2_md_out,
                latest_tab2_qc_state,
            ],
        )

        def _on_refresh_tab3(src_choice, latest_t1, latest_t2_df):
            if src_choice == "Latest Tab 2 Collapsed Summary":
                if isinstance(latest_t2_df, pd.DataFrame) and len(latest_t2_df) > 0:
                    return latest_t2_df
                return pd.DataFrame()
            if isinstance(latest_t1, dict) and latest_t1.get("qc_inspector_rows"):
                return pd.DataFrame(latest_t1["qc_inspector_rows"])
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
