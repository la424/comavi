"""Optional local Streamlit GUI for COMAVI v9 (install with `pip install 'comavi[ui]'`)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

from .app import (
    UI_INSTALL_HINT,
    build_backend_registry_table,
    build_qc_and_feature_inspector_rows,
    combine_summary_frames,
    detect_sidecar_open_ddg_python,
    format_tab1_multimer_preview_dataframe,
    format_tab1_preview_dataframe,
    is_spaces_mode,
    parse_variant_list_text,
    run_monomer_triage_for_ui,
    run_multimer_triage_for_ui,
    summarize_uploaded_results_for_ui,
)
from .demos import DemoPreset, list_demo_presets, load_demo_preset
from .viewer3d import SUPPORTED_METAL_RESNAMES, build_3dmol_html


def is_streamlit_available() -> bool:
    """Return True if optional `streamlit` dependency is installed without importing it."""

    return importlib.util.find_spec("streamlit") is not None


def get_ui_app_path() -> Path:
    """Return the absolute path to the COMAVI Streamlit entry-point script."""

    return Path(__file__).resolve().parent / "app.py"


def build_streamlit_launch_command(
    *,
    port: int = 8501,
    headless: bool = False,
    python_executable: str | None = None,
) -> list[str]:
    """Construct the subprocess command used by `comavi ui` to launch Streamlit."""

    py = python_executable or sys.executable
    cmd = [
        py,
        "-m",
        "streamlit",
        "run",
        str(get_ui_app_path()),
        "--server.port",
        str(int(port)),
    ]
    if headless:
        cmd.extend(["--server.headless", "true"])
    return cmd


__all__ = [
    "DemoPreset",
    "SUPPORTED_METAL_RESNAMES",
    "UI_INSTALL_HINT",
    "build_3dmol_html",
    "build_backend_registry_table",
    "build_qc_and_feature_inspector_rows",
    "build_streamlit_launch_command",
    "combine_summary_frames",
    "detect_sidecar_open_ddg_python",
    "format_tab1_multimer_preview_dataframe",
    "format_tab1_preview_dataframe",
    "get_ui_app_path",
    "is_spaces_mode",
    "is_streamlit_available",
    "list_demo_presets",
    "load_demo_preset",
    "parse_variant_list_text",
    "run_monomer_triage_for_ui",
    "run_multimer_triage_for_ui",
    "summarize_uploaded_results_for_ui",
]
