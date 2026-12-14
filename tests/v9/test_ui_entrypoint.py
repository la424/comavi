"""Offline unit tests for COMAVI v9 PR-3: optional local Streamlit UI (`comavi ui`)."""

from __future__ import annotations

import io
import json
import os
import runpy
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from comavi.backends import MissingBackendDependencyError, StaBddGBackend, resolve_models_dir
from comavi.cli import main as cli_main
from comavi.monomer import AFDBFetchResult, MONOMER_SCOPE_INTERPRETATION, validate_uniprot_accession
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui import (
    SUPPORTED_METAL_RESNAMES,
    UI_INSTALL_HINT,
    build_3dmol_html,
    build_backend_registry_table,
    build_qc_and_feature_inspector_rows,
    build_streamlit_launch_command,
    combine_summary_frames,
    detect_sidecar_open_ddg_python,
    format_tab1_preview_dataframe,
    get_ui_app_path,
    is_spaces_mode,
    is_streamlit_available,
    list_demo_presets,
    load_demo_preset,
    parse_variant_list_text,
    run_monomer_triage_for_ui,
    run_multimer_triage_for_ui,
    summarize_uploaded_results_for_ui,
)
from comavi.version import ENGINE_VERSION

_ZIC3_UNIPROT_FIXTURE = {
    "primaryAccession": "O60481",
    "features": [
        {
            "type": "Zinc finger",
            "description": "C2H2-type 1",
            "location": {"start": {"value": 250}, "end": {"value": 285}},
        },
        {
            "type": "Binding site",
            "description": "Zn(2+)",
            "ligand": {"name": "Zn(2+)"},
            "location": {"start": {"value": 253}, "end": {"value": 253}},
        },
        {
            "type": "Motif",
            "description": "Nuclear localization signal",
            "location": {"start": {"value": 95}, "end": {"value": 110}},
        },
    ],
}


def _write_ui_test_pdb(path: Path) -> Path:
    """Create a minimal PDB with ordered C253 (pLDDT 91.2) and disordered S100 (pLDDT 38.0)."""

    lines = [
        "ATOM      1  N   SER A 100       0.000   0.000   0.000  1.00 38.00           N",
        "ATOM      2  CA  SER A 100       1.450   0.000   0.000  1.00 38.00           C",
        "ATOM      3  CB  SER A 100       2.000   1.350   0.000  1.00 38.00           C",
        "ATOM      4  OG  SER A 100       1.250   2.350   0.000  1.00 38.00           O",
        "ATOM      5  N   CYS A 253       6.000   0.000   0.000  1.00 91.20           N",
        "ATOM      6  CA  CYS A 253       7.450   0.000   0.000  1.00 91.20           C",
        "ATOM      7  CB  CYS A 253       8.100   1.350   0.000  1.00 91.20           C",
        "ATOM      8  SG  CYS A 253       7.200   2.800   0.000  1.00 91.20           S",
        "TER",
        "END",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


class TestUIHelpersAndCLI(unittest.TestCase):
    """Tests for PR-3 UI helper functions, Tab 1-4 data builders, and `comavi ui` CLI."""

    def test_version_and_optional_ui_extra_declared(self) -> None:
        self.assertEqual(ENGINE_VERSION, "9.1.0b2")
        pyproject = Path(__file__).resolve().parents[2] / "pyproject.toml"
        text = pyproject.read_text(encoding="utf-8")
        self.assertIn('version = "9.1.0b2"', text)
        self.assertIn('requires-python = ">=3.10"', text)
        self.assertIn("demo_data/*.pdb", text)
        self.assertIn("ui = [", text)
        self.assertIn('"streamlit>=1.36,<2"', text)
        self.assertTrue(get_ui_app_path().is_file())

    def test_parse_variant_list_text(self) -> None:
        parsed = parse_variant_list_text("C253S, p.H281Y;\nZIC3:S100P", default_gene="ZIC3")
        self.assertEqual(len(parsed), 3)
        self.assertEqual(parsed[0]["variant"], "C253S")
        self.assertEqual(parsed[0]["gene"], "ZIC3")
        self.assertEqual(parsed[1]["variant"], "H281Y")
        self.assertEqual(parsed[2]["position"], 100)

        with self.assertRaises(ValueError):
            parse_variant_list_text("")
        with self.assertRaises(ValueError):
            parse_variant_list_text("not_a_variant")
        with self.assertRaises(ValueError):
            parse_variant_list_text("C253C")

    def test_tab1_monomer_triage_and_tab3_qc_inspector(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_ui_test_pdb(root / "zic3_test.pdb")
            feat_path = root / "O60481.json"
            feat_path.write_text(json.dumps(_ZIC3_UNIPROT_FIXTURE), encoding="utf-8")

            res = run_monomer_triage_for_ui(
                variants_text="C253S, S100P",
                gene_name="ZIC3",
                uniprot_id="O60481",
                structure_path=pdb,
                chain_id="A",
                backend_name="geometry_only",
                offline=True,
                feature_json=feat_path,
            )
            self.assertEqual(res["evaluation_scope"], "monomer_only")
            self.assertFalse(res["ppi_interfaces_evaluated"])
            self.assertIn("NOT evaluated", res["scope_banner"])
            self.assertEqual(res["backend_name"], "geometry_only")
            self.assertEqual(res["validation_status"], "triage_only")
            self.assertEqual(res["structure_fmt"], "pdb")
            self.assertIn("ATOM", res["structure_text"])
            self.assertEqual(len(res["highlight_residues"]), 2)
            self.assertEqual(len(res["records"]), 2)

            qc_rows = {r["variant"]: r for r in res["qc_inspector_rows"]}
            self.assertTrue(qc_rows["C253S"]["metal_coordinating"])
            self.assertEqual(qc_rows["C253S"]["overall_qc"], "pass")
            self.assertTrue(qc_rows["S100P"]["disordered_idr_motif_flag"])
            self.assertIn("Nuclear localization signal", qc_rows["S100P"]["idr_functional_motifs"])

            # Experimental stab_ddg backend raises MissingBackendDependencyError cleanly without torch
            with patch.object(StaBddGBackend, "is_torch_available", return_value=False):
                with self.assertRaises(MissingBackendDependencyError):
                    run_monomer_triage_for_ui(
                        variants_text="C253S",
                        gene_name="ZIC3",
                        structure_path=pdb,
                        chain_id="A",
                        backend_name="stab_ddg",
                        offline=True,
                    )

    def test_tab2_summarize_and_tab4_backend_registry(self) -> None:
        raw_df = pd.DataFrame(
            [
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_ctnnb1",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "comavi_score": 8.4,
                    "best_plddt": 84.5,
                    "wt_interaction_energy": -14.2,
                    "ddg_binding": -12.06,
                    "ddg_binding_sd": 0.30,
                    "isds_v1": 0.888,
                    "isds_dominant_axis": "binding",
                    "metal_coordinating": False,
                },
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_rock2",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "comavi_score": 8.1,
                    "best_plddt": 82.0,
                    "wt_interaction_energy": 2607.92,
                    "ddg_binding": -18.50,
                    "ddg_binding_sd": 0.40,
                    "isds_v1": 0.933,
                    "isds_dominant_axis": "binding",
                    "metal_coordinating": False,
                },
            ]
        )
        strict_summary = summarize_uploaded_results_for_ui(raw_df, qc_strict=True)
        self.assertEqual(strict_summary["n_input_rows"], 2)
        self.assertEqual(strict_summary["n_variants"], 1)
        self.assertEqual(strict_summary["n_qc_flagged"], 1)
        self.assertEqual(strict_summary["energy_backend"], "legacy_unspecified")
        self.assertTrue(strict_summary["isds_v1_eligible"])
        self.assertAlmostEqual(strict_summary["records"][0]["clean_max_isds_v1"], 0.888, places=4)
        self.assertIn("partner_breakdown", strict_summary["csv_text"])
        self.assertIn("G35V", strict_summary["markdown_text"])
        self.assertEqual(strict_summary["qc_inspector_rows"][0]["overall_qc"], "fail")

        # Tab 2 mixed-backend guardrail raises MixedBackendError by default and suppresses ISDS-v1 on override
        mixed_df = raw_df.copy()
        mixed_df["energy_backend"] = ["foldx51", "stab_ddg"]
        with self.assertRaises(MixedBackendError):
            summarize_uploaded_results_for_ui(mixed_df, qc_strict=True)
        overridden_ui = summarize_uploaded_results_for_ui(
            mixed_df, qc_strict=True, allow_mixed_backends=True
        )
        self.assertEqual(overridden_ui["energy_backend"], "mixed")
        self.assertFalse(overridden_ui["isds_v1_eligible"])
        self.assertIsNone(overridden_ui["records"][0]["clean_max_isds_v1"])
        self.assertIn("mixed_backend_override", overridden_ui["records"][0]["qc_flags"])

        # Tab 4 backend registry
        reg_rows = build_backend_registry_table()
        by_name = {r["backend"]: r for r in reg_rows}
        self.assertEqual(set(by_name.keys()), {"foldx51", "geometry_only", "stab_ddg"})
        self.assertEqual(by_name["foldx51"]["validation_status"], "validated_canonical")
        self.assertEqual(by_name["foldx51"]["license_type"], "proprietary_academic")
        self.assertEqual(by_name["geometry_only"]["validation_status"], "triage_only")
        self.assertEqual(by_name["geometry_only"]["license_type"], "open")
        self.assertEqual(by_name["stab_ddg"]["validation_status"], "validated_open_alternative")
        self.assertEqual(by_name["stab_ddg"]["license_type"], "MIT")
        self.assertIn("ADR 0023", by_name["stab_ddg"]["usage_guidance"])
        self.assertIn("uniform 2x", by_name["stab_ddg"]["usage_guidance"])
        self.assertIn("metal_coordinating", by_name["stab_ddg"]["usage_guidance"])

    def test_cli_ui_help_missing_streamlit_guard_and_launch_command(self) -> None:
        # 1. `--help` documents `--port` and exits cleanly
        out_help = io.StringIO()
        with redirect_stdout(out_help):
            with self.assertRaises(SystemExit) as cm:
                cli_main(["ui", "--help"])
        self.assertEqual(cm.exception.code, 0)
        self.assertIn("--port", out_help.getvalue())

        # 2. Missing streamlit returns exit code 2 with clear install hint
        err_buf = io.StringIO()
        with patch("comavi.ui.is_streamlit_available", return_value=False):
            with redirect_stderr(err_buf):
                rc = cli_main(["ui", "--port", "8501"])
        self.assertEqual(rc, 2)
        self.assertIn("pip install 'comavi[ui]'", err_buf.getvalue())
        self.assertEqual(UI_INSTALL_HINT.strip(), err_buf.getvalue().strip())

        # 3. Launch command builder & mocked subprocess launch when streamlit is available
        cmd = build_streamlit_launch_command(port=8509, headless=True)
        self.assertIn("streamlit", cmd)
        self.assertIn("run", cmd)
        self.assertIn("8509", cmd)
        self.assertIn("--server.headless", cmd)

        fake_proc = subprocess.CompletedProcess(args=cmd, returncode=0)
        with (
            patch("comavi.ui.is_streamlit_available", return_value=True),
            patch("subprocess.run", return_value=fake_proc) as mock_run,
        ):
            rc_ok = cli_main(["ui", "--port", "8505"])
        self.assertEqual(rc_ok, 0)
        called_cmd = mock_run.call_args[0][0]
        self.assertIn("--server.port", called_cmd)
        self.assertEqual(called_cmd[called_cmd.index("--server.port") + 1], "8505")

    def test_3dmol_html_builder_pdb_cif_highlights_metals_and_color_modes(self) -> None:
        pdb_text = (
            'HEADER    TEST `BACKTICK` "QUOTE" </script>\n'
            "ATOM      1  CA  CYS A 253       7.450   0.000   0.000  1.00 91.20           C\n"
            "HETATM    2 ZN    ZN A 501       9.200   0.000   0.000  1.00 95.00          ZN\n"
            "END\n"
        )
        html_plddt = build_3dmol_html(
            pdb_text,
            fmt="pdb",
            chain_id="A",
            highlight_residues=[{"position": 253, "label": "C253S", "chain_id": "A"}],
            interface_residues=[260, {"position": 265, "chain_id": "B"}],
            color_by="plddt",
            width=720,
            height=460,
        )
        # Safe JSON escaping prevents </script> injection and embeds coordinates cleanly
        self.assertNotIn("</script>\\n", html_plddt)
        self.assertIn("<\\/script>", html_plddt)
        self.assertIn('"pdb"', html_plddt)
        self.assertIn('"C253S"', html_plddt)
        self.assertIn('"resi": 253', html_plddt)
        # Red mutated sticks/spheres, cyan interface sticks, gold metal spheres (radius: 1.2)
        self.assertIn("#DC2626", html_plddt)
        self.assertIn("#06B6D4", html_plddt)
        self.assertIn("#D97706", html_plddt)
        self.assertIn("radius: 1.2", html_plddt)
        for metal in SUPPORTED_METAL_RESNAMES:
            self.assertIn(f'"{metal}"', html_plddt)
        # AlphaFold pLDDT 4-band colors + offline fallback notice + responsive full width & auto-zoom
        self.assertIn("#0053D6", html_plddt)
        self.assertIn("#65CBF3", html_plddt)
        self.assertIn("#FFDB13", html_plddt)
        self.assertIn("#FF7D45", html_plddt)
        self.assertIn("3Dmol.js viewer unavailable offline", html_plddt)
        self.assertIn(".comavi-viewer-wrap { width: 100%;", html_plddt)
        self.assertIn('window.addEventListener("resize"', html_plddt)
        self.assertIn("viewer.zoomTo({ chain: chainId, resi: resiList }", html_plddt)
        self.assertIn("viewer.zoom(0.85);", html_plddt)
        self.assertIn("Zoom to mutations", html_plddt)
        self.assertIn("Reset full view", html_plddt)

        # mmCIF format + chain color mode
        cif_text = "data_test\n_atom_site.group_PDB ATOM\n"
        html_chain = build_3dmol_html(
            cif_text,
            fmt="mmcif",
            chain_id="A",
            highlight_residues=[(253, "C253S")],
            color_by="chain",
        )
        self.assertIn('"cif"', html_chain)
        self.assertIn('"chain"', html_chain)
        self.assertIn('colorscheme: "chain"', html_chain)
        self.assertIn('"C253S"', html_chain)

        # Validation guards
        with self.assertRaises(ValueError):
            build_3dmol_html("", fmt="pdb")
        with self.assertRaises(ValueError):
            build_3dmol_html(pdb_text, fmt="xyz")
        with self.assertRaises(ValueError):
            build_3dmol_html(pdb_text, fmt="pdb", color_by="invalid_mode")

    def test_sidecar_open_ddg_python_env_discovery(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fake_py = Path(tmp) / "python"
            fake_py.write_text("#!/bin/sh\n", encoding="utf-8")
            with patch.dict(os.environ, {"COMAVI_OPEN_DDG_PYTHON": str(fake_py)}):
                self.assertEqual(detect_sidecar_open_ddg_python(), str(fake_py))

    def test_ui_app_standalone_script_execution_no_relative_imports(self) -> None:
        # Mimics `streamlit run src/comavi/ui/app.py` where __package__ is None
        ns = runpy.run_path(str(get_ui_app_path()), run_name="__not_main__")
        self.assertIn(ns.get("__package__"), (None, ""))
        self.assertTrue(callable(ns.get("render_app")))
        self.assertTrue(callable(ns.get("run_monomer_triage_for_ui")))
        self.assertTrue(callable(ns.get("build_3dmol_html")))

    def test_tab1_uniprot_autofetch_real_afdb_result_and_3dmol_e2e(self) -> None:
        self.assertIn("FoldX 5.1 or MIT ThermoMPNN/StaB-ddG", MONOMER_SCOPE_INTERPRETATION)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_ui_test_pdb(root / "AF-O60481-F1.pdb")
            feat_path = root / "O60481.json"
            feat_path.write_text(json.dumps(_ZIC3_UNIPROT_FIXTURE), encoding="utf-8")

            real_fetch = AFDBFetchResult(
                uniprot_id="O60481",
                cif_path=pdb,
                sha256="deadbeef",
                from_cache=True,
                source_url="https://alphafold.ebi.ac.uk/files/AF-O60481-F1-model_v4.cif",
            )
            # Verify compatibility alias on real AFDBFetchResult
            self.assertEqual(real_fetch.structure_path, pdb)
            self.assertEqual(real_fetch.source, "cache")

            with patch("comavi.ui.app.fetch_alphafold_monomer", return_value=real_fetch):
                res = run_monomer_triage_for_ui(
                    variants_text="C253S, S100P",
                    gene_name="ZIC3",
                    uniprot_id="O60481",
                    structure_path=None,  # exercises UniProt auto-fetch branch!
                    chain_id="A",
                    backend_name="geometry_only",
                    offline=True,
                    feature_json=feat_path,
                )
            self.assertIn("cache", res["fetch_note"])
            self.assertIn("AF-O60481-F1.pdb", res["fetch_note"])
            self.assertEqual(len(res["records"]), 2)
            html = build_3dmol_html(
                res["structure_text"],
                fmt=res["structure_fmt"],
                chain_id=res["chain_id"],
                highlight_residues=res["highlight_residues"],
                color_by="plddt",
            )
            self.assertIn('"C253S"', html)
            self.assertIn('"S100P"', html)

    def test_uniprot_accession_leading_zero_guard(self) -> None:
        self.assertEqual(validate_uniprot_accession(" o60481 "), "O60481")
        with self.assertRaises(ValueError) as ctx_zero:
            validate_uniprot_accession("060481")
        self.assertIn("O60481", str(ctx_zero.exception))
        self.assertIn("start with a letter", str(ctx_zero.exception))
        with self.assertRaises(ValueError):
            validate_uniprot_accession("BAD")

    def test_tab1_preview_ordering_and_tab2_missing_metal_metric(self) -> None:
        # Tab 1 preview puts high-signal columns first and drops all-None multimer & scope_interpretation cols
        stab_rows = [
            {
                "scope_interpretation": "Monomer-only evaluation...",
                "complex_fold_ddg": None,
                "complex_fold_sd": None,
                "binding_ddg": None,
                "binding_sd": None,
                "variant_id": "ZIC3_H286R",
                "plddt": 72.5,
                "monomer_ddg": 3.1014,
                "raw_ddg": 1.5507,
                "calibrated_ddg": 3.1014,
                "metal_coordinating": True,
                "metal_flag_source": "apo_cys_his_cluster",
                "idr_functional_motifs": "",
                "status": "ok",
            }
        ]
        prev = format_tab1_preview_dataframe(stab_rows, backend_name="stab_ddg")
        self.assertNotIn("scope_interpretation", prev.columns)
        self.assertNotIn("complex_fold_ddg", prev.columns)
        self.assertNotIn("binding_ddg", prev.columns)
        self.assertEqual(
            list(prev.columns[:9]),
            [
                "variant_id",
                "plddt",
                "monomer_ddg",
                "raw_ddg",
                "calibrated_ddg",
                "metal_coordinating",
                "metal_flag_source",
                "idr_functional_motifs",
                "status",
            ],
        )

        # Tab 2 metric reports "N/A (not in CSV)" when metal_coordinating column is absent vs integer when present
        legacy_no_metal = pd.DataFrame(
            [
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_ctnnb1",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "best_plddt": 84.5,
                    "ddg_binding": -12.06,
                    "ddg_binding_sd": 0.30,
                    "isds_v1": 0.888,
                    "isds_dominant_axis": "binding",
                }
            ]
        )
        summ_no_metal = summarize_uploaded_results_for_ui(legacy_no_metal, qc_strict=True)
        self.assertFalse(summ_no_metal["has_metal_coordinating_column"])
        self.assertEqual(summ_no_metal["metal_metric_display"], "N/A (not in CSV)")

        with_metal = legacy_no_metal.copy()
        with_metal["metal_coordinating"] = [True]
        summ_with_metal = summarize_uploaded_results_for_ui(with_metal, qc_strict=True)
        self.assertTrue(summ_with_metal["has_metal_coordinating_column"])
        self.assertEqual(summ_with_metal["metal_metric_display"], 1)

    def test_bundled_demo_presets_and_multi_run_workspace_collapse(self) -> None:
        # 1. Demo preset descriptors & compact total size (< 350 KB)
        all_demos = list_demo_presets()
        self.assertEqual(len(all_demos), 2)
        self.assertEqual(len(list_demo_presets("monomer")), 1)
        self.assertEqual(len(list_demo_presets("multimer")), 1)

        p53_demo = load_demo_preset("p53_2ocj_monomer")
        brs_demo = load_demo_preset("barnase_barstar_1brs_multimer")
        total_bytes = p53_demo.structure_path.stat().st_size + brs_demo.structure_path.stat().st_size
        self.assertLess(total_bytes, 350 * 1024)

        # 2. 2OCJ Monomer demo end-to-end (geometry_only) -> C242S triggers hetatm_direct metal flag
        m_res = run_monomer_triage_for_ui(
            variants_text=p53_demo.variants_text,
            gene_name=p53_demo.gene,
            structure_path=p53_demo.structure_path,
            chain_id=p53_demo.target_chain,
            backend_name="geometry_only",
            is_alphafold=p53_demo.is_alphafold,
            offline=True,
        )
        m_by_v = {r["variant"]: r for r in m_res["records"]}
        self.assertEqual(set(m_by_v.keys()), {"C242S", "V157F", "R175H", "N239Y"})
        self.assertTrue(m_by_v["C242S"]["metal_coordinating"])
        self.assertEqual(m_by_v["C242S"]["metal_flag_source"], "hetatm_direct")

        # 3. 1BRS Multimer demo end-to-end (geometry_only) -> H102L is_interface + cyan viewer3d contacts
        mm_res = run_multimer_triage_for_ui(
            structure_path=brs_demo.structure_path,
            target_chain=brs_demo.target_chain,
            partner_chains=list(brs_demo.partner_chains),
            variants_text=brs_demo.variants_text,
            gene_name=brs_demo.gene,
            system_name=brs_demo.system_name,
            backend_name="geometry_only",
            is_alphafold=brs_demo.is_alphafold,
            offline=True,
        )
        mm_by_v = {r["variant"]: r for r in mm_res["records"]}
        self.assertTrue(mm_by_v["H102L"]["is_interface"])
        self.assertGreater(mm_by_v["H102L"]["inter_contacts"], 0)
        self.assertFalse(mm_by_v["D54A"]["is_interface"])
        html = build_3dmol_html(
            mm_res["structure_text"],
            fmt=mm_res["structure_fmt"],
            chain_id=mm_res["target_chain"],
            partner_chains=mm_res["partner_chains"],
            highlight_residues=mm_res["highlight_residues"],
            interface_residues=mm_res["interface_residues_by_chain"],
            color_by="chain",
        )
        self.assertIn("Zoom to PPI interface", html)
        self.assertIn("#06B6D4", html)  # cyan interface sticks

        # 4. combine_summary_frames + collapse_variant_results (same backend OK; mixed fails closed)
        df_m = pd.DataFrame(m_res["records"])
        df_mm = pd.read_csv(io.StringIO(mm_res["csv_text"]))
        combined_same = combine_summary_frames([df_m, df_mm])
        self.assertEqual(len(combined_same), len(df_m) + len(df_mm))
        collapsed_same = collapse_variant_results(combined_same, qc_strict=True)
        self.assertEqual(len(collapsed_same), 7)
        self.assertEqual(collapsed_same.iloc[0]["energy_backend"], "geometry_only")
        self.assertFalse(bool(collapsed_same["isds_v1_eligible"].any()))
        self.assertFalse(bool(collapsed_same["isds_v2_eligible"].any()))
        # Regression: metal_flag_source survives collapse_variant_results -> Tab 3 inspector
        c242_col = collapsed_same[collapsed_same["variant"] == "C242S"].iloc[0]
        self.assertTrue(bool(c242_col["metal_coordinating"]))
        self.assertEqual(c242_col["metal_flag_source"], "hetatm_direct")
        insp_col = build_qc_and_feature_inspector_rows(collapsed_same.to_dict(orient="records"))
        c242_insp = [r for r in insp_col if r["variant"] == "C242S"][0]
        self.assertEqual(c242_insp["metal_flag_source"], "hetatm_direct")

        df_stab = df_mm.copy()
        df_stab["energy_backend"] = "stab_ddg"
        df_stab["calibration_mode"] = "uniform_2x_adr0023"
        df_stab["isds_v2_eligible"] = True
        df_stab["isds_v2"] = 0.62
        combined_mixed = combine_summary_frames([df_m, df_stab])
        with self.assertRaises(MixedBackendError):
            collapse_variant_results(combined_mixed, qc_strict=True)
        collapsed_override = collapse_variant_results(
            combined_mixed, qc_strict=True, allow_mixed_backends=True
        )
        self.assertTrue(collapsed_override["clean_max_isds_v1"].isna().all())
        self.assertTrue(collapsed_override["clean_max_isds_v2"].isna().all())

        # Tab 4 backend registry surfaces ISDS-v1 vs ISDS-v2 eligibility cleanly
        reg = {r["backend"]: r for r in build_backend_registry_table()}
        self.assertIn("ISDS-v1", reg["foldx51"]["isds_eligibility"])
        self.assertIn("ISDS-v2", reg["stab_ddg"]["isds_eligibility"])
        self.assertIn("ADR 0024", reg["stab_ddg"]["usage_guidance"])

        # Tab 3 inspector includes ISDS-v2 fields when present
        insp_rows = build_qc_and_feature_inspector_rows(df_stab.to_dict(orient="records"))
        self.assertIn("isds_v2", insp_rows[0])
        self.assertIn("isds_v2_metal_caveat", insp_rows[0])

    def test_streamlit_apptest_renders_all_four_tabs_cleanly(self) -> None:
        if not is_streamlit_available():
            self.skipTest("optional streamlit extra not installed in this environment")
        from streamlit.testing.v1 import AppTest

        at = AppTest.from_file(str(get_ui_app_path())).run(timeout=25)
        self.assertEqual(len(at.exception), 0, f"Unexpected AppTest exception: {at.exception}")
        self.assertEqual(len(at.tabs), 4)

        # Click Monomer demo preset button (2OCJ p53 DBD) -> pre-fills TP53 + 2OCJ path cleanly
        at.button(key="comavi_btn_demo_monomer").click().run(timeout=25)
        self.assertEqual(len(at.exception), 0, f"Monomer demo click failed: {at.exception}")
        self.assertEqual(at.session_state["comavi_mono_gene"], "TP53")
        self.assertIn("C242S", at.session_state["comavi_mono_variants"])

        # Switch Tab 1 to Multimer mode & click Barnase-Barstar (1BRS) demo button
        at.radio(key="comavi_tab1_mode").set_value("multimer").run(timeout=25)
        self.assertEqual(len(at.exception), 0, f"Multimer mode switch failed: {at.exception}")
        at.button(key="comavi_btn_demo_multimer").click().run(timeout=25)
        self.assertEqual(len(at.exception), 0, f"Multimer demo click failed: {at.exception}")
        self.assertEqual(at.session_state["comavi_mm_gene"], "BARNASE")
        self.assertEqual(at.session_state["comavi_mm_target"], "A")
        self.assertEqual(list(at.session_state["comavi_mm_partners"]), ["D"])

        # Switch Tab 2 source toggle to workspace mode cleanly
        at.radio(key="comavi_tab2_source").set_value("workspace").run(timeout=25)
        self.assertEqual(len(at.exception), 0, f"Tab 2 workspace switch failed: {at.exception}")

    def test_spaces_mode_models_dir_and_deploy_scaffold_contracts(self) -> None:
        # 1. COMAVI_MODELS_DIR resolution & StaBddGBackend single-env COMAVI_OPEN_DDG_PYTHON support
        with tempfile.TemporaryDirectory() as tmp:
            custom_models = Path(tmp) / "opt_models"
            fake_py = Path(tmp) / "python_bin"
            fake_py.write_text("#!/bin/sh\n", encoding="utf-8")
            with patch.dict(
                os.environ,
                {
                    "COMAVI_MODELS_DIR": str(custom_models),
                    "COMAVI_OPEN_DDG_PYTHON": str(fake_py),
                    "COMAVI_SPACES_MODE": "1",
                },
                clear=False,
            ):
                self.assertEqual(resolve_models_dir(), custom_models)
                self.assertTrue(is_spaces_mode())
                self.assertEqual(detect_sidecar_open_ddg_python(), str(fake_py))
                be = StaBddGBackend()
                self.assertEqual(be.models_dir, custom_models)
                self.assertEqual(be.python_executable, str(fake_py))

        # 2. Deploy scaffold contracts (Option A Open-MIT, port 7860, UID 1000, zero FoldX)
        repo_root = Path(__file__).resolve().parents[2]
        dockerfile = (repo_root / "deploy" / "spaces" / "Dockerfile").read_text(encoding="utf-8")
        self.assertIn("ARG INSTALL_OPEN_DDG=1", dockerfile)
        self.assertIn("useradd -m -u 1000 user", dockerfile)
        self.assertIn("EXPOSE 7860", dockerfile)
        self.assertIn("COMAVI_MODELS_DIR=/opt/comavi-models", dockerfile)
        self.assertIn("COMAVI_OPEN_DDG_PYTHON=/usr/local/bin/python", dockerfile)
        self.assertIn("COMAVI_SPACES_MODE=1", dockerfile)
        self.assertIn("/_stcore/health", dockerfile)
        self.assertIn("download.pytorch.org/whl/cpu", dockerfile)
        self.assertIn("thermoMPNN_default.pt", dockerfile)
        self.assertIn("stability_finetuned.pt", dockerfile)
        self.assertIn("stabddg.pt", dockerfile)
        self.assertNotIn("foldx_20270131", dockerfile)
        self.assertNotIn("rotabase.txt", dockerfile)

        readme = (repo_root / "deploy" / "spaces" / "README.md").read_text(encoding="utf-8")
        self.assertIn("title: COMAVI v9.1 Structural Variant Workbench", readme)
        self.assertIn("sdk: docker", readme)
        self.assertIn("app_port: 7860", readme)
        self.assertIn("license: mit", readme)
        self.assertIn("suggested_hardware: cpu-basic", readme)

        export_sh = repo_root / "deploy" / "spaces" / "export_hf_space.sh"
        self.assertTrue(export_sh.is_file())

        # 3. COMAVI_SPACES_MODE=1 AppTest renders public open-source workbench banner cleanly
        if is_streamlit_available():
            from streamlit.testing.v1 import AppTest

            with patch.dict(os.environ, {"COMAVI_SPACES_MODE": "1"}, clear=False):
                at = AppTest.from_file(str(get_ui_app_path())).run(timeout=25)
                self.assertEqual(len(at.exception), 0, f"Spaces mode AppTest failed: {at.exception}")
                info_texts = [el.value for el in at.info]
                self.assertTrue(
                    any("Public Open-Source Workbench" in txt for txt in info_texts),
                    f"Expected Public Open-Source Workbench banner in {info_texts}",
                )

    def test_gradio_zerogpu_space_contracts_and_pure_helpers(self) -> None:
        import ast
        import importlib.util

        repo_root = Path(__file__).resolve().parents[2]
        space_dir = repo_root / "deploy" / "spaces_gradio"
        app_py = space_dir / "app.py"
        readme_md = space_dir / "README.md"
        reqs_txt = space_dir / "requirements.txt"
        export_sh = space_dir / "export_hf_gradio_space.sh"

        for p in (app_py, readme_md, reqs_txt, export_sh):
            self.assertTrue(p.is_file(), f"Missing Gradio Space file: {p}")
        self.assertFalse(
            (space_dir / "packages.txt").exists(),
            "Redundant packages.txt should be omitted so HF Spaces skips apt-get",
        )

        # 1. Static / AST checks on app.py (ZeroGPU import ordering, @spaces.GPU, iframe srcdoc, zero FoldX binary)
        src_text = app_py.read_text(encoding="utf-8")
        tree = ast.parse(src_text)

        spaces_import_line = None
        torch_import_line = None
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    if alias.name == "spaces" and spaces_import_line is None:
                        spaces_import_line = node.lineno
                    if alias.name == "torch" and torch_import_line is None:
                        torch_import_line = node.lineno
            elif isinstance(node, ast.ImportFrom) and node.module:
                if node.module.split(".")[0] == "torch" and torch_import_line is None:
                    torch_import_line = node.lineno

        self.assertIsNotNone(spaces_import_line, "deploy/spaces_gradio/app.py must import `spaces` at top")
        if torch_import_line is not None:
            self.assertLess(spaces_import_line, torch_import_line)
        self.assertIn("@spaces.GPU", src_text)
        # Verify zero AST references to `torch.cuda` anywhere in executable code
        cuda_attr_hits = [
            node.lineno
            for node in ast.walk(tree)
            if isinstance(node, ast.Attribute)
            and node.attr == "cuda"
            and isinstance(node.value, ast.Name)
            and node.value.id == "torch"
        ]
        self.assertEqual(cuda_attr_hits, [], f"Unexpected torch.cuda reference at lines {cuda_attr_hits}")
        self.assertIn("<iframe", src_text)
        self.assertIn("srcdoc=", src_text)
        self.assertNotIn("foldx_20270131", src_text)
        self.assertNotIn("foldx_binary", src_text)
        self.assertNotIn("rotabase.txt", src_text)

        # 2. README.md and requirements.txt contracts
        readme_text = readme_md.read_text(encoding="utf-8")
        self.assertIn("colorTo: green", readme_text)
        self.assertIn("sdk: gradio", readme_text)
        self.assertIn("app_file: app.py", readme_text)
        self.assertIn("suggested_hardware: zero-a10g", readme_text)
        self.assertIn("license: mit", readme_text)
        short_desc_lines = [
            ln.split(":", 1)[1].strip()
            for ln in readme_text.splitlines()
            if ln.startswith("short_description:")
        ]
        self.assertEqual(len(short_desc_lines), 1)
        self.assertLessEqual(len(short_desc_lines[0]), 60)

        req_lines = [
            ln.strip().lower()
            for ln in reqs_txt.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]
        self.assertTrue(any("comavi" in ln for ln in req_lines))
        for forbidden in ("torch", "spaces", "gradio"):
            self.assertFalse(
                any(ln == forbidden or ln.startswith(f"{forbidden}==") or ln.startswith(f"{forbidden}>=") for ln in req_lines),
                f"requirements.txt must omit HF ZeroGPU preinstalled package {forbidden!r}",
            )

        # 3. Direct offline Python tests of pure helpers (zero gradio/spaces dependency required)
        spec = importlib.util.spec_from_file_location("comavi_gradio_space_app", app_py)
        self.assertIsNotNone(spec)
        assert spec is not None and spec.loader is not None
        gmod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(gmod)

        # Demo loading (Monomer 2OCJ & Multimer 1BRS)
        d_mono = gmod.load_gradio_demo("p53_2ocj_monomer")
        self.assertEqual(d_mono["mode"], gmod.MODE_MONOMER)
        self.assertEqual(d_mono["gene"], "TP53")
        self.assertIn("C242S", d_mono["variants_text"])

        d_multi = gmod.load_gradio_demo("barnase_barstar_1brs_multimer")
        self.assertEqual(d_multi["mode"], gmod.MODE_MULTIMER)
        self.assertEqual(d_multi["gene"], "BARNASE")
        self.assertEqual(d_multi["target_chain"], "A")
        self.assertEqual(d_multi["partner_chains"], ["D"])

        # Instant geometry_only Monomer run + 3Dmol iframe srcdoc check
        out_mono = gmod.execute_tab1_run(
            mode=d_mono["mode"],
            structure_path=d_mono["structure_path"],
            uniprot_id="",
            gene_name=d_mono["gene"],
            variants_text="C242S, V157F",
            target_chain=d_mono["target_chain"],
            partner_chains=[],
            is_alphafold=False,
            backend_name="geometry_only",
            offline=True,
        )
        self.assertEqual(len(out_mono["run_result"]["records"]), 2)
        self.assertEqual(out_mono["color_default"], "Chain")
        self.assertIn("<iframe srcdoc=", out_mono["viewer_iframe"])
        self.assertIn("3Dmol", out_mono["viewer_iframe"])
        self.assertTrue(Path(out_mono["csv_file"]).is_file())
        Path(out_mono["csv_file"]).unlink(missing_ok=True)

        # Instant geometry_only Multimer run
        out_multi = gmod.execute_tab1_run(
            mode=d_multi["mode"],
            structure_path=d_multi["structure_path"],
            uniprot_id="",
            gene_name=d_multi["gene"],
            variants_text="H102L, K27A",
            target_chain=d_multi["target_chain"],
            partner_chains=d_multi["partner_chains"],
            is_alphafold=False,
            backend_name="geometry_only",
            offline=True,
        )
        self.assertEqual(len(out_multi["run_result"]["records"]), 2)
        self.assertEqual(out_multi["run_result"]["evaluation_scope"], "multimer_complex")
        self.assertEqual(out_multi["color_default"], "Chain")
        self.assertIn("<iframe srcdoc=", out_multi["viewer_iframe"])
        Path(out_multi["csv_file"]).unlink(missing_ok=True)

        # Tab 1 -> Tab 2 workspace handoff + collapse + MixedBackendError check
        ws: list = []
        ws, msg1, labels1 = gmod.add_run_to_workspace(ws, out_mono["run_result"])
        self.assertEqual(len(ws), 1)
        self.assertIn("1", msg1)
        ws, msg2, labels2 = gmod.add_run_to_workspace(ws, out_multi["run_result"])
        self.assertEqual(len(ws), 2)
        self.assertEqual(len(labels2), 2)

        t2 = gmod.execute_tab2_summarize(
            source_mode=gmod.SOURCE_SESSION,
            workspace=ws,
            selected_workspace_labels=labels2,
            uploaded_csv_paths=None,
            qc_strict=True,
            allow_mixed_backends=False,
        )
        self.assertTrue(t2["ok"])
        self.assertEqual(len(t2["collapsed_df"]), 4)
        self.assertIn(gmod.ENGINE_LABELS["geometry_only"], t2["status_md"])
        Path(t2["csv_file"]).unlink(missing_ok=True)
        Path(t2["md_file"]).unlink(missing_ok=True)

        # Mixed-backend firewall returns clean error card (ok=False) instead of crashing
        ws_mixed = [
            ws[0],
            {
                "label": "#2: stab_ddg_run",
                "scope": "monomer_only",
                "backend": "stab_ddg",
                "n_rows": 1,
                "records": [
                    {
                        **out_mono["run_result"]["records"][0],
                        "energy_backend": "stab_ddg",
                        "calibration_mode": "uniform_2x_adr0023",
                    }
                ],
            },
        ]
        t2_mixed = gmod.execute_tab2_summarize(
            source_mode=gmod.SOURCE_SESSION,
            workspace=ws_mixed,
            selected_workspace_labels=[item["label"] for item in ws_mixed],
            uploaded_csv_paths=None,
            qc_strict=True,
            allow_mixed_backends=False,
        )
        self.assertFalse(t2_mixed["ok"])
        self.assertIn("different energy engines", t2_mixed["error_md"])

        # Tab 4 registry table
        reg_df = gmod.get_tab4_registry_df()
        self.assertEqual(set(reg_df["backend"]), {"foldx51", "geometry_only", "stab_ddg"})


if __name__ == "__main__":
    unittest.main()
