"""Offline unit tests for COMAVI v9 PR-2: generic variant collapse & pluggable EnergyBackends."""

from __future__ import annotations

import io
import json
import math
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from comavi.backends import (
    FoldX51Backend,
    GeometryOnlyBackend,
    MissingBackendDependencyError,
    OPEN_MIT_CALIBRATION_SOURCE,
    OPEN_MIT_METAL_LIMITATION_ADVISORY,
    OPEN_MIT_ZERO_INT_SLOPES,
    StaBddGBackend,
    calibrate_open_mit_ddg,
    get_backend,
    list_backends,
    map_pdb_resseq_to_seq_index,
)
from comavi.cli import main as cli_main
from comavi.summarize import (
    MixedBackendError,
    collapse_variant_results,
    validate_backend_consistency,
    write_collapsed_summary,
)
from comavi.version import ENGINE_VERSION


def _write_mini_pdb(path: Path) -> Path:
    """Create a minimal 4-residue PDB with chain A (residues 35=GLY, 253=CYS, 254=ALA, 405=LYS) + ZN."""

    lines = [
        "ATOM      1  N   GLY A  35       0.000   0.000   0.000  1.00 88.50           N",
        "ATOM      2  CA  GLY A  35       1.450   0.000   0.000  1.00 88.50           C",
        "ATOM      3  C   GLY A  35       2.000   1.400   0.000  1.00 88.50           C",
        "ATOM      4  O   GLY A  35       1.250   2.350   0.000  1.00 88.50           O",
        "ATOM      5  N   CYS A 253       4.000   0.000   0.000  1.00 91.20           N",
        "ATOM      6  CA  CYS A 253       5.450   0.000   0.000  1.00 91.20           C",
        "ATOM      7  CB  CYS A 253       6.100   1.350   0.000  1.00 91.20           C",
        "ATOM      8  SG  CYS A 253       5.200   2.800   0.000  1.00 91.20           S",
        "ATOM      9  N   ALA A 254       7.000   0.000   0.000  1.00 84.00           N",
        "ATOM     10  CA  ALA A 254       8.450   0.000   0.000  1.00 84.00           C",
        "ATOM     11  CB  ALA A 254       9.000   1.350   0.000  1.00 84.00           C",
        "ATOM     12  N   LYS A 405      10.500   0.000   0.000  1.00 93.40           N",
        "ATOM     13  CA  LYS A 405      11.950   0.000   0.000  1.00 93.40           C",
        "ATOM     14  CB  LYS A 405      12.500   1.350   0.000  1.00 93.40           C",
        "TER",
        "HETATM   15 ZN    ZN Z 501       5.200   5.000   0.000  1.00 95.00          ZN",
        "END",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


class TestCollapseAndSummarizeCLI(unittest.TestCase):
    """Tests for generic multi-system variant collapse with automatic QC axis gating."""

    def test_multi_system_hub_gene_collapse_with_wt_clash_and_ci_gates(self) -> None:
        rows = [
            # SHROOM3 G35V in clean CTNNB1 complex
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
                "ddg_fold": 7.37,
                "ddg_fold_sd": 0.87,
                "isds_v1": 0.888,
                "isds_dominant_axis": "binding",
                "metal_coordinating": False,
                "idr_functional_motifs": "",
            },
            # SHROOM3 G35V (lowercase gene to test case-insensitive merge) in WT-clashed ROCK2 complex
            {
                "gene": "shroom3",
                "variant": "G35V",
                "system": "shroom3_rock2",
                "evaluable": True,
                "comavi_tier": "Tier 1",
                "comavi_score": 8.1,
                "best_plddt": 82.0,
                "wt_interaction_energy": 2607.92,
                "ddg_binding": -18.50,
                "ddg_binding_sd": 0.40,
                "ddg_fold": 4.10,
                "ddg_fold_sd": 0.50,
                "isds_v1": 0.933,
                "isds_dominant_axis": "binding",
                "metal_coordinating": False,
                "idr_functional_motifs": "",
            },
            # ROCK2 T367M: WT clash excludes binding; complex folding (+0.22 +/- 0.76) fails replicate CI
            {
                "gene": "ROCK2",
                "variant": "T367M",
                "system": "shroom3_rock2",
                "evaluable": True,
                "comavi_tier": "Tier 2",
                "comavi_score": 5.2,
                "best_plddt": 78.4,
                "wt_interaction_energy": 2607.92,
                "ddg_binding": -24.17,
                "ddg_binding_sd": 27.54,
                "ddg_fold": 0.22,
                "ddg_fold_sd": 0.76,
                "isds_v1": 0.937,
                "isds_dominant_axis": "binding",
                "metal_coordinating": False,
                "idr_functional_motifs": "",
            },
            # ZIC3 C253S: monomer-only single-row input with metal coordination flag
            {
                "gene": "ZIC3",
                "variant": "C253S",
                "system": "monomer",
                "evaluation_scope": "monomer_only",
                "evaluable": True,
                "comavi_tier": "Tier 1",
                "comavi_score": 7.5,
                "best_plddt": 91.2,
                "ddg_monomer": 3.45,
                "ddg_monomer_sd": 0.21,
                "isds_v1": 0.720,
                "isds_dominant_axis": "monomer",
                "metal_coordinating": True,
                "idr_functional_motifs": "",
            },
        ]
        df = pd.DataFrame(rows)
        out = collapse_variant_results(df, qc_strict=True)

        self.assertEqual(len(out), 3)
        by_key = {(r["gene"], r["variant"]): r for _, r in out.iterrows()}

        # 1. SHROOM3 G35V: clashed ROCK2 binding (0.933) gated out; clean CTNNB1 (0.888) wins
        g35v = by_key[("shroom3", "G35V")]
        self.assertEqual(g35v["evaluation_scope"], "multi_system")
        self.assertEqual(g35v["n_systems_evaluated"], 2)
        self.assertEqual(g35v["n_systems_evaluable"], 2)
        self.assertEqual(g35v["best_tier"], "Tier 1")
        self.assertAlmostEqual(g35v["clean_max_isds_v1"], 0.888, places=4)
        self.assertEqual(g35v["dominant_axis"], "protein_protein_binding")
        self.assertEqual(g35v["dominant_system"], "shroom3_ctnnb1")
        self.assertAlmostEqual(g35v["dominant_ddg"], -12.06, places=2)
        self.assertAlmostEqual(g35v["dominant_ddg_sd"], 0.30, places=2)
        self.assertIn("wt_clash_fail(shroom3_rock2)", g35v["qc_flags"])
        bd = json.loads(g35v["partner_breakdown"])
        self.assertEqual(len(bd), 2)
        bd_by_sys = {entry["system"]: entry for entry in bd}
        self.assertAlmostEqual(bd_by_sys["shroom3_ctnnb1"]["clean_isds_v1"], 0.888, places=4)
        self.assertIsNone(bd_by_sys["shroom3_rock2"]["clean_isds_v1"])

        # 2. ROCK2 T367M: binding clash-gated AND neutral fold CI-excluded (|0.22| < 1.0 -> no noisy ci_fail warning)
        t367m = by_key[("rock2", "T367M")]
        self.assertTrue(pd.isna(t367m["clean_max_isds_v1"]))
        self.assertEqual(t367m["dominant_axis"], "none")
        self.assertTrue(pd.isna(t367m["dominant_ddg"]))
        self.assertIn("wt_clash_fail(shroom3_rock2)", t367m["qc_flags"])
        self.assertNotIn("ci_fail:complex_folding(shroom3_rock2)", t367m["qc_flags"])
        t367m_bd = json.loads(t367m["partner_breakdown"])[0]
        self.assertFalse(t367m_bd["qc_complex_folding_ci_excludes_zero"])

        # 3. ZIC3 C253S: monomer_only preserved with metal_coordinating=True
        c253s = by_key[("zic3", "C253S")]
        self.assertEqual(c253s["evaluation_scope"], "monomer_only")
        self.assertEqual(c253s["n_systems_evaluated"], 1)
        self.assertTrue(bool(c253s["metal_coordinating"]))
        self.assertEqual(c253s["dominant_axis"], "monomer_folding")
        self.assertAlmostEqual(c253s["dominant_ddg"], 3.45, places=2)

    def test_empty_input_returns_canonical_columns(self) -> None:
        out = collapse_variant_results(pd.DataFrame())
        self.assertEqual(len(out), 0)
        self.assertIn("energy_backend", out.columns)
        self.assertIn("isds_v1_eligible", out.columns)
        self.assertIn("clean_max_isds_v1", out.columns)
        self.assertIn("partner_breakdown", out.columns)
        self.assertEqual(len(out.columns), 23)
        self.assertIn("metal_flag_source", out.columns)
        self.assertIn("isds_v2_eligible", out.columns)
        self.assertIn("clean_max_isds_v2", out.columns)
        self.assertIn("isds_v2_metal_caveat", out.columns)

    def test_cli_summarize_end_to_end_and_version(self) -> None:
        self.assertEqual(ENGINE_VERSION, "9.1.0b2")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            in_csv = root / "raw.csv"
            out_csv = root / "collapsed.csv"
            out_json = root / "collapsed.json"
            out_md = root / "collapsed.md"

            pd.DataFrame(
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
                    },
                ]
            ).to_csv(in_csv, index=False)

            buf = io.StringIO()
            with redirect_stdout(buf):
                rc = cli_main(
                    [
                        "summarize",
                        "--input",
                        str(in_csv),
                        "--out",
                        str(out_csv),
                        "--json-out",
                        str(out_json),
                        "--md-out",
                        str(out_md),
                        "--json",
                    ]
                )
            self.assertEqual(rc, 0)
            self.assertTrue(out_csv.is_file())
            self.assertTrue(out_json.is_file())
            self.assertTrue(out_md.is_file())

            payload = json.loads(buf.getvalue())
            self.assertEqual(payload["n_variants"], 1)
            rec = payload["records"][0]
            self.assertAlmostEqual(rec["clean_max_isds_v1"], 0.888, places=4)
            self.assertIn("wt_clash_fail(shroom3_rock2)", rec["qc_flags"])

            md_text = out_md.read_text(encoding="utf-8")
            self.assertIn("shroom3", md_text)
            self.assertIn("G35V", md_text)

    def test_backend_consistency_and_isds_v1_eligibility_firewall(self) -> None:
        # 1. Legacy v7/v8 CSV without energy_backend passes cleanly as legacy_unspecified
        legacy_df = pd.DataFrame(
            [
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_ctnnb1",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "comavi_score": 8.4,
                    "best_plddt": 84.5,
                    "ddg_binding": -12.06,
                    "ddg_binding_sd": 0.30,
                    "isds_v1": 0.888,
                    "isds_dominant_axis": "binding",
                }
            ]
        )
        cons_legacy = validate_backend_consistency(legacy_df)
        self.assertFalse(cons_legacy["mixed"])
        self.assertEqual(cons_legacy["energy_backend"], "legacy_unspecified")
        out_legacy = collapse_variant_results(legacy_df)
        self.assertEqual(out_legacy.iloc[0]["energy_backend"], "legacy_unspecified")
        self.assertTrue(bool(out_legacy.iloc[0]["isds_v1_eligible"]))
        self.assertAlmostEqual(out_legacy.iloc[0]["clean_max_isds_v1"], 0.888, places=4)

        # 2. Mixed energy_backend (foldx51 + stab_ddg) raises MixedBackendError by default
        mixed_backend_df = pd.DataFrame(
            [
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_ctnnb1",
                    "energy_backend": "foldx51",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "best_plddt": 84.5,
                    "ddg_binding": -12.06,
                    "isds_v1": 0.888,
                    "isds_dominant_axis": "binding",
                },
                {
                    "gene": "SHROOM3",
                    "variant": "G35V",
                    "system": "shroom3_dvl2",
                    "energy_backend": "stab_ddg",
                    "evaluable": True,
                    "comavi_tier": "Tier 2",
                    "best_plddt": 82.0,
                    "ddg_binding": 3.20,
                    "isds_v1": 0.750,
                    "isds_dominant_axis": "binding",
                },
            ]
        )
        with self.assertRaises(MixedBackendError) as ctx_b:
            collapse_variant_results(mixed_backend_df)
        self.assertIn("energy_backend", str(ctx_b.exception))
        self.assertIn("foldx51", str(ctx_b.exception))
        self.assertIn("stab_ddg", str(ctx_b.exception))
        self.assertIn("--allow-mixed-backends", str(ctx_b.exception))

        # 3. Mixed calibration_mode (raw vs uniform_2x_adr0023) raises MixedBackendError
        mixed_cal_df = pd.DataFrame(
            [
                {
                    "gene": "ZIC3",
                    "variant": "C253S",
                    "system": "zic3_monomer",
                    "energy_backend": "stab_ddg",
                    "calibration_mode": "raw",
                    "evaluable": True,
                    "best_plddt": 91.0,
                    "ddg_monomer": 1.40,
                },
                {
                    "gene": "ZIC3",
                    "variant": "H281Y",
                    "system": "zic3_monomer",
                    "energy_backend": "stab_ddg",
                    "calibration_mode": "uniform_2x_adr0023",
                    "evaluable": True,
                    "best_plddt": 92.0,
                    "ddg_monomer": 3.10,
                },
            ]
        )
        with self.assertRaises(MixedBackendError) as ctx_cal:
            collapse_variant_results(mixed_cal_df)
        self.assertIn("calibration_mode", str(ctx_cal.exception))
        self.assertIn("raw", str(ctx_cal.exception))
        self.assertIn("uniform_2x_adr0023", str(ctx_cal.exception))

        # 4. Mixed cofactor_mode (apo vs holo_zn) raises MixedBackendError
        mixed_cof_df = pd.DataFrame(
            [
                {
                    "gene": "ZIC3",
                    "variant": "C253S",
                    "system": "zic3_monomer",
                    "energy_backend": "foldx51",
                    "cofactor_mode": "apo",
                    "evaluable": True,
                    "best_plddt": 91.0,
                    "ddg_monomer": 2.40,
                    "isds_v1": 0.720,
                },
                {
                    "gene": "ZIC3",
                    "variant": "C253S",
                    "system": "zic3_holo",
                    "energy_backend": "foldx51",
                    "cofactor_mode": "holo_zn",
                    "evaluable": True,
                    "best_plddt": 91.0,
                    "ddg_monomer": 6.80,
                    "isds_v1": 0.910,
                },
            ]
        )
        with self.assertRaises(MixedBackendError) as ctx_cof:
            collapse_variant_results(mixed_cof_df)
        self.assertIn("cofactor_mode", str(ctx_cof.exception))
        self.assertIn("apo", str(ctx_cof.exception))
        self.assertIn("holo_zn", str(ctx_cof.exception))

        # 5. allow_mixed_backends=True succeeds, flags mixed_backend_override, and masks clean_max_isds_v1 to NaN
        overridden = collapse_variant_results(mixed_backend_df, allow_mixed_backends=True)
        self.assertEqual(len(overridden), 1)
        self.assertEqual(overridden.iloc[0]["energy_backend"], "mixed")
        self.assertFalse(bool(overridden.iloc[0]["isds_v1_eligible"]))
        self.assertIn("mixed_backend_override", overridden.iloc[0]["qc_flags"])
        self.assertTrue(pd.isna(overridden.iloc[0]["clean_max_isds_v1"]))

        # 6. Uniform stab_ddg and uniform holo_zn collapse cleanly but mask clean_max_isds_v1 to NaN
        stab_df = pd.DataFrame(
            [
                {
                    "gene": "ZIC3",
                    "variant": "C253S",
                    "system": "zic3_monomer",
                    "energy_backend": "stab_ddg",
                    "calibration_mode": "uniform_2x_adr0023",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "best_plddt": 91.0,
                    "ddg_monomer": 3.40,
                    "isds_v1": 0.850,  # supplied numerically; firewall MUST mask it
                    "isds_dominant_axis": "monomer",
                }
            ]
        )
        out_stab = collapse_variant_results(stab_df)
        self.assertEqual(out_stab.iloc[0]["energy_backend"], "stab_ddg")
        self.assertFalse(bool(out_stab.iloc[0]["isds_v1_eligible"]))
        self.assertTrue(pd.isna(out_stab.iloc[0]["clean_max_isds_v1"]))
        self.assertAlmostEqual(out_stab.iloc[0]["dominant_ddg"], 3.40, places=2)

        holo_df = pd.DataFrame(
            [
                {
                    "gene": "ZIC3",
                    "variant": "C253S",
                    "system": "zic3_holo",
                    "energy_backend": "foldx51",
                    "cofactor_mode": "holo_zn",
                    "evaluable": True,
                    "comavi_tier": "Tier 1",
                    "best_plddt": 91.0,
                    "ddg_monomer": 6.72,
                    "isds_v1": 0.920,  # supplied numerically; firewall MUST mask it
                    "isds_dominant_axis": "monomer",
                }
            ]
        )
        out_holo = collapse_variant_results(holo_df)
        self.assertEqual(out_holo.iloc[0]["energy_backend"], "foldx51")
        self.assertFalse(bool(out_holo.iloc[0]["isds_v1_eligible"]))
        self.assertTrue(pd.isna(out_holo.iloc[0]["clean_max_isds_v1"]))

        # 7. CLI exits with code 2 on mixed backends and code 0 with --allow-mixed-backends
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            in_mixed = root / "mixed.csv"
            out_mixed = root / "collapsed_mixed.csv"
            mixed_backend_df.to_csv(in_mixed, index=False)

            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                rc_refused = cli_main(["summarize", "--input", str(in_mixed), "--out", str(out_mixed)])
            self.assertEqual(rc_refused, 2)
            self.assertIn("energy_backend", err_buf.getvalue())
            self.assertFalse(out_mixed.exists())

            out_buf = io.StringIO()
            with redirect_stdout(out_buf):
                rc_ok = cli_main(
                    [
                        "summarize",
                        "--input",
                        str(in_mixed),
                        "--out",
                        str(out_mixed),
                        "--allow-mixed-backends",
                        "--json",
                    ]
                )
            self.assertEqual(rc_ok, 0)
            self.assertTrue(out_mixed.is_file())
            payload = json.loads(out_buf.getvalue())
            self.assertEqual(payload["records"][0]["energy_backend"], "mixed")
            self.assertFalse(payload["records"][0]["isds_v1_eligible"])
            self.assertIsNone(payload["records"][0]["clean_max_isds_v1"])
            self.assertIn("mixed_backend_override", payload["records"][0]["qc_flags"])

    def test_neutral_replicate_ci_excluded_without_qc_warning_flag(self) -> None:
        # Near-zero neutral axis (0.12 ± 0.15): ci_excludes_zero=False & excluded from energetic voting,
        # but |mean| < 1.0 so NO ci_fail warning is appended to qc_flags.
        # Putative signal axis (-24.17 ± 27.54): |mean| >= 1.0 so ci_fail warning IS appended.
        df = pd.DataFrame(
            [
                {
                    "gene": "ZIC3",
                    "variant": "V250I",
                    "system": "zic3_monomer",
                    "evaluable": True,
                    "comavi_tier": "Tier 4",
                    "best_plddt": 88.0,
                    "ddg_monomer": 0.12,
                    "ddg_monomer_sd": 0.15,
                },
                {
                    "gene": "ROCK2",
                    "variant": "T367M",
                    "system": "shroom3_rock2",
                    "evaluable": True,
                    "comavi_tier": "Tier 2",
                    "best_plddt": 90.0,
                    "ddg_complex_folding": -24.17,
                    "ddg_complex_folding_sd": 27.54,
                },
            ]
        )
        out = collapse_variant_results(df, qc_strict=True)
        by_var = {r["variant"]: r for _, r in out.iterrows()}

        neutral = by_var["V250I"]
        self.assertEqual(neutral["dominant_axis"], "none")
        self.assertEqual(neutral["qc_flags"], "")
        bd_neutral = json.loads(neutral["partner_breakdown"])[0]
        self.assertFalse(bd_neutral["qc_monomer_folding_ci_excludes_zero"])

        noisy_signal = by_var["T367M"]
        self.assertEqual(noisy_signal["dominant_axis"], "none")
        self.assertIn("ci_fail:complex_folding(shroom3_rock2)", noisy_signal["qc_flags"])
        bd_noisy = json.loads(noisy_signal["partner_breakdown"])[0]
        self.assertFalse(bd_noisy["qc_complex_folding_ci_excludes_zero"])


class TestEnergyBackends(unittest.TestCase):
    """Tests for pluggable EnergyBackend registry, GeometryOnly, FoldX51, and StaBddG adapters."""

    def test_backend_registry_and_metadata(self) -> None:
        reg = list_backends()
        self.assertEqual(set(reg.keys()), {"foldx51", "geometry_only", "stab_ddg"})
        self.assertEqual(reg["foldx51"]["validation_status"], "validated_canonical")
        self.assertEqual(reg["foldx51"]["license_type"], "proprietary_academic")
        self.assertEqual(reg["geometry_only"]["validation_status"], "triage_only")
        self.assertEqual(reg["geometry_only"]["license_type"], "open")
        self.assertEqual(reg["stab_ddg"]["validation_status"], "validated_open_alternative")
        self.assertEqual(reg["stab_ddg"]["license_type"], "MIT")

        self.assertIsInstance(get_backend("foldx51"), FoldX51Backend)
        self.assertIsInstance(get_backend("geometry-only"), GeometryOnlyBackend)
        self.assertIsInstance(get_backend("stab_ddg"), StaBddGBackend)
        with self.assertRaises(KeyError):
            get_backend("nonexistent_backend")

    def test_geometry_only_backend_triage_and_preflight(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_mini_pdb(Path(tmp) / "mini.pdb")
            backend = get_backend("geometry_only", is_alphafold=True, offline=True)

            res = backend.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=253,
                ref_aa="C",
                alt_aa="S",
                variant_id="ZIC3_C253S",
            )
            self.assertEqual(res.status, "ok")
            self.assertEqual(res.energetics_status, "not_run_geometry_triage_only")
            self.assertEqual(res.validation_status, "triage_only")
            self.assertEqual(res.license_type, "open")
            self.assertIsNone(res.mechanism_call)
            self.assertIsNone(res.monomer_ddg)
            self.assertIsNone(res.complex_fold_ddg)
            self.assertIsNone(res.binding_ddg)
            self.assertTrue(res.metadata["metal_coordinating"])
            self.assertAlmostEqual(res.metadata["plddt"], 91.2, places=1)
            self.assertIn("comavi_tier", res.metadata)

            # Out-of-construct residue skipped cleanly
            res_ooc = backend.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=999,
                ref_aa="A",
                alt_aa="V",
            )
            self.assertEqual(res_ooc.status, "skipped_preflight")
            self.assertEqual(res_ooc.energetics_status, "not_run_geometry_triage_only")
            self.assertIsNone(res_ooc.mechanism_call)

    def test_foldx51_backend_preflight_wt_clash_and_ci_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_mini_pdb(Path(tmp) / "mini.pdb")

            # (a) Pre-flight WT mismatch short-circuits without calling runner
            called = {"count": 0}

            def _should_not_run(**kwargs):
                called["count"] += 1
                return {}

            fx_block = FoldX51Backend(runner=_should_not_run)
            res_mismatch = fx_block.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=35,
                ref_aa="R",  # PDB has GLY at 35
                alt_aa="V",
            )
            self.assertEqual(res_mismatch.status, "skipped_preflight")
            self.assertEqual(res_mismatch.energetics_status, "blocked_wt_residue_mismatch")
            self.assertEqual(called["count"], 0)

            # (b) WT interface clash (+2607.92) excludes binding_ddg ONLY; monomer_ddg retained
            fx_clash = FoldX51Backend(
                runner=lambda **kw: {
                    "wt_interaction_energy": 2607.92,
                    "monomer_ddg": 5.36,
                    "monomer_sd": 0.09,
                    "binding_ddg": -18.50,
                    "binding_sd": 0.40,
                }
            )
            res_clash = fx_clash.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=35,
                ref_aa="G",
                alt_aa="V",
                partner_chains=("B",),
            )
            self.assertEqual(res_clash.status, "ok")
            self.assertIsNone(res_clash.binding_ddg)
            self.assertAlmostEqual(res_clash.monomer_ddg, 5.36, places=2)
            self.assertTrue(res_clash.metadata["binding_excluded_by_wt_clash"])
            self.assertEqual(res_clash.mechanism_call, "folding_destabilization")

            # (c) Replicate CI failure (-24.17 +/- 27.54) nullifies failing axis
            fx_ci = FoldX51Backend(
                runner=lambda **kw: {
                    "wt_interaction_energy": -10.5,
                    "binding_ddg": -24.17,
                    "binding_sd": 27.54,
                    "monomer_ddg": 0.22,
                    "monomer_sd": 0.76,
                }
            )
            res_ci = fx_ci.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=35,
                ref_aa="G",
                alt_aa="V",
                partner_chains=("B",),
            )
            self.assertIsNone(res_ci.binding_ddg)
            self.assertIsNone(res_ci.monomer_ddg)
            self.assertEqual(res_ci.mechanism_call, "neutral")

            # (d) Clean monomer-silent PPI disruption (ZIC3 K405E archetype)
            fx_ppi = FoldX51Backend(
                runner=lambda **kw: {
                    "wt_interaction_energy": -12.5,
                    "monomer_ddg": 0.30,
                    "monomer_sd": 0.05,
                    "binding_ddg": -4.30,
                    "binding_sd": 0.25,
                }
            )
            res_ppi = fx_ppi.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=405,
                ref_aa="K",
                alt_aa="E",
                partner_chains=("B",),
            )
            self.assertAlmostEqual(res_ppi.binding_ddg, -4.30, places=2)
            self.assertEqual(res_ppi.mechanism_call, "monomer_silent_ppi_disruption")
            self.assertEqual(res_ppi.metadata["cofactor_mode"], "apo")
            self.assertTrue(res_ppi.metadata["isds_v1_eligible"])

    def test_foldx51_interaction_parser_rejects_summary_intraclashes(self) -> None:
        summary_txt = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\tStabilityGroup1\tStabilityGroup2\n"
            "./wt.pdb\tA\tB\t75.7882\t135.953\t-31.6403\t353.066\t492.898\n"
        )
        interaction_wt = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\t"
            "Van der Waals clashes\tInterface Residues Clashing\n"
            "./wt.pdb\tA\tB\t75.7882\t135.953\t-31.6403\t2.7346\t0\n"
        )
        interaction_mut = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\t"
            "Van der Waals clashes\tInterface Residues Clashing\n"
            "./mut.pdb\tA\tB\t75.8100\t135.953\t-30.0802\t2.7500\t0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_mini_pdb(root / "mini.pdb")
            sum_p = root / "Summary_wt_AC.fxout"
            int_wt_p = root / "Interaction_wt_AC.fxout"
            int_mut_p = root / "Interaction_mut_AC.fxout"
            sum_p.write_text(summary_txt, encoding="utf-8")
            int_wt_p.write_text(interaction_wt, encoding="utf-8")
            int_mut_p.write_text(interaction_mut, encoding="utf-8")

            parsed = FoldX51Backend.parse_analyse_complex_interaction(int_wt_p)
            self.assertAlmostEqual(parsed["interaction_energy"], -31.6403, places=4)
            self.assertAlmostEqual(parsed["vdw_clash"], 2.7346, places=4)
            self.assertEqual(parsed["interface_residues_clashing"], 0)

            with self.assertRaises(ValueError):
                FoldX51Backend.parse_analyse_complex_interaction(sum_p)

            # End-to-end backend scoring with Interaction_*_AC.fxout paths passes WT clash gate
            # despite IntraclashesGroup1 = 75.79 > 50.0
            fx = FoldX51Backend(
                runner=lambda **kw: {
                    "interaction_fxout_wt": int_wt_p,
                    "interaction_fxout_mut": int_mut_p,
                    "binding_sd": 0.08,
                    "monomer_ddg": -0.19,
                    "monomer_sd": 0.01,
                }
            )
            res = fx.score_variant(
                structure_path=pdb,
                chain_id="A",
                position=405,
                ref_aa="K",
                alt_aa="E",
                partner_chains=("B",),
            )
            self.assertFalse(res.metadata["binding_excluded_by_wt_clash"])
            self.assertAlmostEqual(res.binding_ddg, 1.5601, places=4)

    def test_foldx51_holo_zn_mode_retention_and_pcov_advisory(self) -> None:
        with self.assertRaises(ValueError):
            FoldX51Backend(cofactor_mode="invalid_mode")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            holo_pdb = _write_mini_pdb(root / "holo.pdb")
            # Build a repaired PDB that retains ZN vs one that drops ZN
            repaired_ok = root / "holo_Repair.pdb"
            repaired_ok.write_text(holo_pdb.read_text(encoding="utf-8"), encoding="utf-8")
            repaired_dropped = root / "holo_dropped_Repair.pdb"
            repaired_dropped.write_text(
                "\n".join(
                    ln for ln in holo_pdb.read_text(encoding="utf-8").splitlines()
                    if not ln.startswith("HETATM")
                ) + "\n",
                encoding="utf-8",
            )

            # (a) ZN retained + non-zero Partial Covalent Bonds -> emits metal_pcov_overscale_advisory
            #     and marks isds_v1_eligible=False (ADR 0022 Z2-Scoped)
            fx_holo = FoldX51Backend(
                cofactor_mode="holo_zn",
                runner=lambda **kw: {
                    "repaired_structure_path": repaired_ok,
                    "monomer_ddg": 9.26,
                    "monomer_sd": 0.04,
                    "partial_covalent_bonds": 7.16,
                },
            )
            res_ok = fx_holo.score_variant(
                structure_path=holo_pdb,
                chain_id="A",
                position=253,
                ref_aa="C",
                alt_aa="S",
                variant_id="ZIC3_C253S",
            )
            self.assertEqual(res_ok.status, "ok")
            self.assertEqual(res_ok.validation_status, "adr0022_z2_scoped")
            self.assertEqual(res_ok.metadata["cofactor_mode"], "holo_zn")
            self.assertFalse(res_ok.metadata["isds_v1_eligible"])
            self.assertTrue(res_ok.metadata["holo_zn_audit"]["zn_retained"])
            self.assertTrue(res_ok.metadata["holo_zn_audit"]["coordination_within_1p9_2p7A"])
            self.assertIsNotNone(res_ok.metadata["metal_pcov_overscale_advisory"])
            self.assertTrue(any("metal_pcov_overscale_advisory" in a for a in res_ok.advisories))
            self.assertAlmostEqual(res_ok.monomer_ddg, 9.26, places=2)

            # (b) ZN retained + zero pcov -> no metal_pcov_overscale_advisory, still isds_v1_eligible=False
            fx_distal = FoldX51Backend(
                cofactor_mode="holo_zn",
                runner=lambda **kw: {
                    "repaired_structure_path": repaired_ok,
                    "monomer_ddg": 0.20,
                    "monomer_sd": 0.01,
                    "partial_covalent_bonds": 0.0,
                },
            )
            res_dist = fx_distal.score_variant(
                structure_path=holo_pdb,
                chain_id="A",
                position=405,
                ref_aa="K",
                alt_aa="E",
            )
            self.assertEqual(res_dist.status, "ok")
            self.assertIsNone(res_dist.metadata["metal_pcov_overscale_advisory"])
            self.assertFalse(res_dist.metadata["isds_v1_eligible"])

            # (c) ZN dropped during RepairPDB -> blocks holo_zn scoring cleanly
            fx_drop = FoldX51Backend(
                cofactor_mode="holo_zn",
                runner=lambda **kw: {
                    "repaired_structure_path": repaired_dropped,
                    "monomer_ddg": 1.99,
                    "monomer_sd": 0.02,
                    "partial_covalent_bonds": 0.0,
                },
            )
            res_drop = fx_drop.score_variant(
                structure_path=holo_pdb,
                chain_id="A",
                position=253,
                ref_aa="C",
                alt_aa="S",
            )
            self.assertEqual(res_drop.status, "blocked_holo_zn")
            self.assertEqual(res_drop.energetics_status, "blocked_holo_zn_dropped")
            self.assertIsNone(res_drop.monomer_ddg)
            self.assertFalse(res_drop.metadata["holo_zn_audit"]["zn_retained"])
            self.assertFalse(res_drop.metadata["isds_v1_eligible"])

    def test_stab_ddg_backend_formatting_parsing_and_missing_torch_guard(self) -> None:
        backend = StaBddGBackend(
            stabddg_script="/opt/StaB-ddG/run_stabddg.py",
            thermompnn_script="/opt/ThermoMPNN/analysis/custom_inference.py",
            python_executable="/opt/envs/stabddg/bin/python",
            device="cuda:0",
        )
        self.assertEqual(backend.license_type, "MIT")
        self.assertEqual(backend.validation_status, "validated_open_alternative")
        self.assertEqual(backend.calibration_mode, "uniform_2x_adr0023")
        with self.assertRaises(ValueError):
            StaBddGBackend(calibration_mode="bad_mode")
        self.assertEqual(backend.format_stabddg_mutation("k", "A", 405, "e"), "KA405E")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_mini_pdb(root / "zic3_gli3.pdb")
            in_csv = backend.write_stabddg_input_csv(
                root / "in.csv", pdb_stem="zic3_gli3", mutation="KA405E"
            )
            content = in_csv.read_text(encoding="utf-8").splitlines()
            self.assertEqual(content[0], "#Pdb,mutation")
            self.assertEqual(content[1], "zic3_gli3,KA405E")

            cmd = backend.build_stabddg_command(
                pdb_dir=root,
                csv_path=in_csv,
                output_dir=root / "out",
                chain_a="A",
                partner_chains=("B",),
                mc_samples=20,
            )
            self.assertIn("--pdb_dir", cmd)
            self.assertIn("--csv_path", cmd)
            self.assertIn("--output_dir", cmd)
            self.assertIn("--chains", cmd)
            self.assertEqual(cmd[cmd.index("--chains") + 1], "A_B")
            self.assertEqual(cmd[cmd.index("--mc_samples") + 1], "20")
            self.assertEqual(cmd[cmd.index("--device") + 1], "cuda:0")

            single_cmd = backend.build_stabddg_command(
                pdb_path=pdb,
                mutation="KA405E",
                chain_a="A",
                partner_chains=("B",),
            )
            self.assertIn("--pdb_path", single_cmd)
            self.assertIn("--mutation", single_cmd)
            self.assertEqual(single_cmd[single_cmd.index("--mutation") + 1], "KA405E")

            tcmd = backend.build_thermompnn_command(pdb_path=pdb, chain_id="A", out_dir=root)
            self.assertIn("--chain", tcmd)
            self.assertEqual(tcmd[tcmd.index("--chain") + 1], "A")

            out_csv = root / "pred.csv"
            out_csv.write_text("#Pdb,mutation,pred_1\nzic3_gli3,KA405E,2.74\n", encoding="utf-8")
            self.assertAlmostEqual(backend.parse_stabddg_output(out_csv), 2.74, places=4)

            bad_csv = root / "bad.csv"
            bad_csv.write_text("#Pdb,mutation,other\nzic3_gli3,KA405E,1.0\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                backend.parse_stabddg_output(bad_csv)

            # Graceful MissingBackendDependencyError when torch is unavailable
            with patch.object(StaBddGBackend, "is_torch_available", return_value=False):
                with self.assertRaises(MissingBackendDependencyError) as ctx:
                    backend.score_variant(
                        structure_path=pdb,
                        chain_id="A",
                        position=405,
                        ref_aa="K",
                        alt_aa="E",
                        partner_chains=("B",),
                    )
                self.assertIn("PyTorch", str(ctx.exception))

                # Pre-flight WT mismatch still short-circuits cleanly even without torch
                res_mm = backend.score_variant(
                    structure_path=pdb,
                    chain_id="A",
                    position=405,
                    ref_aa="R",  # PDB has LYS at 405
                    alt_aa="E",
                )
                self.assertEqual(res_mm.status, "skipped_preflight")
                self.assertEqual(res_mm.energetics_status, "blocked_wt_residue_mismatch")

    def test_map_pdb_resseq_to_seq_index_gaps_mse_and_wt_guard(self) -> None:
        # Chain A starts at residue 3 (offset), has a missing gap at 5, an insertion code 6A,
        # and an MSE HETATM at residue 7 -> seq slots:
        # 3(GLY)->0, 4(ALA)->1, 5(gap '-')->2, 6(SER)->3, 6A(THR)->4, 7(MSE->MET)->5
        pdb_lines = [
            "ATOM      1  CA  GLY A   3       0.000   0.000   0.000  1.00 90.00           C",
            "ATOM      2  CA  ALA A   4       3.800   0.000   0.000  1.00 90.00           C",
            "ATOM      3  CA  SER A   6       7.600   0.000   0.000  1.00 90.00           C",
            "ATOM      4  CA  THR A   6A     11.400   0.000   0.000  1.00 90.00           C",
            "HETATM    5  CA  MSE A   7      15.200   0.000   0.000  1.00 90.00           C",
            "END",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "gapped.pdb"
            pdb.write_text("\n".join(pdb_lines) + "\n", encoding="utf-8")

            self.assertEqual(map_pdb_resseq_to_seq_index(pdb, "A", 3, "G", one_based=False), 0)
            self.assertEqual(map_pdb_resseq_to_seq_index(pdb, "A", 3, "G", one_based=True), 1)
            self.assertEqual(map_pdb_resseq_to_seq_index(pdb, "A", 6, "S", one_based=False), 3)
            self.assertEqual(map_pdb_resseq_to_seq_index(pdb, "A", 6, "S", one_based=True), 4)
            self.assertEqual(
                map_pdb_resseq_to_seq_index(pdb, "A", 6, "T", one_based=False, insertion_code="A"),
                4,
            )
            self.assertEqual(map_pdb_resseq_to_seq_index(pdb, "A", 7, "M", one_based=False), 5)
            self.assertEqual(
                StaBddGBackend.format_stabddg_mutation("S", "A", 6, "A", pdb_path=pdb),
                "SA4A",
            )

            # Explicit WT mismatch raises ValueError (no silent off-by-one)
            with self.assertRaises(ValueError):
                map_pdb_resseq_to_seq_index(pdb, "A", 6, "A", one_based=False)
            # Missing gap residue raises ValueError
            with self.assertRaises(ValueError):
                map_pdb_resseq_to_seq_index(pdb, "A", 5, "G", one_based=False)

    def test_stab_ddg_backend_worker_monomer_and_ppi_scoring(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_mini_pdb(root / "mini_complex.pdb")
            fake_stab = root / "run_stabddg.py"
            fake_thermo = root / "custom_inference.py"
            fake_stab.write_text("# mock\n", encoding="utf-8")
            fake_thermo.write_text("# mock\n", encoding="utf-8")

            backend = StaBddGBackend(
                stabddg_script=fake_stab,
                thermompnn_script=fake_thermo,
                python_bin="/opt/venv-open-ddg/bin/python",
                mc_samples=20,
                seed=42,
                use_worker=True,
            )
            captured: list[dict] = []

            def _fake_worker(payload: dict) -> dict:
                captured.append(payload)
                if payload["mode"] == "thermompnn_fold":
                    return {"results": [{"id": payload["mutations"][0]["id"], "ddg": 2.31}]}
                return {"results": [{"id": payload["mutations"][0]["id"], "ddg": 1.52, "mc_sd": 0.14}]}

            with (
                patch.object(StaBddGBackend, "is_torch_available", return_value=True),
                patch.object(StaBddGBackend, "_invoke_worker", side_effect=_fake_worker),
            ):
                # Monomer path (default calibration_mode="uniform_2x_adr0023") -> ThermoMPNN
                # residue 253 (min=35 -> idx0=218); raw=2.31, calibrated=2.31/0.50=4.6200
                res_m = backend.score_variant(
                    structure_path=pdb,
                    chain_id="A",
                    position=253,
                    ref_aa="C",
                    alt_aa="S",
                )
                self.assertEqual(res_m.status, "ok")
                self.assertEqual(res_m.validation_status, "validated_open_alternative")
                self.assertAlmostEqual(res_m.monomer_ddg, round(2.31 / 0.50, 4), places=4)
                self.assertIsNone(res_m.binding_ddg)
                self.assertEqual(res_m.metadata["mapped_seq_index_0based"], 218)
                self.assertEqual(res_m.metadata["sign_convention"], "positive_destabilizing")
                self.assertAlmostEqual(res_m.metadata["raw_ddg"], 2.31, places=4)
                self.assertAlmostEqual(res_m.metadata["calibrated_ddg"], 2.31 / 0.50, places=4)
                self.assertEqual(res_m.metadata["calibration_mode"], "uniform_2x_adr0023")
                self.assertEqual(res_m.metadata["calibration_source"], "ADR_0023_uniform_2x_zero_intercept")
                self.assertEqual(res_m.metadata["metal_limitation_advisory"], OPEN_MIT_METAL_LIMITATION_ADVISORY)
                self.assertIn(OPEN_MIT_METAL_LIMITATION_ADVISORY, res_m.advisories)
                self.assertFalse(res_m.metadata["isds_v1_eligible"])
                self.assertEqual(captured[0]["mode"], "thermompnn_fold")

                # PPI path -> StaB-ddG binding, residue 405 (min=35 -> idx0=370, idx1=371)
                # raw=1.52, calibrated=1.52/0.50=3.0400; sd=0.14/0.50=0.2800
                res_b = backend.score_variant(
                    structure_path=pdb,
                    chain_id="A",
                    position=405,
                    ref_aa="K",
                    alt_aa="E",
                    partner_chains=("B",),
                )
                self.assertEqual(res_b.status, "ok")
                self.assertAlmostEqual(res_b.binding_ddg, round(1.52 / 0.50, 4), places=4)
                self.assertAlmostEqual(res_b.binding_sd, round(0.14 / 0.50, 4), places=4)
                self.assertAlmostEqual(res_b.metadata["raw_ddg"], 1.52, places=4)
                self.assertAlmostEqual(res_b.metadata["calibrated_ddg"], 1.52 / 0.50, places=4)
                self.assertEqual(res_b.metadata["metal_limitation_advisory"], OPEN_MIT_METAL_LIMITATION_ADVISORY)
                self.assertEqual(res_b.metadata["mutation"], "KA371E")
                self.assertEqual(captured[1]["mode"], "stabddg_bind")
                self.assertEqual(captured[1]["mc_samples"], 20)
                self.assertEqual(captured[1]["seed"], 42)

                # Explicit calibration_mode="raw" reports raw_ddg while still preserving calibrated_ddg in metadata
                raw_backend = StaBddGBackend(
                    stabddg_script=fake_stab,
                    thermompnn_script=fake_thermo,
                    python_bin="/opt/venv-open-ddg/bin/python",
                    calibration_mode="raw",
                    use_worker=True,
                )
                res_raw = raw_backend.score_variant(
                    structure_path=pdb,
                    chain_id="A",
                    position=253,
                    ref_aa="C",
                    alt_aa="S",
                )
                self.assertAlmostEqual(res_raw.monomer_ddg, 2.31, places=4)
                self.assertAlmostEqual(res_raw.metadata["raw_ddg"], 2.31, places=4)
                self.assertAlmostEqual(res_raw.metadata["calibrated_ddg"], 2.31 / 0.50, places=4)
                self.assertEqual(res_raw.metadata["calibration_mode"], "raw")
                self.assertEqual(res_raw.metadata["metal_limitation_advisory"], OPEN_MIT_METAL_LIMITATION_ADVISORY)

    def test_open_mit_zero_intercept_calibration_transform(self) -> None:
        self.assertEqual(StaBddGBackend.validation_status, "validated_open_alternative")
        self.assertEqual(
            OPEN_MIT_ZERO_INT_SLOPES,
            {
                "monomer_folding": 0.50,
                "complex_folding": 0.50,
                "protein_protein_binding": 0.50,
            },
        )
        self.assertEqual(OPEN_MIT_CALIBRATION_SOURCE, "ADR_0023_uniform_2x_zero_intercept")
        self.assertEqual(
            OPEN_MIT_METAL_LIMITATION_ADVISORY,
            "Neural backend omits coordinated metal ions (e.g., Zn2+); inspect Phase 1 metal_coordinating flag (ADR 0022)",
        )
        # Thermodynamic zero-preservation (0.0 -> 0.0) and exact 2.0x scaling (1.25 -> 2.50) across all 3 axes
        for axis in ("monomer_folding", "complex_folding", "protein_protein_binding"):
            self.assertEqual(calibrate_open_mit_ddg(0.0, axis), 0.0)
            self.assertAlmostEqual(calibrate_open_mit_ddg(1.25, axis), 2.50, places=6)
            self.assertAlmostEqual(calibrate_open_mit_ddg(-0.50, axis), -1.00, places=6)
            self.assertAlmostEqual(calibrate_open_mit_ddg(1.25, axis, calibration_mode="raw"), 1.25, places=6)
        with self.assertRaises(ValueError):
            calibrate_open_mit_ddg(1.0, "unknown_axis")
        with self.assertRaises(ValueError):
            calibrate_open_mit_ddg(1.0, "monomer_folding", calibration_mode="free_intercept")

    def test_stabddg_in_process_dispatch_bypasses_subprocess(self) -> None:
        import os
        import sys
        import types

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            pdb = _write_mini_pdb(tdir / "mini.pdb")
            fake_stab = tdir / "run_stabddg.py"
            fake_thermo = tdir / "custom_inference.py"
            fake_stab.write_text("# stub\n", encoding="utf-8")
            fake_thermo.write_text("# stub\n", encoding="utf-8")

            captured_payloads: list[dict] = []

            def _fake_execute_worker_payload(payload, *, default_models_dir=None):
                captured_payloads.append(dict(payload))
                return {
                    "mode": payload["mode"],
                    "device": "cuda",
                    "results": [{"id": payload["mutations"][0]["id"], "ddg": 1.25, "mc_sd": 0.05}],
                }

            fake_worker_mod = types.ModuleType("comavi.backends._open_ddg_worker")
            fake_worker_mod.execute_worker_payload = _fake_execute_worker_payload

            with (
                patch.dict(os.environ, {"COMAVI_OPEN_DDG_IN_PROCESS": "1"}, clear=False),
                patch.dict(sys.modules, {"comavi.backends._open_ddg_worker": fake_worker_mod}),
                patch.object(StaBddGBackend, "is_torch_available", return_value=True),
                patch("comavi.backends.stab_ddg.subprocess.run") as mock_subproc,
            ):
                backend = StaBddGBackend(
                    stabddg_script=fake_stab,
                    thermompnn_script=fake_thermo,
                    models_dir=tdir,
                    use_worker=True,
                )
                self.assertTrue(backend.in_process)
                res = backend.score_variant(
                    structure_path=pdb,
                    chain_id="A",
                    position=253,
                    ref_aa="C",
                    alt_aa="S",
                )
                mock_subproc.assert_not_called()
                self.assertEqual(len(captured_payloads), 1)
                self.assertEqual(captured_payloads[0]["mode"], "thermompnn_fold")
                self.assertEqual(captured_payloads[0]["models_dir"], str(tdir))
                self.assertEqual(res.status, "ok")
                self.assertAlmostEqual(res.monomer_ddg, 2.50, places=4)
                self.assertAlmostEqual(res.metadata["raw_ddg"], 1.25, places=4)

            # Default (env unset) preserves subprocess mode
            with patch.dict(os.environ, {"COMAVI_OPEN_DDG_IN_PROCESS": ""}, clear=False):
                default_be = StaBddGBackend(models_dir=tdir)
                self.assertFalse(default_be.in_process)


if __name__ == "__main__":
    unittest.main()
