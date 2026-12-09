"""Offline unit tests for COMAVI v9 PR-2: generic variant collapse & pluggable EnergyBackends."""

from __future__ import annotations

import io
import json
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from comavi.backends import (
    FoldX51Backend,
    GeometryOnlyBackend,
    MissingBackendDependencyError,
    StaBddGBackend,
    get_backend,
    list_backends,
)
from comavi.cli import main as cli_main
from comavi.summarize import collapse_variant_results, write_collapsed_summary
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

        # 2. ROCK2 T367M: binding clash-gated AND fold CI-failed -> clean ISDS & dominant_ddg excluded
        t367m = by_key[("rock2", "T367M")]
        self.assertTrue(pd.isna(t367m["clean_max_isds_v1"]))
        self.assertEqual(t367m["dominant_axis"], "none")
        self.assertTrue(pd.isna(t367m["dominant_ddg"]))
        self.assertIn("wt_clash_fail(shroom3_rock2)", t367m["qc_flags"])
        self.assertIn("ci_fail:complex_folding(shroom3_rock2)", t367m["qc_flags"])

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
        self.assertIn("clean_max_isds_v1", out.columns)
        self.assertIn("partner_breakdown", out.columns)
        self.assertEqual(len(out.columns), 17)

    def test_cli_summarize_end_to_end_and_version(self) -> None:
        self.assertEqual(ENGINE_VERSION, "9.0.0a4")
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


class TestEnergyBackends(unittest.TestCase):
    """Tests for pluggable EnergyBackend registry, GeometryOnly, FoldX51, and StaBddG adapters."""

    def test_backend_registry_and_metadata(self) -> None:
        reg = list_backends()
        self.assertEqual(set(reg.keys()), {"foldx51", "geometry_only", "stab_ddg"})
        self.assertEqual(reg["foldx51"]["validation_status"], "validated_canonical")
        self.assertEqual(reg["foldx51"]["license_type"], "proprietary_academic")
        self.assertEqual(reg["geometry_only"]["validation_status"], "triage_only")
        self.assertEqual(reg["geometry_only"]["license_type"], "open")
        self.assertEqual(reg["stab_ddg"]["validation_status"], "experimental_unbenchmarked")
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
        self.assertEqual(backend.validation_status, "experimental_unbenchmarked")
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
                input_csv=in_csv,
                output_csv=root / "out.csv",
                chain_a="A",
                partner_chains=("B",),
            )
            self.assertIn("--chains", cmd)
            self.assertEqual(cmd[cmd.index("--chains") + 1], "A_B")
            self.assertEqual(cmd[cmd.index("--device") + 1], "cuda:0")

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


if __name__ == "__main__":
    unittest.main()
