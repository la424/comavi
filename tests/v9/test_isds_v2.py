"""Offline unit tests for ADR 0024 ISDS-v2 open-backend composite score & dual firewall."""

from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from comavi.backends import BackendEnergyResult
from comavi.monomer import run_monomer_evaluation
from comavi.multimer import MultimerRunConfig, run_multimer_pipeline
from comavi.scoring import (
    ISDS_V2_ANCHOR_KCAL,
    ISDS_V2_VERSION,
    compute_isds_v2,
    is_isds_v2_eligible,
)
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui.app import run_monomer_triage_for_ui, summarize_uploaded_results_for_ui
from comavi.version import ENGINE_VERSION

REPO = Path(__file__).resolve().parents[2]


def _write_mini_complex_pdb(path: Path) -> None:
    """Minimal 2-chain complex (A target + B partner + ZN HETATM coordinating A:253)."""

    lines: list[str] = []
    serial = 1

    def add_atom(
        rec: str,
        aname: str,
        rname: str,
        ch: str,
        resseq: int,
        x: float,
        y: float,
        z: float,
        bfac: float,
        elem: str,
    ) -> None:
        nonlocal serial
        an = "ZN  " if elem == "ZN" else (f" {aname:<3s}" if len(aname) < 4 else aname)
        lines.append(
            f"{rec:<6s}{serial:5d} {an:4s} {rname:>3s} {ch:1s}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{bfac:6.2f}          {elem:>2s}  \n"
        )
        serial += 1

    # Chain A: buried Zn-coordinating C253 + interface K405 + disordered S100
    add_atom("ATOM", "CA", "SER", "A", 100, -30.0, 0.0, 0.0, 35.0, "C")
    add_atom("ATOM", "CA", "CYS", "A", 253, 2.5, 2.5, 2.5, 92.0, "C")
    add_atom("ATOM", "SG", "CYS", "A", 253, 1.3, 1.3, 1.3, 92.0, "S")
    for idx in range(1, 14):
        rseq = 254 + idx
        dx = ((idx % 3) - 1) * 1.6
        dy = (((idx // 3) % 3) - 1) * 1.6
        dz = (((idx // 9) % 2) * 2 - 1) * 1.5
        add_atom("ATOM", "CA", "LEU", "A", rseq, 2.5 + dx, 2.5 + dy, 2.5 + dz, 91.0, "C")
    add_atom("ATOM", "CA", "LYS", "A", 405, 18.0, 0.0, 0.0, 88.0, "C")
    add_atom("ATOM", "NZ", "LYS", "A", 405, 19.5, 0.0, 0.0, 88.0, "N")
    lines.append("TER\n")

    # Chain B partner contacting A:405 within 5.0 Å
    add_atom("ATOM", "CA", "GLU", "B", 10, 23.0, 0.0, 0.0, 85.0, "C")
    add_atom("ATOM", "OE1", "GLU", "B", 10, 22.0, 0.0, 0.0, 85.0, "O")
    lines.append("TER\n")

    # Coordinated ZN ion at origin (2.25 Å from A:253 SG)
    add_atom("HETATM", "ZN", "ZN", "Z", 501, 0.0, 0.0, 0.0, 95.0, "ZN")
    lines.append("TER\nEND\n")
    path.write_text("".join(lines), encoding="utf-8")


class TestISDSv2AndDualFirewall(unittest.TestCase):
    def test_version_and_exact_parity_with_adr0024_evaluation(self) -> None:
        self.assertEqual(ENGINE_VERSION, "9.1.0b2")
        self.assertEqual(ISDS_V2_VERSION, "ISDS-v2")
        self.assertEqual(ISDS_V2_ANCHOR_KCAL, 2.5)

        # 1. Exact analytical parity (< 1e-9) on operating cutoff & tie-break
        at_cut = compute_isds_v2(
            "Tier 2",
            {"monomer": 2.5},
            energy_backend="stab_ddg",
            calibration_mode="uniform_2x_adr0023",
            evaluation_scope="monomer_only",
        )
        self.assertTrue(at_cut.isds_v2_eligible)
        self.assertTrue(at_cut.isds_v2_available)
        self.assertAlmostEqual(at_cut.isds_v2_energy_ratio_uncapped, 1.0, places=9)
        self.assertAlmostEqual(at_cut.isds_v2_energy_component, 0.5, places=9)
        self.assertAlmostEqual(at_cut.isds_v2_context_component, 2.0 / 3.0, places=8)
        self.assertAlmostEqual(at_cut.isds_v2, 0.5 * (0.5 + 2.0 / 3.0), places=8)
        self.assertEqual(at_cut.isds_v2_dominant_axis, "monomer")
        self.assertEqual(at_cut.isds_v2_scope, "monomer_only")
        self.assertFalse(at_cut.isds_v2_metal_caveat)

        # 2. Exact parity against all 28 cached 2OCJ monomer rows (including C242S = 0.442449)
        csv_2ocj = REPO / "validation" / "isds_v2" / "results" / "2ocj_monomer_isds_v2.csv"
        self.assertTrue(csv_2ocj.is_file(), f"Missing {csv_2ocj}")
        df_2ocj = pd.read_csv(csv_2ocj)
        self.assertEqual(len(df_2ocj), 28)
        for _, row in df_2ocj.iterrows():
            res = compute_isds_v2(
                row["comavi_tier"],
                {"monomer": float(row["thermompnn_cal_2x_ddg"])},
                energy_backend="stab_ddg",
                calibration_mode="uniform_2x_adr0023",
                evaluation_scope="monomer_only",
                metal_coordinating=bool(row["metal_coordinating"]),
                evaluable=bool(row["evaluable"]),
            )
            self.assertTrue(res.isds_v2_available)
            self.assertTrue(res.isds_v2_eligible)
            # CSV rounded to 6 decimals; verify exact formula parity to < 1e-9 and CSV parity to < 1e-6
            expected_r = abs(float(row["thermompnn_cal_2x_ddg"])) / 2.5
            expected_e = expected_r / (1.0 + expected_r)
            expected_c = (4.0 - float(row["tier_number"])) / 3.0
            expected_s = round(0.5 * (expected_e + expected_c), 8)
            self.assertLess(abs(res.isds_v2 - expected_s), 1e-9)
            self.assertLess(abs(res.isds_v2 - float(row["isds_v2"])), 1e-6)
            if row["mutation"] == "C242S":
                self.assertAlmostEqual(res.isds_v2, 0.442449, places=5)
                self.assertTrue(res.isds_v2_metal_caveat)
                self.assertLess(res.isds_v2_dominant_signed_ddg, 0.0)

        # 3. Verify ADR0024_evaluation_summary.json top benign MSH2 N127S = 0.4808 (K618E withdrawn in v14.0)
        adr24_json = REPO / "validation" / "isds_v2" / "results" / "ADR0024_evaluation_summary.json"
        self.assertTrue(adr24_json.is_file())
        summary = json.loads(adr24_json.read_text(encoding="utf-8"))
        top_ben = summary["methods"]["V2-Primary"]["benign"]["top3_benign"][0]
        self.assertEqual(top_ben["variant"], "N127S")
        self.assertAlmostEqual(top_ben["score"], 0.4808, places=4)
        self.assertAlmostEqual(summary["methods"]["V2-Primary"]["benign"]["mlh1_k618e_score"], 0.5750, places=4)
        # Recompute from benchmark_61_open_vs_foldx.csv K618E calibrated energies -> < 1e-9 parity
        b61 = pd.read_csv(REPO / "validation" / "open_backend_benchmark" / "results" / "benchmark_61_open_vs_foldx.csv")
        r_k = b61[(b61["system"] == "mlh1_pms2") & (b61["variant"] == "K618E")].iloc[0]
        res_k = compute_isds_v2(
            r_k["comavi_tier"],
            [
                ("monomer", "", float(r_k["open_ddg_monomer_thermompnn"]) / 0.5),
                ("complex_context", "pms2", float(r_k["open_ddg_fold_complex_stabddg"]) / 0.5),
                ("binding", "pms2", float(r_k["open_ddg_binding_pms2"]) / 0.5),
            ],
            energy_backend="stab_ddg",
            calibration_mode="uniform_2x_adr0023",
            evaluation_scope="multimer_complex",
        )
        self.assertAlmostEqual(res_k.isds_v2, 0.5750, places=4)
        self.assertEqual(res_k.isds_v2_dominant_axis, "monomer")

    def test_hard_dual_version_epistemic_firewall_all_five_regimes(self) -> None:
        # 1. stab_ddg + uniform_2x_adr0023 -> isds_v1_eligible=False, isds_v2_eligible=True
        self.assertTrue(is_isds_v2_eligible("stab_ddg", "uniform_2x_adr0023"))
        v2_ok = compute_isds_v2(
            "Tier 1",
            {"monomer": 3.0},
            energy_backend="stab_ddg",
            calibration_mode="uniform_2x_adr0023",
            evaluation_scope="monomer_only",
        )
        self.assertTrue(v2_ok.isds_v2_eligible)
        self.assertTrue(v2_ok.isds_v2_available)
        self.assertIsNotNone(v2_ok.isds_v2)

        # 2. foldx51 (apo) -> isds_v2_eligible=False
        self.assertFalse(is_isds_v2_eligible("foldx51", ""))
        v2_fx = compute_isds_v2(
            "Tier 1",
            {"monomer": 3.0},
            energy_backend="foldx51",
            calibration_mode="",
            evaluation_scope="multimer_complex",
        )
        self.assertFalse(v2_fx.isds_v2_eligible)
        self.assertFalse(v2_fx.isds_v2_available)
        self.assertIsNone(v2_fx.isds_v2)

        # 3. foldx51 (holo_zn) -> both ineligible
        self.assertFalse(is_isds_v2_eligible("foldx51", "holo_zn"))

        # 4. geometry_only -> both ineligible
        self.assertFalse(is_isds_v2_eligible("geometry_only", ""))

        # 5. raw uncalibrated stab_ddg -> both ineligible
        self.assertFalse(is_isds_v2_eligible("stab_ddg", "raw"))
        v2_raw = compute_isds_v2(
            "Tier 1",
            {"monomer": 1.5},
            energy_backend="stab_ddg",
            calibration_mode="raw",
            evaluation_scope="monomer_only",
        )
        self.assertFalse(v2_raw.isds_v2_eligible)
        self.assertFalse(v2_raw.isds_v2_available)
        self.assertIsNone(v2_raw.isds_v2)

        # 6. Non-evaluable (pLDDT < 50) or failed QC suppresses score even on eligible regime
        v2_idr = compute_isds_v2(
            "Tier 4",
            {"monomer": 3.0},
            energy_backend="stab_ddg",
            calibration_mode="uniform_2x_adr0023",
            evaluation_scope="monomer_only",
            evaluable=False,
        )
        self.assertTrue(v2_idr.isds_v2_eligible)
        self.assertFalse(v2_idr.isds_v2_available)
        self.assertIsNone(v2_idr.isds_v2)

        # Verify collapse_variant_results enforces mutual exclusivity across all 5 regimes
        cases = [
            ("stab_ddg", "uniform_2x_adr0023", "apo", False, True),
            ("foldx51", "", "apo", True, False),
            ("foldx51", "", "holo_zn", False, False),
            ("geometry_only", "", "apo", False, False),
            ("stab_ddg", "raw", "apo", False, False),
        ]
        for backend, cal, cofac, exp_v1, exp_v2 in cases:
            df = pd.DataFrame(
                [
                    {
                        "gene": "ZIC3",
                        "variant": "K405E",
                        "system": "zic3_gli3",
                        "energy_backend": backend,
                        "calibration_mode": cal,
                        "cofactor_mode": cofac,
                        "evaluable": True,
                        "comavi_tier": "Tier 2",
                        "comavi_score": 3.5,
                        "best_plddt": 88.0,
                        "ddg_binding": 2.5,
                        "isds_v1": 0.65,
                        "isds_dominant_axis": "binding",
                        "isds_v2": 0.5833,
                        "isds_v2_dominant_axis": "binding",
                        "metal_coordinating": False,
                    }
                ]
            )
            col = collapse_variant_results(df, qc_strict=True)
            row = col.iloc[0]
            self.assertEqual(bool(row["isds_v1_eligible"]), exp_v1, f"v1 mismatch for {backend}/{cal}/{cofac}")
            self.assertEqual(bool(row["isds_v2_eligible"]), exp_v2, f"v2 mismatch for {backend}/{cal}/{cofac}")
            if exp_v1:
                self.assertAlmostEqual(float(row["clean_max_isds_v1"]), 0.65, places=4)
            else:
                self.assertTrue(math.isnan(float(row["clean_max_isds_v1"])))
            if exp_v2:
                self.assertAlmostEqual(float(row["clean_max_isds_v2"]), 0.5833, places=4)
            else:
                self.assertTrue(math.isnan(float(row["clean_max_isds_v2"])))

    def test_end_to_end_monomer_multimer_and_summarize_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory(prefix="comavi_isds_v2_e2e_") as tmp:
            tdir = Path(tmp)
            pdb = tdir / "mini_complex.pdb"
            _write_mini_complex_pdb(pdb)

            # 1. Monomer pipeline schema alignment (geometry_only -> isds_v2 ineligible, CSV unified)
            mono_out = tdir / "mono_out"
            m_res = run_monomer_evaluation(
                [
                    {"gene": "ZIC3", "ref_aa": "C", "position": 253, "alt_aa": "S"},
                    {"gene": "ZIC3", "ref_aa": "K", "position": 405, "alt_aa": "E"},
                ],
                structure_path=pdb,
                chain_id="A",
                geometry_only=True,
                offline=True,
                out_dir=mono_out,
            )
            m_df = pd.read_csv(mono_out / "monomer_results.csv")
            for col in (
                "variant", "system", "energy_backend", "calibration_mode", "cofactor_mode",
                "isds_v1_eligible", "ddg_monomer", "isds_v2", "isds_v2_eligible",
                "isds_v2_scope", "isds_v2_metal_caveat", "idr_functional_motifs", "qc_flags",
            ):
                self.assertIn(col, m_df.columns)
            self.assertEqual(m_df.iloc[0]["energy_backend"], "geometry_only")
            self.assertFalse(bool(m_df.iloc[0]["isds_v1_eligible"]))
            self.assertFalse(bool(m_df.iloc[0]["isds_v2_eligible"]))
            self.assertTrue(bool(m_df.iloc[0]["isds_v2_metal_caveat"]))  # C253S coordinates ZN
            self.assertEqual(len(m_res.records), 2)

            # 2. Tab 1 Monomer stab_ddg path emits live ISDS-v2 + metal caveat + collapses cleanly
            class _MockStabBackend:
                validation_status = "validated_open_alternative"

                def score_variant(self, **kwargs):
                    pos = kwargs["position"]
                    raw = -0.35 if pos == 253 else 1.50
                    cal = raw / 0.50
                    return BackendEnergyResult(
                        backend_name="stab_ddg",
                        variant_id=kwargs["variant_id"],
                        status="ok",
                        energetics_status="computed",
                        validation_status="validated_open_alternative",
                        license_type="MIT",
                        monomer_ddg=cal,
                        monomer_sd=0.0,
                        metadata={
                            "raw_ddg": raw,
                            "calibrated_ddg": cal,
                            "calibration_mode": "uniform_2x_adr0023",
                        },
                    )

            with patch("comavi.ui.app.get_backend", return_value=_MockStabBackend()):
                ui_mono = run_monomer_triage_for_ui(
                    variants_text="C253S, K405E",
                    gene_name="ZIC3",
                    structure_path=pdb,
                    chain_id="A",
                    backend_name="stab_ddg",
                    offline=True,
                )
            ui_mono_df = pd.DataFrame(ui_mono["records"])
            self.assertTrue(bool(ui_mono_df["isds_v2_eligible"].all()))
            self.assertTrue(bool(ui_mono_df["isds_v2_available"].all()))
            self.assertTrue((ui_mono_df["isds_v2_scope"] == "monomer_only").all())
            c253_row = ui_mono_df[ui_mono_df["variant"] == "C253S"].iloc[0]
            self.assertTrue(bool(c253_row["isds_v2_metal_caveat"]))
            self.assertIsNotNone(c253_row["isds_v2"])

            col_mono = collapse_variant_results(ui_mono_df, qc_strict=True)
            self.assertFalse(bool(col_mono["isds_v1_eligible"].any()))
            self.assertTrue(bool(col_mono["isds_v2_eligible"].all()))
            self.assertTrue(col_mono["clean_max_isds_v1"].isna().all())
            self.assertTrue(col_mono["clean_max_isds_v2"].notna().all())
            c253_col = col_mono[col_mono["variant"] == "C253S"].iloc[0]
            self.assertTrue(bool(c253_col["isds_v2_metal_caveat"]))

            # 3. Multimer pipeline (stab_ddg vs foldx51 apo vs holo_zn) + summarize + MixedBackendError
            def _mock_stab_runner(**_kw):
                return {
                    "zic3_C253S": {
                        "raw_ddg_monomer": -0.30,
                        "raw_ddg_complex_folding": 2.25,
                        "raw_ddg_complex_folding_sd": 0.10,
                        "raw_ddg_binding": 0.05,
                        "raw_ddg_binding_sd": 0.02,
                    },
                    "zic3_K405E": {
                        "raw_ddg_monomer": 0.10,
                        "raw_ddg_complex_folding": 0.40,
                        "raw_ddg_complex_folding_sd": 0.05,
                        "raw_ddg_binding": 1.60,
                        "raw_ddg_binding_sd": 0.08,
                    },
                }

            mm_stab = run_multimer_pipeline(
                MultimerRunConfig(
                    structure_path=pdb,
                    target_chain="A",
                    partner_chains=["B"],
                    variants="C253S, K405E, S100P",
                    gene="ZIC3",
                    backend_name="stab_ddg",
                    offline=True,
                    stab_ddg_runner=_mock_stab_runner,
                )
            )
            self.assertFalse(mm_stab.isds_v1_eligible)
            self.assertTrue(mm_stab.isds_v2_eligible)
            df_mm_stab = mm_stab.to_dataframe()
            by_v = {r["variant"]: r for _, r in df_mm_stab.iterrows()}
            self.assertTrue(bool(by_v["C253S"]["isds_v2_available"]))
            self.assertTrue(bool(by_v["C253S"]["isds_v2_metal_caveat"]))
            self.assertEqual(by_v["C253S"]["isds_v2_scope"], "multimer_complex")
            self.assertTrue(bool(by_v["K405E"]["isds_v2_available"]))
            self.assertEqual(by_v["K405E"]["isds_v2_dominant_axis"], "binding")
            self.assertFalse(bool(by_v["S100P"]["isds_v2_available"]))  # pLDDT 35 < 50
            self.assertTrue(pd.isna(by_v["S100P"]["isds_v2"]))

            ui_sum_v2 = summarize_uploaded_results_for_ui(df_mm_stab, qc_strict=True)
            self.assertFalse(ui_sum_v2["isds_v1_eligible"])
            self.assertTrue(ui_sum_v2["isds_v2_eligible"])
            c_df = ui_sum_v2["collapsed_df"]
            self.assertTrue(c_df["clean_max_isds_v1"].isna().all())
            self.assertAlmostEqual(
                float(c_df[c_df["variant"] == "K405E"].iloc[0]["clean_max_isds_v2"]),
                0.4474,
                places=4,
            )
            self.assertTrue(pd.isna(c_df[c_df["variant"] == "S100P"].iloc[0]["clean_max_isds_v2"]))

            # FoldX 5.1 apo multimer -> isds_v2 strictly unavailable & NaN in summarize
            def _mock_fx_runner(**_kw):
                return {
                    "zic3_K405E": {
                        "monomer_ddg": 0.2,
                        "monomer_sd": 0.05,
                        "complex_fold_ddg": 0.4,
                        "complex_fold_sd": 0.05,
                        "binding_ddg": 3.1,
                        "binding_sd": 0.10,
                        "wt_interaction_energy": -10.0,
                        "wt_vdw_clash": 2.0,
                    }
                }

            mm_fx = run_multimer_pipeline(
                MultimerRunConfig(
                    structure_path=pdb,
                    target_chain="A",
                    partner_chains=["B"],
                    variants="K405E",
                    gene="ZIC3",
                    backend_name="foldx51",
                    cofactor_mode="apo",
                    offline=True,
                    foldx_runner=_mock_fx_runner,
                )
            )
            self.assertTrue(mm_fx.isds_v1_eligible)
            self.assertFalse(mm_fx.isds_v2_eligible)
            df_mm_fx = mm_fx.to_dataframe()
            self.assertTrue(pd.isna(df_mm_fx.iloc[0]["isds_v2"]))

            # Mixing stab_ddg + foldx51 fails closed and masks BOTH isds_v1 and isds_v2 on override
            mixed = pd.concat([df_mm_stab[df_mm_stab["variant"] == "K405E"], df_mm_fx], ignore_index=True)
            with self.assertRaises(MixedBackendError):
                collapse_variant_results(mixed, qc_strict=True)
            mixed_out = collapse_variant_results(mixed, qc_strict=True, allow_mixed_backends=True)
            self.assertFalse(bool(mixed_out.iloc[0]["isds_v1_eligible"]))
            self.assertFalse(bool(mixed_out.iloc[0]["isds_v2_eligible"]))
            self.assertTrue(math.isnan(float(mixed_out.iloc[0]["clean_max_isds_v1"])))
            self.assertTrue(math.isnan(float(mixed_out.iloc[0]["clean_max_isds_v2"])))
            self.assertIn("mixed_backend_override", mixed_out.iloc[0]["qc_flags"])


if __name__ == "__main__":
    unittest.main()
