from __future__ import annotations

import csv
import json
import math
import unittest
from pathlib import Path


class RealBAFPR13FixtureTests(unittest.TestCase):
    def setUp(self) -> None:
        self.root = (
            Path(__file__).resolve().parents[2]
            / "validation"
            / "foldx"
            / "baf_6ltj_real_pr13"
        )

    def test_real_pilot_contract(self) -> None:
        summary = json.loads(
            (self.root / "pilot_summary.json").read_text(encoding="utf-8")
        )
        self.assertEqual(summary["status"], "complete")
        self.assertEqual(summary["variant_count"], 8)
        self.assertEqual(summary["foldx_variant_count"], 5)
        self.assertEqual(summary["successful_foldx_variant_count"], 5)
        self.assertEqual(summary["geometry_only_variant_count"], 3)
        self.assertEqual(summary["number_of_runs_per_foldx_variant"], 5)
        self.assertEqual(summary["structural_result_count"], 20)
        self.assertFalse(
            summary["scientific_contract"]["mutant_protein_dna_energy_estimated"]
        )
        self.assertFalse(summary["scientific_contract"]["isds_v1_modified"])

    def test_real_foldx_values_are_pinned(self) -> None:
        with (self.root / "structural_results.csv").open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 20)
        self.assertTrue(all(row["status"] == "success" for row in rows))
        values = {
            (row["submitted_variant_id"], row["metric_name"]): float(row["value"])
            for row in rows
            if row["metric_name"] != "foldx_analysecomplex_ddg"
        }
        expected = {
            ("BAF_ACTB_E117D", "foldx_buildmodel_ddg"): 1.429762,
            ("BAF_ACTB_E117D", "foldx_stability_delta"): 1.4254,
            ("BAF_ACTB_N296K", "foldx_buildmodel_ddg"): 1.34473,
            ("BAF_ACTB_N296K", "foldx_stability_delta"): 1.1654,
            ("BAF_ACTL6A_R377W", "foldx_buildmodel_ddg"): 0.09248845,
            ("BAF_ACTL6A_R377W", "foldx_stability_delta"): 0.0344,
            ("BAF_SMARCA4_R451P", "foldx_buildmodel_ddg"): 2.603796,
            ("BAF_SMARCA4_R451P", "foldx_stability_delta"): 3.1032,
            ("BAF_SMARCA4_T453I", "foldx_buildmodel_ddg"): -0.8860336,
            ("BAF_SMARCA4_T453I", "foldx_stability_delta"): -0.9502,
        }
        self.assertEqual(set(values), set(expected))
        for key, reference in expected.items():
            self.assertTrue(
                math.isclose(values[key], reference, rel_tol=0.0, abs_tol=1e-9),
                (key, values[key], reference),
            )

    def test_original_gpn_status_is_not_accepted_as_true_absence(self) -> None:
        summary = json.loads(
            (self.root / "external_validation_summary_original.json").read_text(
                encoding="utf-8"
            )
        )
        self.assertEqual(summary["gpn_star_live"], "fail")
        self.assertEqual(summary["overall_status"], "review_required")
        self.assertEqual(summary["baf_6ltj_pilot"], "pass")
