from __future__ import annotations

import json
import unittest
from pathlib import Path


class BenchmarkDriftGateContractTests(unittest.TestCase):
    def setUp(self) -> None:
        self.record = json.loads(
            (
                Path(__file__).parents[2]
                / "validation"
                / "benchmark"
                / "v7_7_finalize_drift_gate.json"
            ).read_text(encoding="utf-8")
        )

    def test_local_benchmark_restructure_does_not_change_shared_execution(self) -> None:
        self.assertEqual(self.record["status"], "pass")
        self.assertFalse(self.record["shared_calculation_engine_changed"])
        self.assertFalse(self.record["chd_public_execution_surface_changed"])
        self.assertFalse(self.record["benchmark_execution_surface_changed"])
        self.assertFalse(self.record["working_tree_dirty"])
        self.assertTrue(self.record["benchmark_analysis_or_results_changed"])

    def test_gate_is_pinned_to_exact_local_and_frozen_commits(self) -> None:
        self.assertEqual(
            self.record["baseline_commit"],
            "63c67fe33b6983d9e76b464a3ee12223dd98a9ff",
        )
        self.assertEqual(
            self.record["head_commit"],
            "7f60a4e93576591b16734ac8c9c61a7786e27c20",
        )
        self.assertEqual(self.record["branch"], "v7.7-finalize")
        self.assertEqual(self.record["committed_change_count"], 203)

    def test_category_counts_are_internally_consistent(self) -> None:
        counts = self.record["category_counts"]
        self.assertEqual(sum(counts.values()), self.record["committed_change_count"])
        self.assertEqual(counts["shared_calculation_engine"], 0)
        self.assertEqual(counts["chd_public_execution_surface"], 0)
        self.assertEqual(counts["benchmark_execution_surface"], 0)


if __name__ == "__main__":
    unittest.main()
