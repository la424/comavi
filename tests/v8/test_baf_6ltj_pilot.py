from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.foldx import inspect_foldx_runtime, write_foldx_inspection
from studies.baf_chd.prepare_6ltj import prepare_6ltj_study
from studies.baf_chd.run_6ltj_protein_pilot import (
    BAF6LTJPilotError,
    load_6ltj_pilot_manifest,
    run_6ltj_pilot,
)

_REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
_SOURCE = _REPOSITORY_ROOT / "validation" / "structures" / "6LTJ.cif.gz"
_MOCK_FOLDX = (
    _REPOSITORY_ROOT
    / "tests"
    / "v8"
    / "fixtures"
    / "mock_foldx_dynamic_groups.sh"
)


class BAF6LTJPilotIntegrationTests(unittest.TestCase):
    def test_eight_variant_pilot_runs_end_to_end(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            study = prepare_6ltj_study(_SOURCE, root / "study")
            runtime = write_foldx_inspection(
                inspect_foldx_runtime(_MOCK_FOLDX),
                root / "runtime",
            )
            output = run_6ltj_pilot(
                study,
                runtime,
                _MOCK_FOLDX,
                root / "pilot",
                number_of_runs=2,
                timeout_seconds=60,
            )
            manifest = load_6ltj_pilot_manifest(output)
            summary = manifest["summary"]
            self.assertEqual(summary["status"], "complete")
            self.assertEqual(summary["variant_count"], 8)
            self.assertEqual(summary["foldx_variant_count"], 5)
            self.assertEqual(summary["successful_foldx_variant_count"], 5)
            self.assertEqual(summary["geometry_only_variant_count"], 3)
            self.assertEqual(summary["structural_result_count"], 20)
            self.assertFalse(
                summary["scientific_contract"][
                    "mutant_protein_dna_energy_estimated"
                ]
            )

            with (output / "pilot_variants.csv").open(
                "r", encoding="utf-8", newline=""
            ) as handle:
                variants = list(csv.DictReader(handle))
            by_variant = {row["variant_id"]: row for row in variants}
            self.assertEqual(set(by_variant), {
                "BAF_ACTB_E117D",
                "BAF_ACTB_N296K",
                "BAF_ACTL6A_R377W",
                "BAF_SMARCA4_R451P",
                "BAF_SMARCA4_T453I",
                "BAF_SMARCA4_A826S",
                "BAF_SMARCA4_T859M",
                "BAF_SMARCA4_T894M",
            })
            geometry_expectations = {
                "BAF_SMARCA4_A826S": 23.9489,
                "BAF_SMARCA4_T859M": 11.2121,
                "BAF_SMARCA4_T894M": 13.0889,
            }
            for variant_id, expected_distance in geometry_expectations.items():
                row = by_variant[variant_id]
                self.assertEqual(
                    row["analysis_mode"],
                    "validated_wildtype_dna_geometry_only",
                )
                self.assertEqual(row["foldx_status"], "not_run_by_design")
                self.assertEqual(row["number_of_runs"], "0")
                self.assertEqual(row["dna_geometry_class"], "distal")
                self.assertAlmostEqual(
                    float(row["minimum_dna_distance_angstrom"]),
                    expected_distance,
                    places=4,
                )

            with (output / "structural_results.csv").open(
                "r", encoding="utf-8", newline=""
            ) as handle:
                results = list(csv.DictReader(handle))
            self.assertEqual(len(results), 20)
            self.assertTrue(all(row["status"] == "success" for row in results))
            self.assertTrue(
                all(row["variant_id"] in by_variant for row in results)
            )
            self.assertTrue((output / "report.html").is_file())

    def test_pilot_manifest_rejects_rehashed_summary_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            study = prepare_6ltj_study(_SOURCE, root / "study")
            runtime = write_foldx_inspection(
                inspect_foldx_runtime(_MOCK_FOLDX),
                root / "runtime",
            )
            output = run_6ltj_pilot(
                study,
                runtime,
                _MOCK_FOLDX,
                root / "pilot",
                number_of_runs=2,
                timeout_seconds=60,
            )
            summary_path = output / "pilot_summary.json"
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            summary["variant_count"] = 9
            summary_path.write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            manifest_path = output / "baf_6ltj_pilot_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            import hashlib

            manifest["output_sha256"]["pilot_summary.json"] = hashlib.sha256(
                summary_path.read_bytes()
            ).hexdigest()
            manifest["summary"] = summary
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaises(BAF6LTJPilotError):
                load_6ltj_pilot_manifest(output)


if __name__ == "__main__":
    unittest.main()
