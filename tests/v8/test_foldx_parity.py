from __future__ import annotations

import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from comavi.cli import main
from comavi.foldx import (
    FoldXExecutionOutputExistsError,
    attest_foldx_protein_runtime,
    load_foldx_runtime_attestation,
)

from foldx_execution_helpers import (
    BINDING_VIEW,
    MONOMER_VIEW,
    SCORING_MOCK,
    SPECS,
)


def _build_fixture(
    root: Path,
    *,
    monomer_expected: float = 1.0,
    include_binding: bool = True,
) -> Path:
    fixture = root / "fixture"
    fixture.mkdir()
    shutil.copytree(MONOMER_VIEW, fixture / "monomer")
    monomer_spec = json.loads((SPECS / "monomer.json").read_text(encoding="utf-8"))
    monomer_spec["number_of_runs"] = 1
    monomer_spec["run_stability_crosscheck"] = False
    (fixture / "monomer_run.json").write_text(
        json.dumps(monomer_spec, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    views = [
        {
            "view_name": "monomer",
            "run_spec": "monomer_run.json",
        }
    ]
    expectations = [
        {
            "metric_name": "ddg_monomer",
            "view_name": "monomer",
            "axis": "monomer_stability",
            "partner_group_id": None,
            "expected_value": monomer_expected,
            "units": "kcal/mol",
        }
    ]
    if include_binding:
        shutil.copytree(BINDING_VIEW, fixture / "binding")
        binding_spec = json.loads(
            (SPECS / "binding.json").read_text(encoding="utf-8")
        )
        binding_spec["number_of_runs"] = 1
        binding_spec["run_stability_crosscheck"] = False
        (fixture / "binding_run.json").write_text(
            json.dumps(binding_spec, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        views.append(
            {
                "view_name": "binding",
                "run_spec": "binding_run.json",
            }
        )
        expectations.extend(
            [
                {
                    "metric_name": "ddg_complex",
                    "view_name": "binding",
                    "axis": "complex_folding",
                    "partner_group_id": None,
                    "expected_value": 1.0,
                    "units": "kcal/mol",
                },
                {
                    "metric_name": "ddg_binding",
                    "view_name": "binding",
                    "axis": "protein_protein_binding",
                    "partner_group_id": binding_spec["partner_group_ids"][0],
                    "expected_value": 1.0,
                    "units": "kcal/mol",
                },
            ]
        )
    manifest = {
        "scope": "comavi_v8_real_foldx_runtime_parity_fixture_v1",
        "views": views,
        "metric_expectations": expectations,
    }
    (fixture / "FIXTURE_PROVENANCE.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return fixture


class FoldXRuntimeParityTests(unittest.TestCase):
    def test_fresh_repeatable_fixture_passes_and_is_hash_verified(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = _build_fixture(root)
            output = root / "attestation"
            outcome = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=output,
                repeats=2,
            )
            repeated = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=root / "attestation_repeated",
                repeats=2,
            )
            manifest = load_foldx_runtime_attestation(output)
            report = json.loads(
                (output / "foldx_runtime_attestation.json").read_text(
                    encoding="utf-8"
                )
            )

        self.assertEqual(outcome.summary["status"], "pass")
        self.assertEqual(
            outcome.summary["attestation_id"],
            repeated.summary["attestation_id"],
        )
        self.assertTrue(outcome.summary["fresh_execution_observed"])
        self.assertTrue(outcome.summary["runtime_execution_attested"])
        self.assertTrue(outcome.summary["historical_parity_established"])
        self.assertFalse(outcome.summary["scientifically_validated"])
        self.assertEqual(len(report["runs"]), 4)
        self.assertEqual(len(report["metrics"]), 3)
        self.assertEqual(manifest["summary"], outcome.summary)

    def test_repeatable_historical_difference_requires_review(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = _build_fixture(
                root,
                monomer_expected=2.0,
                include_binding=False,
            )
            outcome = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=root / "attestation",
                repeats=2,
            )
        self.assertEqual(outcome.summary["status"], "review_required")
        self.assertTrue(outcome.summary["fresh_execution_observed"])
        self.assertFalse(outcome.summary["runtime_execution_attested"])
        self.assertFalse(outcome.summary["historical_parity_established"])

    def test_fresh_execution_failure_writes_auditable_failed_attestation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_OMIT_REPAIR": "1"},
            clear=False,
        ):
            root = Path(tmp)
            fixture = _build_fixture(root, include_binding=False)
            output = root / "attestation"
            outcome = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=output,
                repeats=2,
            )
            report = json.loads(
                (output / "foldx_runtime_attestation.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], "fail")
        self.assertFalse(outcome.summary["fresh_execution_observed"])
        self.assertTrue(
            any(item["code"] == "fresh_execution_failed" for item in report["issues"])
        )


    def test_foldx5_unmaterialized_rotabase_is_informational(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_AUTOGENERATE_ROTABASE": "0"},
            clear=False,
        ):
            root = Path(tmp)
            fixture = _build_fixture(root, include_binding=False)
            output = root / "attestation"
            outcome = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=output,
                repeats=2,
            )
            report = json.loads(
                (output / "foldx_runtime_attestation.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], "pass")
        self.assertTrue(
            any(
                item["code"] == "foldx5_auto_rotabase_not_materialized"
                and item["severity"] == "info"
                for item in report["issues"]
            )
        )

    def test_valid_version_output_with_exit_255_still_attests(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = root / "mock_foldx_exit_255.sh"
            script = SCORING_MOCK.read_text(encoding="utf-8")
            original = (
                'if [ "$#" -eq 1 ] && [ "$1" = "--version" ]; then\n'
                "    printf '%s\\n' 'FoldX 5.1'\n"
                "    exit 0\n"
                "fi"
            )
            replacement = original.replace("exit 0", "exit 255")
            self.assertIn(original, script)
            binary.write_text(
                script.replace(original, replacement, 1),
                encoding="utf-8",
            )
            binary.chmod(0o755)
            fixture = _build_fixture(root, include_binding=False)
            outcome = attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=binary,
                output_directory=root / "attestation",
                repeats=2,
            )
            report = json.loads(
                (
                    root
                    / "attestation"
                    / "foldx_runtime_attestation.json"
                ).read_text(encoding="utf-8")
            )

        self.assertEqual(outcome.summary["status"], "pass")
        self.assertTrue(outcome.summary["runtime_execution_attested"])
        self.assertFalse(
            any(
                item["code"] == "runtime_compatibility_review_required"
                for item in report["issues"]
            )
        )

    def test_controlled_execution_exception_still_writes_failed_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = _build_fixture(root, include_binding=False)
            output = root / "attestation"
            with patch(
                "comavi.foldx.parity.run_foldx_protein",
                side_effect=OSError("simulated launch failure"),
            ):
                outcome = attest_foldx_protein_runtime(
                    fixture_directory=fixture,
                    binary=SCORING_MOCK,
                    output_directory=output,
                    repeats=2,
                )
            report = json.loads(
                (output / "foldx_runtime_attestation.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], "fail")
        self.assertTrue(
            any(
                item["code"] == "fresh_execution_exception"
                for item in report["issues"]
            )
        )

    def test_tampered_bundle_is_rejected_before_forced_replacement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = _build_fixture(root, include_binding=False)
            output = root / "attestation"
            attest_foldx_protein_runtime(
                fixture_directory=fixture,
                binary=SCORING_MOCK,
                output_directory=output,
                repeats=2,
            )
            (output / "foldx_runtime_attestation_summary.json").write_text(
                "{}\n",
                encoding="utf-8",
            )
            with self.assertRaises(FoldXExecutionOutputExistsError):
                attest_foldx_protein_runtime(
                    fixture_directory=fixture,
                    binary=SCORING_MOCK,
                    output_directory=output,
                    repeats=2,
                    overwrite=True,
                )

    def test_cli_review_gate_and_allow_review(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = _build_fixture(
                root,
                monomer_expected=2.0,
                include_binding=False,
            )
            blocked = main(
                [
                    "foldx",
                    "attest-protein-runtime",
                    "--fixture",
                    str(fixture),
                    "--binary",
                    str(SCORING_MOCK),
                    "--out",
                    str(root / "blocked"),
                    "--json",
                ]
            )
            allowed = main(
                [
                    "foldx",
                    "attest-protein-runtime",
                    "--fixture",
                    str(fixture),
                    "--binary",
                    str(SCORING_MOCK),
                    "--out",
                    str(root / "allowed"),
                    "--allow-review",
                    "--json",
                ]
            )
        self.assertEqual(blocked, 3)
        self.assertEqual(allowed, 0)


class FoldXRealRuntimeAdjudicationRecordTests(unittest.TestCase):
    def test_pr09_adjudication_record_preserves_real_parity_boundaries(self) -> None:
        record_path = (
            Path(__file__).parents[2]
            / "validation"
            / "foldx"
            / "pr09_real_runtime_adjudication.json"
        )
        record = json.loads(record_path.read_text(encoding="utf-8"))
        evidence = record["execution_evidence"]
        adjudication = record["adjudication"]

        self.assertEqual(evidence["successful_run_count"], 4)
        self.assertTrue(evidence["fresh_execution_observed"])
        self.assertTrue(evidence["all_metrics_repeatable"])
        self.assertTrue(evidence["all_metrics_match_historical_fixture"])
        self.assertEqual(
            {item["metric_name"] for item in evidence["metrics"]},
            {"ddg_monomer", "ddg_fold_mdfi", "ddg_binding_mdfi"},
        )
        self.assertEqual(
            adjudication["conclusion"],
            "protein_runtime_execution_parity_established_pending_pr09_bundle_rerun",
        )
        self.assertTrue(adjudication["requires_fresh_pr09_attestation"])
        self.assertFalse(adjudication["scientifically_validated"])
        self.assertFalse(adjudication["dna_execution_attested"])


if __name__ == "__main__":
    unittest.main()
