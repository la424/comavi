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
    FoldXExecutionError,
    FoldXExecutionOutputExistsError,
    inspect_foldx_runtime,
    load_foldx_execution_manifest,
    run_foldx_protein,
    write_foldx_inspection,
)

from foldx_execution_helpers import create_execution_inputs


class FoldXProteinExecutionTests(unittest.TestCase):
    def _run(self, root: Path, **kwargs):
        inputs = create_execution_inputs(root, **kwargs)
        output = root / "execution"
        outcome = run_foldx_protein(
            prepared_view_directory=inputs["view"],
            runtime_directory=inputs["runtime"],
            binary=inputs["binary"],
            specification_path=inputs["spec"],
            output_directory=output,
        )
        return inputs, output, outcome

    def test_successful_monomer_run_is_hashed_and_replicated(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs, output, outcome = self._run(root, number_of_runs=3)
            manifest = load_foldx_execution_manifest(output)
            execution = json.loads(
                (output / "foldx_protein_execution.json").read_text(
                    encoding="utf-8"
                )
            )
            repaired_present = (output / "repaired_wildtype.pdb").is_file()
            mutant_count = len(list(output.glob("mutant_*.pdb")))
            csv_lf_only = all(
                b"\r" not in path.read_bytes() for path in output.glob("*.csv")
            )
            all_text = "\n".join(
                path.read_text(encoding="utf-8", errors="replace")
                for path in output.iterdir()
                if path.is_file()
            )

        self.assertEqual(outcome.summary["status"], "success")
        self.assertFalse(outcome.resumed)
        self.assertEqual(manifest["run_fingerprint"], outcome.summary["run_fingerprint"])
        self.assertEqual(outcome.summary["command_count"], 8)
        self.assertEqual(outcome.summary["result_count"], 2)
        results = execution["results"]
        self.assertEqual(
            {item["metric_name"] for item in results},
            {"foldx_buildmodel_ddg", "foldx_stability_delta"},
        )
        self.assertTrue(all(item["replicate_count"] == 3 for item in results))
        self.assertTrue(all(abs(item["value"] - 1.2) < 1e-12 for item in results))
        self.assertEqual(execution["rotabase"]["discovery_method"],
                         "foldx5_auto_generated_during_repair")
        self.assertTrue(repaired_present)
        self.assertEqual(mutant_count, 3)
        self.assertTrue(csv_lf_only)
        self.assertNotIn(str(Path(inputs["binary"]).resolve()), all_text)

    def test_all_energy_commands_share_physical_conditions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, output, _ = self._run(root, binding=True, number_of_runs=2)
            commands = [
                json.loads(line)
                for line in (output / "command_records.jsonl").read_text(
                    encoding="utf-8"
                ).splitlines()
                if line.strip()
            ]
        for command in commands:
            arguments = set(command["arguments"])
            self.assertIn("--temperature=298", arguments)
            self.assertIn("--pH=7", arguments)
            self.assertIn("--ionStrength=0.05", arguments)
            self.assertIn("--water=-IGNORE", arguments)

    def test_pairwise_binding_run_produces_explicit_partner_result(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs, output, outcome = self._run(
                root,
                binding=True,
                number_of_runs=3,
            )
            results = [
                json.loads(line)
                for line in (output / "structural_results.jsonl").read_text(
                    encoding="utf-8"
                ).splitlines()
                if line.strip()
            ]
        self.assertEqual(outcome.summary["status"], "success")
        binding = next(
            item for item in results if item["axis"] == "protein_protein_binding"
        )
        self.assertEqual(binding["partner_group_id"], inputs["partner_group_ids"][0])
        self.assertEqual(binding["replicate_count"], 3)
        self.assertAlmostEqual(binding["value"], 1.2)

    def test_binding_and_stability_subtract_matched_wt_replicates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_WT_SHIFT": "-4.5"},
            clear=False,
        ):
            root = Path(tmp)
            inputs, output, outcome = self._run(
                root,
                binding=True,
                number_of_runs=3,
            )
            results = [
                json.loads(line)
                for line in (output / "structural_results.jsonl").read_text(
                    encoding="utf-8"
                ).splitlines()
                if line.strip()
            ]
            commands = [
                json.loads(line)
                for line in (output / "command_records.jsonl").read_text(
                    encoding="utf-8"
                ).splitlines()
                if line.strip()
            ]
        self.assertEqual(outcome.summary["status"], "success")
        binding = next(
            item for item in results if item["axis"] == "protein_protein_binding"
        )
        stability = next(
            item for item in results if item["metric_name"] == "foldx_stability_delta"
        )
        # Matched WT_*_1_i subtraction cancels the -4.5 kcal/mol BuildModel
        # neighbor-relaxation shift (unmatched pre-BuildModel subtraction would
        # have yielded -3.3 instead of +1.2).
        self.assertAlmostEqual(binding["value"], 1.2)
        self.assertAlmostEqual(stability["value"], 1.2)
        ac_pdbs = [
            next(a.split("=", 1)[1] for a in c["arguments"] if a.startswith("--pdb="))
            for c in commands
            if c["command_name"] == "AnalyseComplex"
        ]
        self.assertEqual(sum(p.startswith("WT_") for p in ac_pdbs), 3)
        self.assertEqual(sum(not p.startswith("WT_") for p in ac_pdbs), 3)

    def test_missing_repair_output_never_falls_back_to_input_coordinates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_OMIT_REPAIR": "1"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            execution = json.loads(
                (output / "foldx_protein_execution.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], "engine_error")
        self.assertFalse((output / "repaired_wildtype.pdb").exists())
        self.assertEqual(
            [item["command_name"] for item in execution["commands"]],
            ["RepairPDB"],
        )
        self.assertEqual(execution["commands"][0]["status"], "output_invalid")
        self.assertTrue(
            any(item["code"] == "repair_failed" for item in execution["issues"])
        )
        self.assertTrue(
            all(item["status"] == "engine_error" for item in execution["results"])
        )


    def test_verified_external_rotabase_is_required_and_reused(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            rotabase = Path(__file__).parent / "fixtures" / "mock_rotabase.txt"
            runtime = root / "external_runtime"
            write_foldx_inspection(
                inspect_foldx_runtime(inputs["binary"], rotabase=rotabase),
                runtime,
            )
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=runtime,
                binary=inputs["binary"],
                rotabase=rotabase,
                specification_path=inputs["spec"],
                output_directory=output,
            )
            execution = json.loads(
                (output / "foldx_protein_execution.json").read_text(
                    encoding="utf-8"
                )
            )

            with self.assertRaisesRegex(
                FoldXExecutionError,
                "requires --rotabase",
            ):
                run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=runtime,
                    binary=inputs["binary"],
                    specification_path=inputs["spec"],
                    output_directory=root / "missing_rotabase",
                )

        self.assertEqual(outcome.summary["status"], "success")
        self.assertEqual(
            execution["rotabase"]["discovery_method"],
            "explicit_argument",
        )
        self.assertFalse((output / "rotabase.txt").exists())

    def test_unmaterialized_foldx5_rotabase_is_recorded_without_false_failure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_AUTOGENERATE_ROTABASE": "0"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            execution = json.loads(
                (output / "foldx_protein_execution.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], "success")
        self.assertIsNone(execution["rotabase"])
        self.assertEqual(execution["rotabase_strategy"], "foldx5_auto_generated")
        self.assertFalse(outcome.summary["rotabase_materialized"])
        self.assertTrue(
            any(
                item["code"] == "auto_rotabase_not_materialized"
                and item["severity"] == "info"
                for item in execution["issues"]
            )
        )

    def test_buildmodel_row_mismatch_is_auditable_engine_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_BAD_DIF": "short"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=3)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            issues = (output / "execution_issues.csv").read_text(encoding="utf-8")
        self.assertEqual(outcome.summary["status"], "engine_error")
        self.assertIn("expected exactly 3", issues)


    def test_buildmodel_raw_energy_disagreement_is_engine_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_BAD_RAW": "wrong_value"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            issues = (output / "execution_issues.csv").read_text(encoding="utf-8")
        self.assertEqual(outcome.summary["status"], "engine_error")
        self.assertIn("disagree with Raw mutant-minus-WT energies", issues)

    def test_buildmodel_pdblist_label_disagreement_is_engine_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_BAD_PDBLIST": "wrong_label"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            issues = (output / "execution_issues.csv").read_text(encoding="utf-8")
        self.assertEqual(outcome.summary["status"], "engine_error")
        self.assertIn("Dif and PdbList mutant labels disagree", issues)

    def test_analysecomplex_wrong_chain_pair_is_engine_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_WRONG_GROUPS": "1"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, binding=True, number_of_runs=1)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
            )
            issues = (output / "execution_issues.csv").read_text(encoding="utf-8")
        self.assertEqual(outcome.summary["status"], "partial_success")
        self.assertIn("output groups disagree", issues)

    def test_subprocess_logs_are_streamed_and_bounded(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_LARGE_OUTPUT_BYTES": "20000"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(
                root,
                number_of_runs=1,
                run_stability_crosscheck=False,
            )
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
                output_limit_bytes=128,
            )
            commands = [
                json.loads(line)
                for line in (output / "command_records.jsonl").read_text(
                    encoding="utf-8"
                ).splitlines()
                if line.strip()
            ]
            logs = list(output.glob("*.stdout.txt"))
            log_sizes = [path.stat().st_size for path in logs]
            log_texts = [path.read_text(encoding="utf-8") for path in logs]

        self.assertEqual(outcome.summary["status"], "success")
        self.assertTrue(commands)
        self.assertTrue(all(item["stdout_bytes"] >= 20000 for item in commands))
        self.assertTrue(all(item["stdout_truncated"] for item in commands))
        self.assertTrue(logs)
        self.assertTrue(all(size < 512 for size in log_sizes))
        self.assertTrue(
            all("[COMAVI LOG TRUNCATED]" in value for value in log_texts)
        )

    def test_timeout_produces_bundle_instead_of_hanging(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {
                "MOCK_FOLDX_SLEEP_COMMAND": "RepairPDB",
                "MOCK_FOLDX_SLEEP_SECONDS": "1",
            },
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=1)
            output = root / "execution"
            outcome = run_foldx_protein(
                prepared_view_directory=inputs["view"],
                runtime_directory=inputs["runtime"],
                binary=inputs["binary"],
                specification_path=inputs["spec"],
                output_directory=output,
                timeout_seconds=0.05,
            )
            command = json.loads(
                (output / "command_records.jsonl").read_text(encoding="utf-8").splitlines()[0]
            )
        self.assertEqual(outcome.summary["status"], "engine_error")
        self.assertEqual(command["status"], "timed_out")
        self.assertTrue(command["timed_out"])

    def test_resume_reuses_only_verified_identical_success(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs, output, first = self._run(root, number_of_runs=2)
            with patch.dict(
                os.environ,
                {"MOCK_FOLDX_FAIL_COMMAND": "RepairPDB"},
                clear=False,
            ):
                resumed = run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=inputs["runtime"],
                    binary=inputs["binary"],
                    specification_path=inputs["spec"],
                    output_directory=output,
                    resume=True,
                )
        self.assertTrue(resumed.resumed)
        self.assertEqual(first.summary["run_fingerprint"], resumed.summary["run_fingerprint"])

    def test_tampered_bundle_is_not_resumable_or_force_replaceable(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs, output, _ = self._run(root, number_of_runs=1)
            (output / "run_summary.json").write_text("{}\n", encoding="utf-8")
            with self.assertRaises(FoldXExecutionOutputExistsError):
                run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=inputs["runtime"],
                    binary=inputs["binary"],
                    specification_path=inputs["spec"],
                    output_directory=output,
                    resume=True,
                )
            with self.assertRaises(FoldXExecutionOutputExistsError):
                run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=inputs["runtime"],
                    binary=inputs["binary"],
                    specification_path=inputs["spec"],
                    output_directory=output,
                    overwrite=True,
                )

    def test_manifest_only_tampering_is_detected_by_canonical_relationships(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, output, _ = self._run(root, number_of_runs=1)
            manifest_path = output / "foldx_protein_run_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["summary"]["status"] = "engine_error"
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                FoldXExecutionOutputExistsError,
                "summary disagrees",
            ):
                load_foldx_execution_manifest(output)

    def test_binary_hash_mismatch_is_rejected_before_scoring(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = create_execution_inputs(root)
            wrong = root / "wrong_foldx"
            shutil.copyfile(inputs["binary"], wrong)
            wrong.write_text(
                wrong.read_text(encoding="utf-8") + "\n# changed\n",
                encoding="utf-8",
            )
            wrong.chmod(0o755)
            with self.assertRaisesRegex(FoldXExecutionError, "does not match"):
                run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=inputs["runtime"],
                    binary=wrong,
                    specification_path=inputs["spec"],
                    output_directory=root / "execution",
                )

    def test_repeated_runs_have_identical_scientific_fingerprint_and_results(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=3)
            outputs = []
            for name in ("one", "two"):
                output = root / name
                outcome = run_foldx_protein(
                    prepared_view_directory=inputs["view"],
                    runtime_directory=inputs["runtime"],
                    binary=inputs["binary"],
                    specification_path=inputs["spec"],
                    output_directory=output,
                )
                outputs.append(
                    (
                        outcome.summary["run_fingerprint"],
                        (output / "structural_results.jsonl").read_bytes(),
                        (output / "energy_observations.jsonl").read_bytes(),
                    )
                )
        self.assertEqual(outputs[0][0], outputs[1][0])
        self.assertEqual(outputs[0][1], outputs[1][1])
        self.assertEqual(outputs[0][2], outputs[1][2])

    def test_cli_runs_and_resumes_verified_execution(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=2)
            output = root / "execution"
            arguments = [
                "foldx",
                "run-protein",
                "--view",
                str(inputs["view"]),
                "--runtime",
                str(inputs["runtime"]),
                "--binary",
                str(inputs["binary"]),
                "--spec",
                str(inputs["spec"]),
                "--out",
                str(output),
                "--json",
            ]
            self.assertEqual(main(arguments), 0)
            self.assertEqual(main([*arguments, "--resume"]), 0)
            self.assertTrue((output / "foldx_protein_run_manifest.json").is_file())

    def test_cli_returns_nonzero_for_a_written_failure_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {"MOCK_FOLDX_OMIT_REPAIR": "1"},
            clear=False,
        ):
            root = Path(tmp)
            inputs = create_execution_inputs(root, number_of_runs=1)
            base = [
                "foldx",
                "run-protein",
                "--view",
                str(inputs["view"]),
                "--runtime",
                str(inputs["runtime"]),
                "--binary",
                str(inputs["binary"]),
                "--spec",
                str(inputs["spec"]),
            ]
            failed_output = root / "failed"
            self.assertEqual(main([*base, "--out", str(failed_output)]), 3)
            allowed_output = root / "allowed"
            self.assertEqual(
                main(
                    [
                        *base,
                        "--out",
                        str(allowed_output),
                        "--allow-failure",
                    ]
                ),
                0,
            )


if __name__ == "__main__":
    unittest.main()
