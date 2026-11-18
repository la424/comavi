from __future__ import annotations

import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from comavi.dna import (
    FoldXComplexCoordinateState,
    FoldXComplexGroupingMode,
    load_foldx_complex_verification,
    verify_foldx_complex_capture,
)
from comavi.dna.errors import FoldXDNAContactError
from comavi.dna.foldx_complex_parser import parse_foldx_protein_dna_complex_run
from comavi.domain import PolymerType

_FIXTURE = Path(__file__).parent / "fixtures" / "real_foldx51_complexwithdna"
_BINARY_SHA = "f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50"
_VIEW_MANIFEST_SHA = "1" * 64


class FoldXComplexWithDNATests(unittest.TestCase):
    def test_real_prepared_automatic_output_contract(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copytree(_FIXTURE / "raw_complexwithdna", root, dirs_exist_ok=True)
            (root / "prepared_view.pdb").write_text("ATOM\nEND\n", encoding="ascii")
            run = parse_foldx_protein_dna_complex_run(
                root,
                coordinate_state=FoldXComplexCoordinateState.PREPARED,
                grouping_mode=FoldXComplexGroupingMode.AUTOMATIC_DNA,
                source_pdb_name="prepared_view.pdb",
                protein_chain_group="ABCDEFGHI",
                dna_chain_group="JK",
            )
        self.assertAlmostEqual(run.interaction_energy, 55.4182)
        self.assertEqual(run.reported_group1, "JK")
        self.assertEqual(run.reported_group2, "ABCDEFGHI")
        self.assertEqual(run.interface_residue_count, 207)
        self.assertEqual(len(run.protein_interface_tokens), 159)
        self.assertEqual(len(run.dna_interface_tokens), 48)
        self.assertAlmostEqual(run.energy_term_map()["Van der Waals clashes"], 13.3945)

    def test_real_repaired_explicit_output_contract(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shutil.copytree(_FIXTURE / "repaired_explicit_groups", root, dirs_exist_ok=True)
            (root / "repaired_view.pdb").write_text("ATOM\nEND\n", encoding="ascii")
            run = parse_foldx_protein_dna_complex_run(
                root,
                coordinate_state=FoldXComplexCoordinateState.REPAIRED,
                grouping_mode=FoldXComplexGroupingMode.EXPLICIT,
                source_pdb_name="repaired_view.pdb",
                protein_chain_group="ABCDEFGHI",
                dna_chain_group="JK",
            )
        self.assertAlmostEqual(run.interaction_energy, -9.27312)
        self.assertEqual(run.interface_residue_count, 199)
        self.assertIn("RI885", run.interface_residue_tokens)
        self.assertIn("TI1038", run.interface_residue_tokens)

    def test_capture_verification_preserves_review_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            capture, pdb_sha = self._capture(root)
            view = root / "view"
            view.mkdir()
            output = root / "verified"
            artifacts = self._artifacts(pdb_sha)
            with (
                mock.patch(
                    "comavi.dna.foldx_complex_capture.load_prepared_analysis_view",
                    return_value=artifacts,
                ),
                mock.patch(
                    "comavi.dna.foldx_complex_capture.analysis_view_manifest_sha256",
                    return_value=_VIEW_MANIFEST_SHA,
                ),
            ):
                outcome = verify_foldx_complex_capture(
                    capture,
                    prepared_view_directory=view,
                    output_directory=output,
                )
            summary = outcome.summary
            self.assertEqual(summary["status"], "review_required")
            self.assertTrue(summary["automatic_explicit_equivalent"])
            self.assertAlmostEqual(summary["prepared_interaction_energy"], 55.4182)
            self.assertAlmostEqual(summary["repaired_interaction_energy"], -9.27312)
            self.assertAlmostEqual(summary["interaction_energy_change"], -64.69132)
            self.assertAlmostEqual(summary["interface_jaccard"], 181 / 225)
            self.assertAlmostEqual(summary["target_interface_jaccard"], 10 / 12)
            manifest = load_foldx_complex_verification(output)
            self.assertEqual(manifest["summary"], summary)

    def test_written_bundle_rejects_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            capture, pdb_sha = self._capture(root)
            view = root / "view"
            view.mkdir()
            output = root / "verified"
            with (
                mock.patch(
                    "comavi.dna.foldx_complex_capture.load_prepared_analysis_view",
                    return_value=self._artifacts(pdb_sha),
                ),
                mock.patch(
                    "comavi.dna.foldx_complex_capture.analysis_view_manifest_sha256",
                    return_value=_VIEW_MANIFEST_SHA,
                ),
            ):
                verify_foldx_complex_capture(
                    capture,
                    prepared_view_directory=view,
                    output_directory=output,
                )
            path = output / "foldx_protein_dna_complex_summary.json"
            path.write_text("{}\n", encoding="utf-8")
            with self.assertRaises(FoldXDNAContactError):
                load_foldx_complex_verification(output)

    def test_semantic_forgery_is_rejected_after_rehashing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            capture, pdb_sha = self._capture(root)
            view = root / "view"
            view.mkdir()
            output = root / "verified"
            with (
                mock.patch(
                    "comavi.dna.foldx_complex_capture.load_prepared_analysis_view",
                    return_value=self._artifacts(pdb_sha),
                ),
                mock.patch(
                    "comavi.dna.foldx_complex_capture.analysis_view_manifest_sha256",
                    return_value=_VIEW_MANIFEST_SHA,
                ),
            ):
                verify_foldx_complex_capture(
                    capture,
                    prepared_view_directory=view,
                    output_directory=output,
                )
            result_path = output / "foldx_protein_dna_complex.json"
            summary_path = output / "foldx_protein_dna_complex_summary.json"
            sensitivity_path = output / "coordinate_sensitivity.json"
            manifest_path = output / "foldx_protein_dna_complex_manifest.json"
            result = json.loads(result_path.read_text(encoding="utf-8"))
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            forged = result["coordinate_sensitivity"]
            forged["interaction_energy_change"] += 1.0
            summary["interaction_energy_change"] += 1.0
            result_path.write_text(
                json.dumps(result, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            summary_path.write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            sensitivity_path.write_text(
                json.dumps(forged, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            manifest["summary"] = summary
            manifest["output_sha256"] = {
                path.relative_to(output).as_posix(): hashlib.sha256(
                    path.read_bytes()
                ).hexdigest()
                for path in sorted(output.rglob("*"))
                if path.is_file() and path != manifest_path
            }
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaises(FoldXDNAContactError):
                load_foldx_complex_verification(output)

    def test_capture_rejects_command_from_unexpected_binary_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            capture, pdb_sha = self._capture(root)
            command = capture / "raw_complexwithdna" / "command.sh.txt"
            command.write_text(
                command.read_text(encoding="utf-8").replace(
                    "foldx_20270131",
                    "different_foldx",
                    1,
                ),
                encoding="utf-8",
            )
            self._write_checksums(capture)
            view = root / "view"
            view.mkdir()
            with (
                mock.patch(
                    "comavi.dna.foldx_complex_capture.load_prepared_analysis_view",
                    return_value=self._artifacts(pdb_sha),
                ),
                mock.patch(
                    "comavi.dna.foldx_complex_capture.analysis_view_manifest_sha256",
                    return_value=_VIEW_MANIFEST_SHA,
                ),
            ):
                with self.assertRaises(FoldXDNAContactError):
                    verify_foldx_complex_capture(
                        capture,
                        prepared_view_directory=view,
                        output_directory=root / "verified",
                    )

    def test_grouping_disagreement_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            capture, pdb_sha = self._capture(root)
            target = capture / "raw_explicit_groups" / "Interaction_prepared_view_AC.fxout"
            text = target.read_text(encoding="utf-8").replace("\t55.4182\t", "\t54.4182\t", 1)
            target.write_text(text, encoding="utf-8")
            self._write_checksums(capture)
            view = root / "view"
            view.mkdir()
            with (
                mock.patch(
                    "comavi.dna.foldx_complex_capture.load_prepared_analysis_view",
                    return_value=self._artifacts(pdb_sha),
                ),
                mock.patch(
                    "comavi.dna.foldx_complex_capture.analysis_view_manifest_sha256",
                    return_value=_VIEW_MANIFEST_SHA,
                ),
            ):
                with self.assertRaises(FoldXDNAContactError):
                    verify_foldx_complex_capture(
                        capture,
                        prepared_view_directory=view,
                        output_directory=root / "verified",
                    )

    def _capture(self, root: Path) -> tuple[Path, str]:
        capture = root / "capture"
        capture.mkdir()
        prepared = (
            b"ATOM      1  N   ALA I 826       0.000   0.000   0.000  "
            b"1.00 20.00           N  \nEND\n"
        )
        repaired = (
            b"ATOM      1  N   ALA I 826       0.100   0.000   0.000  "
            b"1.00 20.00           N  \nEND\n"
        )
        prepared_sha = hashlib.sha256(prepared).hexdigest()
        for name in (
            "raw_complexwithdna",
            "raw_explicit_groups",
            "repaired_complexwithdna",
            "repaired_explicit_groups",
        ):
            directory = capture / name
            shutil.copytree(_FIXTURE / name, directory)
            pdb_name = "prepared_view.pdb" if name.startswith("raw") else "repaired_view.pdb"
            (directory / pdb_name).write_bytes(prepared if name.startswith("raw") else repaired)
            mode = "automatic" if "complexwithdna" in name else "explicit"
            command = (
                f"foldx_20270131 --command=AnalyseComplex --pdb={pdb_name} "
                + (
                    "--complexWithDNA=true "
                    if mode == "automatic"
                    else "--analyseComplexChains=ABCDEFGHI,JK "
                )
                + "--temperature=298 --pH=7 --ionStrength=0.05 --water=-IGNORE\n"
            )
            (directory / "command.sh.txt").write_text(command, encoding="utf-8")
            (directory / "return_code.txt").write_text("0\n", encoding="utf-8")
            (directory / "run_label.txt").write_text(name + "\n", encoding="utf-8")
            (directory / "stdout.txt").write_text("", encoding="utf-8")
            (directory / "stderr.txt").write_text("", encoding="utf-8")
        repair = capture / "repair"
        repair.mkdir()
        (repair / "prepared_view.pdb").write_bytes(prepared)
        (repair / "prepared_view_Repair.pdb").write_bytes(repaired)
        (repair / "prepared_view_Repair.fxout").write_text("repair\n", encoding="utf-8")
        (repair / "command.sh.txt").write_text(
            "foldx_20270131 --command=RepairPDB --pdb=prepared_view.pdb "
            "--temperature=298 --pH=7 --ionStrength=0.05 --water=-IGNORE\n",
            encoding="utf-8",
        )
        (repair / "return_code.txt").write_text("0\n", encoding="utf-8")
        (repair / "run_label.txt").write_text("repair\n", encoding="utf-8")
        (repair / "stdout.txt").write_text("", encoding="utf-8")
        (repair / "stderr.txt").write_text("", encoding="utf-8")
        context = {
            "capture_scope": "comavi_6ltj_complexwithdna_output_capture_v1",
            "foldx": {"binary_name": "foldx_20270131", "sha256": _BINARY_SHA},
            "input_view": {
                "file_name": "prepared_view.pdb",
                "sha256": prepared_sha,
                "protein_chain_group": "ABCDEFGHI",
                "dna_chain_group": "JK",
            },
            "scientific_contract": {
                "complex_with_dna_executed": True,
                "dna_axis_validated": False,
                "energies_interpreted": False,
                "explicit_group_control_executed": True,
                "isds_v1_modified": False,
                "mutation_effect_estimated": False,
                "output_capture_only": True,
            },
        }
        (capture / "CAPTURE_CONTEXT.json").write_text(
            json.dumps(context, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        self._write_checksums(capture)
        return capture, prepared_sha

    def _write_checksums(self, capture: Path) -> None:
        lines = []
        for path in sorted(capture.rglob("*")):
            if not path.is_file() or path.name == "SHA256SUMS.txt":
                continue
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            lines.append(f"{digest}  ./{path.relative_to(capture).as_posix()}")
        (capture / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _artifacts(self, pdb_sha: str) -> SimpleNamespace:
        assignments = []
        for index, chain in enumerate("ABCDEFGHI", start=1):
            assignments.append(
                SimpleNamespace(
                    assembly_component_id=("target" if chain == "I" else f"protein_{chain}"),
                    foldx_chain_id=chain,
                    polymer_type=PolymerType.PROTEIN,
                    chain_order=index,
                )
            )
        for index, chain in enumerate("JK", start=10):
            assignments.append(
                SimpleNamespace(
                    assembly_component_id=f"dna_{chain}",
                    foldx_chain_id=chain,
                    polymer_type=PolymerType.DNA,
                    chain_order=index,
                )
            )
        analysis_view = SimpleNamespace(
            view_id="view_test",
            target_component_id="target",
        )
        prepared = SimpleNamespace(
            has_errors=False,
            pdb_sha256=pdb_sha,
            analysis_view=analysis_view,
            chain_assignments=tuple(assignments),
        )
        return SimpleNamespace(prepared_view=prepared, pdb_text="ATOM\nEND\n")


if __name__ == "__main__":
    unittest.main()
