from __future__ import annotations

import csv
import hashlib
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from comavi.cli import main
from comavi.foldx import (
    FoldXExecutionError,
    HistoricalContextStatus,
    verify_historical_context,
)


FIXTURE = Path(__file__).parent / "fixtures" / "real_foldx51_contract"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_context(root: Path, *, paths_match: bool = True) -> Path:
    context = root / "context"
    monomer = (
        context
        / "smoke"
        / "output"
        / "foldx_runs"
        / "monomer"
        / "zic3_mdfi_zic3_C297F"
    )
    complex_dir = (
        context
        / "smoke"
        / "output"
        / "foldx_runs"
        / "multimer"
        / "zic3_mdfi_zic3_C297F"
    )
    wt_dir = complex_dir / "wt_AB"
    mut_dir = complex_dir / "mut_AB_0"
    for directory in (monomer, complex_dir, wt_dir, mut_dir):
        directory.mkdir(parents=True, exist_ok=True)

    copies = {
        FIXTURE / "monomer_Dif.fxout": monomer / "Dif_mono.fxout",
        FIXTURE / "monomer_Raw.fxout": monomer / "Raw_mono.fxout",
        FIXTURE / "monomer_PdbList.fxout": monomer / "PdbList_mono.fxout",
        FIXTURE / "complex_Dif.fxout": complex_dir / "Dif_complex.fxout",
        FIXTURE / "complex_Raw.fxout": complex_dir / "Raw_complex.fxout",
        FIXTURE / "complex_PdbList.fxout": complex_dir / "PdbList_complex.fxout",
        FIXTURE / "binding_wildtype_Interaction.fxout": wt_dir
        / "Interaction_wildtype_AC.fxout",
        FIXTURE / "binding_mutant_Interaction.fxout": mut_dir
        / "Interaction_mutant_AC.fxout",
    }
    for source, target in copies.items():
        target.write_bytes(source.read_bytes())
    (monomer / "individual_list.txt").write_text("CA297F;\n", encoding="ascii")
    (complex_dir / "individual_list.txt").write_text("CA297F;\n", encoding="ascii")
    (monomer / "fold_zic3_model_0_Repair_1.pdb").write_text("END\n", encoding="ascii")
    (complex_dir / "fold_zic3_mdfi_model_0_Repair_1.pdb").write_text(
        "END\n", encoding="ascii"
    )

    smoke = context / "smoke"
    with (smoke / "zic3_mdfi_C297F.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("gene", "ref_aa", "position", "alt_aa", "system"),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(
            {
                "gene": "zic3",
                "ref_aa": "C",
                "position": "297",
                "alt_aa": "F",
                "system": "zic3_mdfi",
            }
        )
    output = smoke / "output"
    with (output / "structural_results.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=(
                "ddg_monomer",
                "ddg_fold_mdfi",
                "ddg_binding_mdfi",
            ),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(
            {
                "ddg_monomer": "13.1689",
                "ddg_fold_mdfi": "18.2999",
                "ddg_binding_mdfi": "0.0893",
            }
        )

    executed = "/opt/foldx/historical"
    metadata_path = executed if paths_match else "/opt/foldx/other"
    (smoke / "run.log").write_text(
        "+ /usr/bin/python /repo/run.py --config configs/chd.yaml "
        "--variants input.csv --structures structures --out output "
        f"--foldx {executed} --n-runs 1 --no-fanout\n",
        encoding="utf-8",
    )
    repository = context / "repository"
    repository.mkdir()
    repository.joinpath("REPO_STATE.txt").write_text(
        "Captured UTC: 2026-11-03T00:00:00Z\n"
        "44c27ea316e7e740ec2aa976345c2c3c2a90f9a8\n",
        encoding="utf-8",
    )
    foldx = context / "foldx"
    foldx.mkdir()
    foldx.joinpath("FOLDX_METADATA.txt").write_text(
        "FoldX file type:\n"
        f"{metadata_path}: Mach-O 64-bit executable x86_64\n\n"
        "FoldX SHA-256:\n"
        f"{'a' * 64}  {metadata_path}\n\n"
        "FoldX help:\nFoldX 5.1\n",
        encoding="utf-8",
    )
    context.joinpath("README.txt").write_text("test context\n", encoding="utf-8")
    entries = sorted(
        path for path in context.rglob("*") if path.is_file()
    )
    context.joinpath("SHA256SUMS.txt").write_text(
        "".join(
            f"{_sha256(path)}  ./{path.relative_to(context).as_posix()}\n"
            for path in entries
        ),
        encoding="utf-8",
    )
    return context


class HistoricalFoldXContextTests(unittest.TestCase):
    def test_matching_runtime_context_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = _write_context(root, paths_match=True)
            outcome = verify_historical_context(context, root / "report")
            report = json.loads(
                (outcome.output_directory / "historical_context_report.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], HistoricalContextStatus.PASS.value)
        self.assertTrue(report["runtime_identity"]["executed_binary_sha256_known"])
        self.assertEqual(report["metrics"][0]["value"], 13.1689)

    def test_runtime_path_mismatch_is_review_required_not_numerical_failure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = _write_context(root, paths_match=False)
            outcome = verify_historical_context(context, root / "report")
            report = json.loads(
                (outcome.output_directory / "historical_context_report.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(
            outcome.summary["status"],
            HistoricalContextStatus.REVIEW_REQUIRED.value,
        )
        self.assertFalse(report["runtime_identity"]["executed_binary_sha256_known"])
        self.assertIn(
            "runtime_metadata_path_mismatch",
            {item["code"] for item in report["issues"]},
        )

    def test_checksum_tamper_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = _write_context(root)
            target = context / "smoke" / "zic3_mdfi_C297F.csv"
            original = target.read_text(encoding="utf-8")
            target.write_text(original.replace("zic3,C,297,F", "zic3,C,297,Y"),
                              encoding="utf-8")
            outcome = verify_historical_context(context, root / "report")
        self.assertEqual(outcome.summary["status"], HistoricalContextStatus.FAIL.value)

    def test_malformed_variant_csv_writes_failure_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = _write_context(root)
            target = context / "smoke" / "zic3_mdfi_C297F.csv"
            target.write_text(
                target.read_text(encoding="utf-8") + "malformed,row\n",
                encoding="utf-8",
            )
            outcome = verify_historical_context(context, root / "report")
            report = json.loads(
                (outcome.output_directory / "historical_context_report.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(outcome.summary["status"], HistoricalContextStatus.FAIL.value)
        self.assertIn(
            "variant_csv_invalid",
            {item["code"] for item in report["issues"]},
        )

    def test_zip_input_and_cli_review_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            context = _write_context(root, paths_match=False)
            archive = root / "context.zip"
            with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as handle:
                for path in sorted(context.rglob("*")):
                    if path.is_file():
                        handle.write(path, Path("captured") / path.relative_to(context))
            self.assertEqual(
                main(
                    [
                        "foldx",
                        "verify-historical",
                        str(archive),
                        "--out",
                        str(root / "report"),
                        "--json",
                    ]
                ),
                3,
            )
            self.assertEqual(
                main(
                    [
                        "foldx",
                        "verify-historical",
                        str(archive),
                        "--out",
                        str(root / "report2"),
                        "--allow-review",
                    ]
                ),
                0,
            )

    def test_zip_path_traversal_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "unsafe.zip"
            with zipfile.ZipFile(archive, "w") as handle:
                handle.writestr("../outside.txt", "unsafe")
            with self.assertRaisesRegex(FoldXExecutionError, "unsafe path"):
                verify_historical_context(archive, root / "report")


if __name__ == "__main__":
    unittest.main()
