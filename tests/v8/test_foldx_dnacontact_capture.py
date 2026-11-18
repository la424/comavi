from __future__ import annotations

import csv
import hashlib
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from comavi.cli import main
from comavi.dna import (
    FoldXDNAContactError,
    analyze_protein_dna_contacts,
    load_foldx_dnacontact_verification,
    verify_foldx_dnacontact_capture,
    write_protein_dna_geometry,
)
from comavi.structures import (
    inspect_mmcif,
    map_structure_references,
    prepare_analysis_view,
    realize_biological_assembly,
    write_assembly_realization,
    write_prepared_analysis_view,
    write_reference_mapping,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"
_CAPTURE_SCOPE = "comavi_6ltj_dnacontact_output_capture_v1"
_BINARY_SHA = "f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50"


class FoldXDNAContactCaptureTests(unittest.TestCase):
    def _prepared_view(self, root: Path) -> Path:
        source = root / "source.cif"
        text = FIXTURE.read_text(encoding="utf-8")
        text = text.replace("0.0 6.0 0.0", "0.0 3.0 0.0")
        text = text.replace("1.0 6.0 0.0", "1.0 3.0 0.0")
        text = text.replace("0.0 9.0 0.0", "0.0 7.0 0.0")
        text = text.replace("1.0 9.0 0.0", "1.0 7.0 0.0")
        source.write_text(text, encoding="utf-8")

        inspected = inspect_mmcif(source)
        inspection = root / "inspection"
        write_structure_inspection(inspected, inspection)
        assembly_bundle = realize_biological_assembly(source, inspection)
        assembly = root / "assembly"
        write_assembly_realization(assembly_bundle, assembly)

        source_a = next(
            item.component
            for item in inspected.components
            if item.component.source_asym_id == "A"
        )
        fasta = root / "references.fasta"
        fasta.write_text(">protein_ref\nMMACVV\n", encoding="utf-8")
        assignments = root / "assignments.csv"
        with assignments.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=[
                    "component_id",
                    "reference_id",
                    "accession",
                    "gene",
                    "notes",
                ],
            )
            writer.writeheader()
            writer.writerow(
                {
                    "component_id": source_a.component_id,
                    "reference_id": "protein_ref",
                    "accession": "P12345",
                    "gene": "GENE1",
                    "notes": "DNAContact capture test",
                }
            )
        mapping_bundle = map_structure_references(
            inspection,
            reference_fasta=fasta,
            assignments_csv=assignments,
        )
        mapping = root / "mapping"
        write_reference_mapping(mapping_bundle, mapping)

        by_asym = {
            item.source_asym_id: item for item in assembly_bundle.components
        }
        protein_id = by_asym["A"].assembly_component_id
        dna_ids = [
            by_asym["C"].assembly_component_id,
            by_asym["D"].assembly_component_id,
        ]
        specification = root / "view.json"
        specification.write_text(
            json.dumps(
                {
                    "name": "dnacontact_capture_test",
                    "included_component_ids": [protein_id, *dna_ids],
                    "supported_axes": [
                        "contact_geometry",
                        "protein_dna_binding",
                    ],
                    "target_component_id": protein_id,
                    "partner_groups": [],
                    "nucleic_acid_component_ids": dna_ids,
                    "retained_nonpolymer_ids": [],
                    "required_reference_residues": [
                        {
                            "assembly_component_id": protein_id,
                            "protein_accession": "P12345",
                            "reference_position": 3,
                            "expected_amino_acid": "A",
                            "label": "variant site",
                        }
                    ],
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
        artifacts = prepare_analysis_view(
            source,
            inspection,
            assembly,
            mapping,
            specification,
        )
        view = root / "view"
        write_prepared_analysis_view(artifacts, view)
        return view

    def _capture(self, root: Path, view: Path) -> Path:
        capture = root / "capture"
        raw = capture / "raw_dnacontact"
        repair = capture / "repair"
        repaired = capture / "repaired_dnacontact"
        for directory in (raw, repair, repaired):
            directory.mkdir(parents=True)
            (directory / "stderr.txt").write_text("", encoding="utf-8")
            (directory / "return_code.txt").write_text("0\n", encoding="utf-8")
            (directory / "stdout.txt").write_text(
                "FoldX 5.1\nYour file run OK\n",
                encoding="utf-8",
            )
            (directory / "run_label.txt").write_text(
                directory.name + "\n",
                encoding="utf-8",
            )
        pdb = (view / "prepared_view.pdb").read_bytes()
        (raw / "prepared_view.pdb").write_bytes(pdb)
        (repair / "prepared_view.pdb").write_bytes(pdb)
        (repair / "prepared_view_Repair.pdb").write_bytes(pdb)
        (repaired / "repaired_view.pdb").write_bytes(pdb)
        (repair / "prepared_view_Repair.fxout").write_text(
            "synthetic repair output\n",
            encoding="utf-8",
        )
        (raw / "command.sh.txt").write_text(
            "/opt/foldx --command=DNAContact --pdb=prepared_view.pdb\n",
            encoding="utf-8",
        )
        (repair / "command.sh.txt").write_text(
            "/opt/foldx --command=RepairPDB --pdb=prepared_view.pdb "
            "--temperature=298 --pH=7 --ionStrength=0.05 --water=-IGNORE\n",
            encoding="utf-8",
        )
        (repaired / "command.sh.txt").write_text(
            "/opt/foldx --command=DNAContact --pdb=repaired_view.pdb\n",
            encoding="utf-8",
        )
        (raw / "DC_prepared_view.fxout").write_text(
            self._fxout("prepared_view.pdb", protein_tokens=("AA10",)),
            encoding="utf-8",
        )
        (repaired / "DC_repaired_view.fxout").write_text(
            self._fxout("repaired_view.pdb", protein_tokens=()),
            encoding="utf-8",
        )
        context = {
            "capture_scope": _CAPTURE_SCOPE,
            "captured_utc": "2026-11-03T00:00:00+00:00",
            "foldx": {
                "binary_name": "foldx_test",
                "sha256": _BINARY_SHA,
            },
            "host": {
                "machine": "test",
                "platform": "test",
                "python": "3.11",
            },
            "input_view": {
                "file_name": "prepared_view.pdb",
                "sha256": hashlib.sha256(pdb).hexdigest(),
            },
            "scientific_contract": {
                "complex_with_dna_executed": False,
                "contacts_interpreted": False,
                "dna_energetics_estimated": False,
                "isds_v1_modified": False,
                "output_capture_only": True,
            },
        }
        (capture / "CAPTURE_CONTEXT.json").write_text(
            json.dumps(context, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        entries = []
        for path in sorted(capture.rglob("*")):
            if path.is_file() and path.name != "SHA256SUMS.txt":
                relative = path.relative_to(capture).as_posix()
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                entries.append(f"{digest}  ./{relative}\n")
        (capture / "SHA256SUMS.txt").write_text("".join(entries), encoding="utf-8")
        return capture

    @staticmethod
    def _fxout(structure: str, *, protein_tokens: tuple[str, ...]) -> str:
        sections = [
            (
                "All Contacts between DNA  and Protein",
                "DNA",
                "Protein",
                ("aB1",),
                protein_tokens,
            ),
            (
                "Specific Contacts between DNA Bases and Protein Backbone",
                "DNA",
                "Protein",
                (),
                (),
            ),
            (
                "Specific Contacts between DNA Bases and Protein SideChains",
                "DNA_SC",
                "Protein_SC",
                (),
                (),
            ),
            (
                "Non Specific Contacts between DNA Strand and Protein Backbone",
                "DNA",
                "Protein",
                (),
                (),
            ),
            (
                "Non Specific Contacts between DNA Strand and Protein SideChains",
                "DNA_SC",
                "Protein_SC",
                (),
                (),
            ),
        ]
        lines = [f"./{structure}"]
        for heading, dna_label, protein_label, dna_tokens, proteins in sections:
            lines.append(heading)
            lines.append("\t".join((dna_label, "BC", *dna_tokens)))
            lines.append("\t".join((protein_label, "A", *proteins)))
        return "\n".join(lines) + "\n"

    def _inputs(self, root: Path) -> tuple[Path, Path, Path]:
        view = self._prepared_view(root)
        geometry = root / "geometry"
        write_protein_dna_geometry(
            analyze_protein_dna_contacts(view),
            geometry,
        )
        capture = self._capture(root, view)
        return view, geometry, capture

    def test_capture_is_verified_and_written_atomically(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            output = root / "verification"
            outcome = verify_foldx_dnacontact_capture(
                capture,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
            )
            manifest = load_foldx_dnacontact_verification(output)

        self.assertEqual(outcome.summary["status"], "review_required")
        self.assertEqual(outcome.summary["target_prepared_contact_count"], 1)
        self.assertEqual(outcome.summary["target_repaired_contact_count"], 0)
        self.assertEqual(manifest["summary"], outcome.summary)
        self.assertFalse(
            manifest["scientific_contract"]["residue_pairs_inferred"]
        )
        self.assertFalse(
            manifest["scientific_contract"]["binding_energy_estimated"]
        )

    def test_zip_capture_and_verified_force_replacement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            archive = root / "capture.zip"
            with zipfile.ZipFile(archive, "w") as handle:
                for path in sorted(capture.rglob("*")):
                    if path.is_file():
                        handle.write(
                            path,
                            (Path("capture") / path.relative_to(capture)).as_posix(),
                        )
            output = root / "verification"
            first = verify_foldx_dnacontact_capture(
                archive,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
            )
            second = verify_foldx_dnacontact_capture(
                archive,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
                overwrite=True,
            )
        self.assertEqual(first.summary, second.summary)

    def test_unsafe_zip_member_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, _capture = self._inputs(root)
            archive = root / "unsafe.zip"
            with zipfile.ZipFile(archive, "w") as handle:
                handle.writestr("../escape.txt", "unsafe")
            with self.assertRaisesRegex(FoldXDNAContactError, "unsafe path"):
                verify_foldx_dnacontact_capture(
                    archive,
                    prepared_view_directory=view,
                    geometry_directory=geometry,
                    output_directory=root / "verification",
                )

    def test_capture_checksum_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            with (capture / "raw_dnacontact" / "stdout.txt").open(
                "a",
                encoding="utf-8",
            ) as handle:
                handle.write("tampered\n")
            with self.assertRaisesRegex(FoldXDNAContactError, "SHA-256"):
                verify_foldx_dnacontact_capture(
                    capture,
                    prepared_view_directory=view,
                    geometry_directory=geometry,
                    output_directory=root / "verification",
                )

    def test_output_tampering_and_contract_tampering_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            output = root / "verification"
            verify_foldx_dnacontact_capture(
                capture,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
            )
            summary = output / "foldx_dnacontact_verification_summary.json"
            with summary.open("a", encoding="utf-8") as handle:
                handle.write("tampered\n")
            with self.assertRaisesRegex(FoldXDNAContactError, "SHA-256"):
                load_foldx_dnacontact_verification(output)

            output = root / "verification_contract"
            verify_foldx_dnacontact_capture(
                capture,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
            )
            manifest_path = output / "foldx_dnacontact_verification_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["scientific_contract"]["residue_pairs_inferred"] = True
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                FoldXDNAContactError,
                "scientific contract",
            ):
                load_foldx_dnacontact_verification(output)

    def test_rehashed_semantic_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            output = root / "verification"
            verify_foldx_dnacontact_capture(
                capture,
                prepared_view_directory=view,
                geometry_directory=geometry,
                output_directory=output,
            )
            result_path = output / "foldx_dnacontact_verification.json"
            result = json.loads(result_path.read_text(encoding="utf-8"))
            result["mapped_residue_count"] += 1
            result_path.write_text(
                json.dumps(result, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            summary_path = (
                output / "foldx_dnacontact_verification_summary.json"
            )
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            summary["mapped_residue_count"] += 1
            summary_path.write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            manifest_path = (
                output / "foldx_dnacontact_verification_manifest.json"
            )
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["summary"]["mapped_residue_count"] += 1
            manifest["output_sha256"][result_path.name] = hashlib.sha256(
                result_path.read_bytes()
            ).hexdigest()
            manifest["output_sha256"][summary_path.name] = hashlib.sha256(
                summary_path.read_bytes()
            ).hexdigest()
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                FoldXDNAContactError,
                "mapped-residue row count",
            ):
                load_foldx_dnacontact_verification(output)

    def test_cli_respects_review_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view, geometry, capture = self._inputs(root)
            output = root / "verification"
            rc = main(
                [
                    "dna",
                    "verify-foldx-contact-capture",
                    str(capture),
                    "--view",
                    str(view),
                    "--geometry",
                    str(geometry),
                    "--out",
                    str(output),
                ]
            )
            self.assertEqual(rc, 3)
            rc = main(
                [
                    "dna",
                    "verify-foldx-contact-capture",
                    str(capture),
                    "--view",
                    str(view),
                    "--geometry",
                    str(geometry),
                    "--out",
                    str(output),
                    "--force",
                    "--allow-review",
                    "--json",
                ]
            )
            self.assertEqual(rc, 0)


if __name__ == "__main__":
    unittest.main()
