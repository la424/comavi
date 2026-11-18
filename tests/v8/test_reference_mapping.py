from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.domain import MappingStatus, SequenceMappingStatus
from comavi.structures import (
    MappingOutputExistsError,
    inspect_mmcif,
    map_structure_references,
    write_reference_mapping,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class ReferenceMappingTests(unittest.TestCase):
    def _inspection(self, root: Path):
        bundle = inspect_mmcif(FIXTURE)
        output = root / "inspection"
        write_structure_inspection(bundle, output)
        proteins = [
            item
            for item in bundle.components
            if item.component.polymer_type.value == "protein"
        ]
        dna = [
            item
            for item in bundle.components
            if item.component.polymer_type.value == "dna"
        ]
        return bundle, output, proteins, dna

    def _write_inputs(
        self,
        root: Path,
        assignments: list[dict[str, str]],
        fasta_records: list[tuple[str, str]],
    ) -> tuple[Path, Path]:
        fasta = root / "references.fasta"
        fasta.write_text(
            "".join(f">{record_id}\n{sequence}\n" for record_id, sequence in fasta_records),
            encoding="utf-8",
        )
        assignment_path = root / "assignments.csv"
        fields = ["component_id", "reference_id", "accession", "gene", "notes"]
        with assignment_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(assignments)
        return fasta, assignment_path

    def test_unique_exact_subsequence_maps_observed_residues(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": proteins[0].component.component_id,
                        "reference_id": "protein_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "first physical copy",
                    },
                    {
                        "component_id": proteins[1].component.component_id,
                        "reference_id": "protein_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "second physical copy",
                    },
                ],
                [("protein_ref", "MMACVV")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertFalse(bundle.has_errors)
            self.assertEqual(len(bundle.component_mappings), 2)
            self.assertTrue(
                all(
                    item.status is SequenceMappingStatus.EXACT
                    for item in bundle.component_mappings
                )
            )
            mapped = {
                (item.component_id, item.residue.label_seq_id): item
                for item in bundle.residue_mappings
            }
            first = mapped[(proteins[0].component.component_id, 1)]
            second = mapped[(proteins[1].component.component_id, 2)]
            self.assertEqual(first.reference_position, 3)
            self.assertEqual(second.reference_position, 4)
            self.assertIs(first.status, MappingStatus.EXACT)
            self.assertIs(second.status, MappingStatus.EXACT)
            self.assertTrue(first.reference_identity_confirmed)


    def test_reference_segment_start_preserves_canonical_coordinates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta = root / "segment.fasta"
            fasta.write_text(">segment\nAC\n", encoding="utf-8")
            assignments = root / "assignments.csv"
            with assignments.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=[
                        "component_id",
                        "reference_id",
                        "accession",
                        "reference_start",
                        "gene",
                    ],
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "component_id": proteins[0].component.component_id,
                        "reference_id": "segment",
                        "accession": "P12345",
                        "reference_start": "377",
                        "gene": "GENE1",
                    }
                )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertFalse(bundle.has_errors)
            reference = bundle.references[0]
            self.assertEqual(reference.coordinate_start, 377)
            self.assertEqual(reference.coordinate_end, 378)
            positions = [
                item.reference_position
                for item in bundle.residue_mappings
                if item.component_id == proteins[0].component.component_id
            ]
            self.assertEqual(positions, [377])
            self.assertTrue(
                any(
                    "canonical reference position 377" in note
                    for note in bundle.component_mappings[0].notes
                )
            )

    def test_repeated_exact_placement_is_blocked_not_tie_broken(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": proteins[0].component.component_id,
                        "reference_id": "repeat_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "",
                    }
                ],
                [("repeat_ref", "ACXXAC")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertTrue(bundle.has_errors)
            self.assertIs(
                bundle.component_mappings[0].status,
                SequenceMappingStatus.AMBIGUOUS,
            )
            self.assertTrue(bundle.component_mappings[0].alignment_ambiguous)
            self.assertTrue(
                any(
                    item.code == "ambiguous_exact_sequence_placement"
                    for item in bundle.issues
                )
            )
            self.assertIs(
                bundle.residue_mappings[0].status,
                MappingStatus.AMBIGUOUS,
            )
            self.assertIsNone(bundle.residue_mappings[0].reference_position)

    def test_reference_mismatch_is_retained_per_residue(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": proteins[1].component.component_id,
                        "reference_id": "mismatch_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "",
                    }
                ],
                [("mismatch_ref", "AG")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertTrue(bundle.has_errors)
            residue = bundle.residue_mappings[0]
            self.assertEqual(residue.reference_position, 2)
            self.assertEqual(residue.observed_amino_acid, "C")
            self.assertEqual(residue.reference_amino_acid, "G")
            self.assertIs(residue.status, MappingStatus.REFERENCE_MISMATCH)
            self.assertFalse(residue.reference_identity_confirmed)

    def test_nonprotein_component_assignment_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, _, dna = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": dna[0].component.component_id,
                        "reference_id": "protein_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "",
                    }
                ],
                [("protein_ref", "AC")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )
            self.assertTrue(bundle.has_errors)
            self.assertEqual(bundle.component_mappings, ())
            self.assertTrue(
                any(
                    item.code == "nonprotein_component_assignment"
                    for item in bundle.issues
                )
            )

    def test_component_accession_disagreement_is_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": proteins[0].component.component_id,
                        "reference_id": "local_reference_name",
                        "accession": "Q99999",
                        "gene": "GENE1",
                        "notes": "deliberate wrong accession",
                    }
                ],
                [("local_reference_name", "AC")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )
            self.assertTrue(bundle.has_errors)
            self.assertTrue(
                any(
                    item.code == "component_accession_mismatch"
                    for item in bundle.issues
                )
            )

    def test_mapping_output_is_hashed_and_safe_to_replace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins, _ = self._inspection(root)
            fasta, assignments = self._write_inputs(
                root,
                [
                    {
                        "component_id": proteins[0].component.component_id,
                        "reference_id": "protein_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                        "notes": "",
                    }
                ],
                [("protein_ref", "MMACVV")],
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )
            output = root / "mapping"
            write_reference_mapping(bundle, output)
            manifest = json.loads(
                (output / "reference_mapping_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                manifest["mapping_scope"], "component_reference_mapping_v1"
            )
            self.assertIn("residue_sequence_mappings.csv", manifest["output_sha256"])
            write_reference_mapping(bundle, output, overwrite=True)
            (output / "manual.txt").write_text("changed\n", encoding="utf-8")
            with self.assertRaises(MappingOutputExistsError):
                write_reference_mapping(bundle, output, overwrite=True)


if __name__ == "__main__":
    unittest.main()
