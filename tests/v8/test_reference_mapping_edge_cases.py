from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from comavi.domain import MappingStatus, SequenceMappingStatus
from comavi.structures import (
    MappingOutputExistsError,
    inspect_mmcif,
    map_structure_references,
    write_reference_mapping,
    write_structure_inspection,
)
from comavi.structures.reference_mapping import (
    _build_aligner,
    _scan_optimal_alignment_ties,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class ReferenceMappingEdgeCaseTests(unittest.TestCase):
    def _inspection_from_sequence(
        self,
        root: Path,
        sequence: str,
        component_index: int = 0,
    ) -> tuple[Path, str]:
        source = FIXTURE.read_text(encoding="utf-8")
        source = source.replace("1 'polypeptide(L)' AC", f"1 'polypeptide(L)' {sequence}")
        cif_path = root / "structure.cif"
        cif_path.write_text(source, encoding="utf-8")
        bundle = inspect_mmcif(cif_path)
        output = root / "inspection"
        write_structure_inspection(bundle, output)
        proteins = [
            item
            for item in bundle.components
            if item.component.polymer_type.value == "protein"
        ]
        return output, proteins[component_index].component.component_id

    def _write_inputs(
        self,
        root: Path,
        *,
        component_id: str,
        reference_id: str,
        accession: str,
        sequence: str,
    ) -> tuple[Path, Path]:
        fasta = root / "references.fasta"
        fasta.write_text(f">{reference_id}\n{sequence}\n", encoding="utf-8")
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
                    "component_id": component_id,
                    "reference_id": reference_id,
                    "accession": accession,
                    "gene": "GENE1",
                    "notes": "edge-case fixture",
                }
            )
        return fasta, assignments

    def test_alignment_scoring_allows_reference_flanks_not_structure_overhangs(
        self,
    ) -> None:
        aligner = _build_aligner()
        reference_fragment_score = aligner.score("MMACVV", "AC")
        structure_overhang_score = aligner.score("AC", "MMACVV")
        self.assertEqual(reference_fragment_score, 4.0)
        self.assertLess(structure_overhang_score, reference_fragment_score)

    def test_equal_score_alignment_with_different_maps_is_blocked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, component_id = self._inspection_from_sequence(root, "AAA")
            fasta, assignments = self._write_inputs(
                root,
                component_id=component_id,
                reference_id="short_reference",
                accession="P12345",
                sequence="AA",
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertTrue(bundle.has_errors)
            mapping = bundle.component_mappings[0]
            self.assertIs(mapping.status, SequenceMappingStatus.AMBIGUOUS)
            self.assertTrue(mapping.alignment_ambiguous)
            self.assertTrue(
                any(
                    issue.code == "ambiguous_sequence_alignment"
                    for issue in bundle.issues
                )
            )
            self.assertTrue(
                all(
                    residue.status is MappingStatus.AMBIGUOUS
                    for residue in bundle.residue_mappings
                )
            )

    def test_optimal_alignment_scan_fails_closed_at_cap(self) -> None:
        first = SimpleNamespace(score=10.0, indices=((0, 1), (0, 1)))
        same = SimpleNamespace(score=10.0, indices=((0, 1), (0, 1)))
        ambiguous, count, capped = _scan_optimal_alignment_ties(
            iter([same, same, same]),
            first,
            {0: 0, 1: 1},
            maximum_alignments=3,
        )
        self.assertTrue(ambiguous)
        self.assertEqual(count, 4)
        self.assertTrue(capped)

    def test_optimal_alignment_scan_detects_different_map_before_cap(self) -> None:
        first = SimpleNamespace(score=10.0, indices=((0, 1), (0, 1)))
        different = SimpleNamespace(score=10.0, indices=((0, 1), (0, 2)))
        ambiguous, count, capped = _scan_optimal_alignment_ties(
            iter([different]),
            first,
            {0: 0, 1: 1},
        )
        self.assertTrue(ambiguous)
        self.assertEqual(count, 2)
        self.assertFalse(capped)

    def test_noncanonical_exact_placement_requires_review(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, component_id = self._inspection_from_sequence(
                root, "AX", component_index=1
            )
            fasta, assignments = self._write_inputs(
                root,
                component_id=component_id,
                reference_id="ambiguous_reference",
                accession="P12345",
                sequence="MMAXVV",
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            mapping = bundle.component_mappings[0]
            self.assertIs(mapping.status, SequenceMappingStatus.REVIEW_REQUIRED)
            self.assertTrue(
                any(
                    issue.code == "ambiguous_component_sequence_residues"
                    for issue in bundle.issues
                )
            )
            ambiguous_residue = next(
                residue
                for residue in bundle.residue_mappings
                if residue.residue.label_seq_id == 2
            )
            self.assertIs(ambiguous_residue.status, MappingStatus.AMBIGUOUS)
            self.assertFalse(ambiguous_residue.reference_identity_confirmed)

    def test_fasta_header_accession_mismatch_is_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, component_id = self._inspection_from_sequence(root, "AC")
            fasta, assignments = self._write_inputs(
                root,
                component_id=component_id,
                reference_id="sp|Q99999|UNRELATED_HUMAN",
                accession="P12345",
                sequence="AC",
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )

            self.assertTrue(bundle.has_errors)
            self.assertTrue(
                any(
                    issue.code == "fasta_assignment_accession_mismatch"
                    for issue in bundle.issues
                )
            )
            self.assertFalse(
                any(
                    issue.code == "component_accession_mismatch"
                    for issue in bundle.issues
                )
            )

    def test_force_refuses_untracked_subdirectory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, component_id = self._inspection_from_sequence(root, "AC")
            fasta, assignments = self._write_inputs(
                root,
                component_id=component_id,
                reference_id="protein_reference",
                accession="P12345",
                sequence="AC",
            )
            bundle = map_structure_references(
                inspection,
                reference_fasta=fasta,
                assignments_csv=assignments,
            )
            output = root / "mapping"
            write_reference_mapping(bundle, output)
            (output / "manual_directory").mkdir()

            with self.assertRaisesRegex(
                MappingOutputExistsError,
                "non-file or symbolic-link entries",
            ):
                write_reference_mapping(bundle, output, overwrite=True)


if __name__ == "__main__":
    unittest.main()
