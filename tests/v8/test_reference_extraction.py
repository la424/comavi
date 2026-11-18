from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.cli import main
from comavi.structures import (
    ReferenceExtractionOutputExistsError,
    ReferenceMappingError,
    extract_mmcif_reference_segments,
    inspect_mmcif,
    map_structure_references,
    write_reference_extraction,
    write_reference_mapping,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "reference_segment_cryo_em.cif"


class ReferenceExtractionTests(unittest.TestCase):
    def _inspection(self, root: Path):
        bundle = inspect_mmcif(FIXTURE, assembly_id="1")
        output = root / "inspection"
        write_structure_inspection(bundle, output)
        proteins = [
            item
            for item in bundle.components
            if item.component.polymer_type.value == "protein"
        ]
        return bundle, output, proteins

    def test_extracts_coordinate_aware_reference_segments(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins = self._inspection(root)
            self.assertIsNone(proteins[0].component.gene)
            self.assertEqual(proteins[0].gene_aliases, ("ALIAS1", "GENE1"))
            bundle = extract_mmcif_reference_segments(
                FIXTURE,
                inspection_directory=inspection,
                component_ids=[proteins[0].component.component_id],
            )
            self.assertFalse(bundle.has_errors)
            self.assertEqual(len(bundle.segments), 1)
            segment = bundle.segments[0]
            self.assertEqual(segment.accession.display, "P12345")
            self.assertEqual(segment.coordinate_start, 377)
            self.assertEqual(segment.coordinate_end, 378)
            self.assertEqual(segment.sequence, "AC")
            self.assertEqual(bundle.assignments[0].reference_start, 377)

            output = root / "extracted"
            write_reference_extraction(bundle, output)
            self.assertTrue((output / "reference_segments.fasta").is_file())
            with (output / "component_reference_assignments.csv").open(
                encoding="utf-8", newline=""
            ) as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["reference_start"], "377")

            mapping = map_structure_references(
                inspection,
                reference_fasta=output / "reference_segments.fasta",
                assignments_csv=output / "component_reference_assignments.csv",
            )
            self.assertFalse(mapping.has_errors)
            observed = mapping.residue_mappings[0]
            self.assertEqual(observed.reference_position, 377)
            mapped_output = root / "mapping"
            write_reference_mapping(mapping, mapped_output)
            reloaded_summary = json.loads(
                (mapped_output / "mapping_summary.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(reloaded_summary["mapping_status"], "complete")


    def test_source_hash_mismatch_is_blocked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins = self._inspection(root)
            modified = root / "modified.cif"
            modified.write_text(
                FIXTURE.read_text(encoding="utf-8") + "\n# changed\n",
                encoding="utf-8",
            )
            with self.assertRaises(ReferenceMappingError):
                extract_mmcif_reference_segments(
                    modified,
                    inspection_directory=inspection,
                    component_ids=[proteins[0].component.component_id],
                )

    def test_multiple_reference_segments_are_blocked(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "multiple_segments.cif"
            text = FIXTURE.read_text(encoding="utf-8")
            text = text.replace(
                "1 1 UNP TEST_HUMAN P12345 AC 377\n",
                "1 1 UNP TEST_HUMAN P12345 AC 377\n"
                "2 1 UNP TEST2_HUMAN Q99999 AC 500\n",
            )
            text = text.replace(
                "1 Y P12345 377 378\n",
                "1 Y P12345 377 378\n"
                "2 X Q99999 500 501\n",
            )
            source.write_text(text, encoding="utf-8")
            inspection_bundle = inspect_mmcif(source, assembly_id="1")
            inspection = root / "inspection"
            write_structure_inspection(inspection_bundle, inspection)
            protein = next(
                item
                for item in inspection_bundle.components
                if item.component.source_asym_id == "A"
            )
            extraction = extract_mmcif_reference_segments(
                source,
                inspection_directory=inspection,
                component_ids=[protein.component.component_id],
            )
            self.assertTrue(extraction.has_errors)
            self.assertEqual(len(extraction.segments), 0)
            self.assertIn(
                "multiple_reference_segments_require_review",
                {item.code for item in extraction.issues},
            )

    def test_modified_bundle_is_not_replaced(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins = self._inspection(root)
            bundle = extract_mmcif_reference_segments(
                FIXTURE,
                inspection_directory=inspection,
                component_ids=[proteins[0].component.component_id],
            )
            output = root / "extracted"
            write_reference_extraction(bundle, output)
            (output / "reference_segments.fasta").write_text(
                ">tampered\nAA\n", encoding="utf-8"
            )
            with self.assertRaises(ReferenceExtractionOutputExistsError):
                write_reference_extraction(bundle, output, overwrite=True)

    def test_unrecognized_output_is_not_replaced(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins = self._inspection(root)
            bundle = extract_mmcif_reference_segments(
                FIXTURE,
                inspection_directory=inspection,
                component_ids=[proteins[0].component.component_id],
            )
            output = root / "extracted"
            output.mkdir()
            (output / "manual.txt").write_text("keep\n", encoding="utf-8")
            with self.assertRaises(ReferenceExtractionOutputExistsError):
                write_reference_extraction(bundle, output, overwrite=True)

    def test_cli_writes_a_mapping_ready_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, inspection, proteins = self._inspection(root)
            output = root / "extracted"
            result = main(
                [
                    "structure",
                    "extract-references",
                    str(FIXTURE),
                    "--inspection",
                    str(inspection),
                    "--component",
                    proteins[0].component.component_id,
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(result, 0)
            summary = json.loads(
                (output / "reference_extraction_summary.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(summary["extraction_status"], "complete")
            self.assertEqual(summary["reference_segment_count"], 1)


if __name__ == "__main__":
    unittest.main()
