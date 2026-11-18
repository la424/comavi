from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from comavi.inputs import InputFormat, detect_input_format, load_variant_input


class LegacyProteinCsvTests(unittest.TestCase):
    def test_reads_current_public_schema_and_deduplicates_identity(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text(
                "gene,ref_aa,position,alt_aa,system,variant\n"
                " actb ,e,117,d,cbaf,E117D\n"
                "ACTB,E,117,D,other,E117D duplicate\n"
                "SMARCA4,R,451,P,cbaf,R451P\n",
                encoding="utf-8-sig",
            )
            self.assertIs(detect_input_format(path), InputFormat.LEGACY_PROTEIN_CSV)
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.protein_substitutions), 2)
        self.assertEqual(len(bundle.source_links), 3)
        self.assertEqual(bundle.info_count, 1)
        self.assertEqual(bundle.error_count, 0)
        first = bundle.protein_substitutions[0]
        self.assertEqual(first.gene, "ACTB")
        self.assertEqual(first.hgvsp_short, "p.E117D")
        self.assertEqual(dict(bundle.source_links[0].metadata)["legacy_system"], "cbaf")

    def test_invalid_row_is_structured_error_not_exception(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,not-a-number,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertTrue(bundle.has_errors)
        self.assertEqual(bundle.issues[0].code, "invalid_protein_substitution")
        self.assertEqual(len(bundle.protein_substitutions), 0)

    def test_missing_columns_are_reported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text("gene,position\nACTB,117\n", encoding="utf-8")
            bundle = load_variant_input(
                path,
                input_format=InputFormat.LEGACY_PROTEIN_CSV,
            )
        self.assertEqual(bundle.issues[0].code, "missing_required_columns")


    def test_extra_annotation_columns_are_disclosed_not_interpreted(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text(
                "gene,ref_aa,position,alt_aa,AlphaMissense,franklin\n"
                "ACTB,E,117,D,0.92,pathogenic\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.protein_substitutions), 1)
        self.assertEqual(bundle.info_count, 1)
        self.assertEqual(
            bundle.issues[0].code,
            "uninterpreted_columns_present",
        )
        columns = dict(bundle.metadata)["uninterpreted_columns"].split(",")
        self.assertEqual(columns, ["alphamissense", "franklin"])

    def test_duplicate_canonical_headers_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text(
                "gene,ref_aa,reference_amino_acid,position,alt_aa\n"
                "ACTB,E,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(
                path,
                input_format=InputFormat.LEGACY_PROTEIN_CSV,
            )
        self.assertEqual(bundle.issues[0].code, "invalid_header")

    def test_extra_csv_values_are_not_silently_ignored(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.csv"
            path.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D,unexpected\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.issues[0].code, "malformed_csv_row")
        self.assertEqual(len(bundle.protein_substitutions), 0)



if __name__ == "__main__":
    unittest.main()
