from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from comavi.inputs import (
    OutputExistsError,
    UnsafeOverwriteError,
    load_variant_input,
    write_variant_bundle,
)


class InputOutputTests(unittest.TestCase):
    def test_writes_hashed_review_bundle_atomically(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(source)
            output = write_variant_bundle(bundle, root / "normalized")
            manifest = json.loads(
                (output / "normalization_manifest.json").read_text(encoding="utf-8")
            )
            self.assertFalse(
                manifest["normalization_scope"][
                    "reference_backed_left_alignment"
                ]
            )
            self.assertFalse(
                manifest["normalization_scope"][
                    "genomic_allele_reconstruction_from_protein_change"
                ]
            )
            review_file = output / "protein_substitutions.csv"
            digest = hashlib.sha256(review_file.read_bytes()).hexdigest()
            self.assertEqual(
                manifest["output_sha256"]["protein_substitutions.csv"],
                digest,
            )
            with self.assertRaises(OutputExistsError):
                write_variant_bundle(bundle, output)
            write_variant_bundle(bundle, output, overwrite=True)
            self.assertTrue((output / "source_links.jsonl").exists())

    def test_force_refuses_unrelated_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(source)
            unrelated = root / "unrelated"
            unrelated.mkdir()
            (unrelated / "important.txt").write_text("do not delete")
            with self.assertRaises(UnsafeOverwriteError):
                write_variant_bundle(bundle, unrelated, overwrite=True)
            self.assertEqual(
                (unrelated / "important.txt").read_text(),
                "do not delete",
            )


    def test_force_refuses_untracked_file_in_existing_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(source)
            output = write_variant_bundle(bundle, root / "normalized")
            (output / "notes.txt").write_text("preserve me", encoding="utf-8")
            with self.assertRaises(UnsafeOverwriteError):
                write_variant_bundle(bundle, output, overwrite=True)
            self.assertTrue((output / "notes.txt").exists())



if __name__ == "__main__":
    unittest.main()
