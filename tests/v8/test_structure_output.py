from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from comavi.structures import (
    StructureOutputExistsError,
    inspect_mmcif,
    write_structure_inspection,
)


FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class StructureOutputTests(unittest.TestCase):
    def test_writes_hashed_atomic_bundle(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        with tempfile.TemporaryDirectory() as temporary:
            output = write_structure_inspection(
                bundle,
                Path(temporary) / "inspection",
            )
            manifest = json.loads(
                (output / "structure_inspection_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            for name, expected in manifest["output_sha256"].items():
                observed = hashlib.sha256((output / name).read_bytes()).hexdigest()
                self.assertEqual(observed, expected)
            self.assertTrue((output / "assemblies.csv").is_file())
            self.assertTrue((output / "components.csv").is_file())
            self.assertTrue((output / "observed_residues.csv").is_file())
            summary = json.loads(
                (output / "preflight_summary.json").read_text(encoding="utf-8")
            )
            self.assertEqual(summary["inspection_status"], "complete")
            self.assertEqual(
                manifest["inspection_scope"],
                "mmcif_source_preflight_v1",
            )

    def test_force_replaces_only_recognized_bundle(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inspection"
            write_structure_inspection(bundle, output)
            write_structure_inspection(bundle, output, overwrite=True)
            (output / "unexpected.txt").write_text("do not delete", encoding="utf-8")
            with self.assertRaises(StructureOutputExistsError):
                write_structure_inspection(bundle, output, overwrite=True)

    def test_force_refuses_unrelated_directory(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inspection"
            output.mkdir()
            (output / "notes.txt").write_text("unrelated", encoding="utf-8")
            with self.assertRaises(StructureOutputExistsError):
                write_structure_inspection(bundle, output, overwrite=True)


if __name__ == "__main__":
    unittest.main()
