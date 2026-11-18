from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from comavi.structures import (
    StructureInspectionError,
    inspect_mmcif,
    load_structure_inspection,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class StructureBundleIoTests(unittest.TestCase):
    def test_verified_bundle_round_trip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "inspection"
            original = inspect_mmcif(FIXTURE)
            write_structure_inspection(original, output)
            loaded = load_structure_inspection(output)

            self.assertEqual(
                loaded.structure_source.structure_id,
                original.structure_source.structure_id,
            )
            self.assertEqual(loaded.summary(), original.summary())
            self.assertEqual(
                [item.component.component_id for item in loaded.components],
                [item.component.component_id for item in original.components],
            )

    def test_tampered_bundle_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "inspection"
            write_structure_inspection(inspect_mmcif(FIXTURE), output)
            component_path = output / "components.jsonl"
            component_path.write_text(
                component_path.read_text(encoding="utf-8") + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                StructureInspectionError, "SHA-256 verification"
            ):
                load_structure_inspection(output)

    def test_extra_file_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "inspection"
            write_structure_inspection(inspect_mmcif(FIXTURE), output)
            (output / "notes.txt").write_text("manual edit\n", encoding="utf-8")
            with self.assertRaisesRegex(
                StructureInspectionError, "contents differ"
            ):
                load_structure_inspection(output)

    def test_serialized_identifier_tampering_is_detected_without_hash_check(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "inspection"
            write_structure_inspection(inspect_mmcif(FIXTURE), output)
            source_path = output / "structure_source.json"
            source = json.loads(source_path.read_text(encoding="utf-8"))
            source["structure_id"] = "st_forged"
            source_path.write_text(
                json.dumps(source, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                StructureInspectionError, "recomputed stable identifier"
            ):
                load_structure_inspection(output, verify_hashes=False)


if __name__ == "__main__":
    unittest.main()
