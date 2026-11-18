from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from comavi.structures import (
    AssemblyOutputExistsError,
    CartesianOperator,
    assembly_manifest_sha256,
    compose_operators,
    inspect_mmcif,
    load_assembly_realization,
    parse_operator_expression,
    realize_biological_assembly,
    write_assembly_realization,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"
EXPANSION_FIXTURE = (
    Path(__file__).parent / "fixtures" / "assembly_expansion.cif"
)


class AssemblyRealizationTests(unittest.TestCase):
    def _inspection(self, root: Path, source: Path) -> Path:
        output = root / "inspection"
        write_structure_inspection(inspect_mmcif(source), output)
        return output

    def test_operator_expression_uses_right_to_left_application_order(self) -> None:
        observed = parse_operator_expression(
            "(1-2)(3,4)",
            available_operator_ids=frozenset({"1", "2", "3", "4"}),
        )
        self.assertEqual(
            observed,
            (("3", "1"), ("4", "1"), ("3", "2"), ("4", "2")),
        )

    def test_operator_expression_rejects_unknown_and_unbounded_expansion(self) -> None:
        with self.assertRaisesRegex(ValueError, "undefined operations"):
            parse_operator_expression(
                "(1,2)", available_operator_ids=frozenset({"1"})
            )
        with self.assertRaisesRegex(ValueError, "exceeding"):
            parse_operator_expression("(1-100)", maximum_combinations=10)

    def test_operator_composition_matches_sequential_application(self) -> None:
        translate = CartesianOperator(
            operator_id="T",
            matrix=((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
            vector=(5.0, 0.0, 0.0),
        )
        rotate = CartesianOperator(
            operator_id="R",
            matrix=((0.0, -1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
            vector=(0.0, 0.0, 0.0),
        )
        matrix, vector = compose_operators((translate, rotate))
        point = (1.0, 2.0, 3.0)
        sequential = rotate.apply(translate.apply(point))
        composed = tuple(
            sum(matrix[row][column] * point[column] for column in range(3))
            + vector[row]
            for row in range(3)
        )
        self.assertEqual(composed, sequential)

    def test_identity_assembly_preserves_all_declared_components(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection = self._inspection(root, FIXTURE)
            bundle = realize_biological_assembly(FIXTURE, inspection)

        self.assertFalse(bundle.has_errors)
        self.assertEqual(len(bundle.components), 5)
        self.assertTrue(all(item.is_identity_transform for item in bundle.components))
        self.assertEqual(
            [item.source_asym_id for item in bundle.components],
            ["A", "B", "C", "D", "E"],
        )

    def test_nonidentity_operators_create_distinct_physical_copies(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection = self._inspection(root, EXPANSION_FIXTURE)
            bundle = realize_biological_assembly(EXPANSION_FIXTURE, inspection)

        self.assertFalse(bundle.has_errors)
        self.assertEqual(len(bundle.components), 2)
        self.assertNotEqual(
            bundle.components[0].assembly_component_id,
            bundle.components[1].assembly_component_id,
        )
        self.assertEqual(
            bundle.components[0].transform((0.0, 0.0, 0.0)),
            (0.0, 0.0, 0.0),
        )
        self.assertEqual(
            bundle.components[1].transform((0.0, 0.0, 0.0)),
            (10.0, 0.0, 0.0),
        )
        self.assertTrue(
            any(
                item.code == "source_expansion_requirement_resolved"
                for item in bundle.issues
            )
        )

    def test_realization_bundle_round_trips_and_is_safe_to_replace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection = self._inspection(root, FIXTURE)
            bundle = realize_biological_assembly(FIXTURE, inspection)
            output = root / "assembly"
            write_assembly_realization(bundle, output)
            loaded = load_assembly_realization(output)

            self.assertEqual(loaded.to_record(), bundle.to_record())
            self.assertEqual(len(assembly_manifest_sha256(output)), 64)
            manifest = json.loads(
                (output / "assembly_realization_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                manifest["realization_scope"],
                "biological_assembly_realization_v1",
            )
            write_assembly_realization(bundle, output, overwrite=True)
            (output / "manual.txt").write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(AssemblyOutputExistsError):
                write_assembly_realization(bundle, output, overwrite=True)

    def test_manifest_summary_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection = self._inspection(root, FIXTURE)
            bundle = realize_biological_assembly(FIXTURE, inspection)
            output = root / "assembly"
            write_assembly_realization(bundle, output)
            manifest_path = output / "assembly_realization_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["summary"]["assembly_component_count"] = 999
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(
                ValueError,
                "manifest summary disagrees",
            ):
                load_assembly_realization(output)


if __name__ == "__main__":
    unittest.main()
