from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.domain import AnalysisAxis, PolymerType
from comavi.structures import (
    AnalysisViewOutputExistsError,
    AnalysisViewPreparationError,
    inspect_mmcif,
    load_prepared_analysis_view,
    map_structure_references,
    prepare_analysis_view,
    realize_biological_assembly,
    write_assembly_realization,
    write_prepared_analysis_view,
    write_reference_mapping,
    write_structure_inspection,
)
from comavi.structures.assembly_models import AssemblyComponentInstance
from comavi.structures.view_models import AnalysisViewSpecification
from comavi.structures.view_preparation import _assign_foldx_chains

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"
EXPANSION_FIXTURE = (
    Path(__file__).parent / "fixtures" / "assembly_expansion.cif"
)


class AnalysisViewPreparationTests(unittest.TestCase):
    def _prerequisites(
        self,
        root: Path,
        *,
        source: Path = FIXTURE,
    ) -> tuple[Path, Path, Path, dict[str, object]]:
        inspection_bundle = inspect_mmcif(source)
        inspection = root / "inspection"
        write_structure_inspection(inspection_bundle, inspection)

        assembly_bundle = realize_biological_assembly(source, inspection)
        assembly = root / "assembly"
        write_assembly_realization(assembly_bundle, assembly)

        source_a = next(
            item.component
            for item in inspection_bundle.components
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
                    "notes": "explicit test mapping",
                }
            )
        mapping_bundle = map_structure_references(
            inspection,
            reference_fasta=fasta,
            assignments_csv=assignments,
        )
        mapping = root / "mapping"
        write_reference_mapping(mapping_bundle, mapping)
        by_asym: dict[str, object] = {}
        for item in assembly_bundle.components:
            by_asym.setdefault(item.source_asym_id, item)
        return inspection, assembly, mapping, by_asym

    def _specification(
        self,
        root: Path,
        *,
        protein: object,
        dna: tuple[object, ...] = (),
        expected_amino_acid: str = "A",
        name: str = "test_view",
    ) -> Path:
        protein_id = protein.assembly_component_id
        dna_ids = [item.assembly_component_id for item in dna]
        axes = ["contact_geometry"]
        if dna_ids:
            axes.append("protein_dna_binding")
        specification = {
            "name": name,
            "included_component_ids": [protein_id, *dna_ids],
            "supported_axes": axes,
            "target_component_id": protein_id,
            "partner_groups": [],
            "nucleic_acid_component_ids": dna_ids,
            "retained_nonpolymer_ids": [],
            "required_reference_residues": [
                {
                    "assembly_component_id": protein_id,
                    "protein_accession": "P12345",
                    "reference_position": 3,
                    "expected_amino_acid": expected_amino_acid,
                    "label": "variant site",
                }
            ],
            "altloc_policy": "highest_residue_occupancy",
            "require_all_protein_mappings": True,
            "notes": ["deterministic unit-test view"],
        }
        path = root / f"{name}.json"
        path.write_text(
            json.dumps(specification, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        return path

    def test_dna_view_exports_deterministic_chain_and_residue_maps(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(
                root,
                protein=by_asym["A"],
                dna=(by_asym["C"], by_asym["D"]),
            )
            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )

        prepared = artifacts.prepared_view
        self.assertFalse(prepared.has_errors)
        self.assertEqual(prepared.summary()["view_status"], "complete")
        self.assertEqual(
            [item.foldx_chain_id for item in prepared.chain_assignments],
            ["A", "B", "C"],
        )
        self.assertEqual(prepared.pdb_atom_count, 9)
        self.assertIsNotNone(artifacts.pdb_text)
        atom_lines = [
            line
            for line in artifacts.pdb_text.splitlines()
            if line.startswith(("ATOM  ", "HETATM"))
        ]
        self.assertEqual(len(atom_lines), 9)
        self.assertTrue(all(len(line) == 80 for line in atom_lines))
        ter_lines = [
            line for line in artifacts.pdb_text.splitlines() if line.startswith("TER")
        ]
        self.assertEqual(len(ter_lines), 3)
        self.assertTrue(all(len(line) == 80 for line in ter_lines))
        self.assertEqual(sum(" CB " in line for line in atom_lines), 1)
        cb_line = next(line for line in atom_lines if " CB " in line)
        self.assertIn("  0.60", cb_line)
        self.assertEqual(cb_line[16], " ")
        self.assertEqual(
            prepared.required_residue_checks[0].status.value,
            "pass",
        )

    def test_required_reference_mismatch_blocks_pdb_but_writes_review_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(
                root,
                protein=by_asym["A"],
                expected_amino_acid="G",
                name="blocked_view",
            )
            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )
            output = root / "view"
            write_prepared_analysis_view(artifacts, output)

            self.assertTrue(artifacts.prepared_view.has_errors)
            self.assertIsNone(artifacts.pdb_text)
            self.assertFalse((output / "prepared_view.pdb").exists())
            summary = json.loads(
                (output / "view_summary.json").read_text(encoding="utf-8")
            )
            self.assertEqual(summary["view_status"], "blocked")
            manifest = json.loads(
                (output / "analysis_view_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertFalse(manifest["pdb"]["emitted"])
            self.assertFalse(
                manifest["scientific_contract"]["foldx_invoked"]
            )
            loaded = load_prepared_analysis_view(output)
            self.assertIsNone(loaded.pdb_text)
            self.assertEqual(
                loaded.prepared_view.to_record(),
                artifacts.prepared_view.to_record(),
            )

    def test_transformed_assembly_copy_changes_exported_coordinates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, _ = self._prerequisites(
                root,
                source=EXPANSION_FIXTURE,
            )
            assembly_bundle = realize_biological_assembly(
                EXPANSION_FIXTURE,
                inspection,
            )
            translated = next(
                item for item in assembly_bundle.components if not item.is_identity_transform
            )
            spec = self._specification(root, protein=translated, name="translated")
            artifacts = prepare_analysis_view(
                EXPANSION_FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )

        self.assertFalse(artifacts.prepared_view.has_errors)
        first_atom = next(
            line
            for line in artifacts.pdb_text.splitlines()
            if line.startswith("ATOM  ")
        )
        self.assertAlmostEqual(float(first_atom[30:38]), 10.0, places=3)

    def test_unknown_component_is_rejected_before_export(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            value = json.loads(spec.read_text(encoding="utf-8"))
            value["included_component_ids"] = ["acmp_not_real"]
            value["target_component_id"] = "acmp_not_real"
            value["required_reference_residues"][0][
                "assembly_component_id"
            ] = "acmp_not_real"
            spec.write_text(json.dumps(value), encoding="utf-8")
            with self.assertRaisesRegex(
                AnalysisViewPreparationError,
                "unknown assembly components",
            ):
                prepare_analysis_view(
                    FIXTURE,
                    inspection,
                    assembly,
                    mapping,
                    spec,
                )

    def test_non_nucleic_acid_cannot_be_declared_as_dna(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            value = json.loads(spec.read_text(encoding="utf-8"))
            protein_id = by_asym["A"].assembly_component_id
            value["supported_axes"] = ["contact_geometry", "protein_dna_binding"]
            value["nucleic_acid_component_ids"] = [protein_id]
            spec.write_text(json.dumps(value), encoding="utf-8")

            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )

        self.assertTrue(artifacts.prepared_view.has_errors)
        self.assertIsNone(artifacts.pdb_text)
        self.assertIn(
            "declared_nucleic_acid_component_is_not_nucleic_acid",
            {item.code for item in artifacts.prepared_view.issues},
        )

    def test_polymer_cannot_be_declared_as_retained_nonpolymer(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            value = json.loads(spec.read_text(encoding="utf-8"))
            value["retained_nonpolymer_ids"] = [
                by_asym["A"].assembly_component_id
            ]
            spec.write_text(json.dumps(value), encoding="utf-8")

            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )

        self.assertTrue(artifacts.prepared_view.has_errors)
        self.assertIsNone(artifacts.pdb_text)
        self.assertIn(
            "retained_nonpolymer_id_is_polymer",
            {item.code for item in artifacts.prepared_view.issues},
        )

    def test_chain_capacity_fails_before_legacy_pdb_export(self) -> None:
        identity = (
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
        )
        components = tuple(
            AssemblyComponentInstance(
                structure_id="str_test",
                assembly_id="1",
                source_component_id=f"cmp_{index}",
                source_asym_id=f"ASYM_{index}",
                source_entity_id=str(index),
                source_author_chain_id=None,
                polymer_type=PolymerType.PROTEIN,
                label=f"protein_{index}",
                copy_index=1,
                operator_ids=("1",),
                composite_matrix=identity,
                composite_vector=(0.0, 0.0, 0.0),
            )
            for index in range(1, 28)
        )
        component_map = {
            item.assembly_component_id: item for item in components
        }
        specification = AnalysisViewSpecification(
            name="too_many_chains",
            included_component_ids=tuple(component_map),
            supported_axes=frozenset({AnalysisAxis.CONTACT_GEOMETRY}),
        )

        with self.assertRaisesRegex(
            AnalysisViewPreparationError,
            "at most 26 one-character chains",
        ):
            _assign_foldx_chains(specification, component_map, [])

    def test_output_bundle_is_hashed_and_safe_to_replace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )
            output = root / "view"
            write_prepared_analysis_view(artifacts, output)
            manifest = json.loads(
                (output / "analysis_view_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                manifest["preparation_scope"],
                "analysis_view_preparation_v1",
            )
            self.assertIn("prepared_view.pdb", manifest["output_sha256"])
            loaded = load_prepared_analysis_view(output)
            self.assertEqual(
                loaded.prepared_view.to_record(),
                artifacts.prepared_view.to_record(),
            )
            self.assertEqual(loaded.pdb_text, artifacts.pdb_text)
            self.assertEqual(
                loaded.specification.to_record(),
                artifacts.specification.to_record(),
            )
            write_prepared_analysis_view(artifacts, output, overwrite=True)
            (output / "manual.txt").write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(AnalysisViewOutputExistsError):
                write_prepared_analysis_view(artifacts, output, overwrite=True)

    def test_tampered_view_bundle_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )
            output = root / "view"
            write_prepared_analysis_view(artifacts, output)
            (output / "prepared_view.pdb").write_text(
                "tampered\n",
                encoding="ascii",
            )
            with self.assertRaisesRegex(
                AnalysisViewPreparationError,
                "SHA-256 verification",
            ):
                load_prepared_analysis_view(output)

    def test_manifest_summary_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, by_asym = self._prerequisites(root)
            spec = self._specification(root, protein=by_asym["A"])
            artifacts = prepare_analysis_view(
                FIXTURE,
                inspection,
                assembly,
                mapping,
                spec,
            )
            output = root / "view"
            write_prepared_analysis_view(artifacts, output)
            manifest_path = output / "analysis_view_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["summary"]["pdb_atom_count"] = 999
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )

            with self.assertRaisesRegex(
                AnalysisViewPreparationError,
                "manifest summary disagrees",
            ):
                load_prepared_analysis_view(output)

if __name__ == "__main__":
    unittest.main()
