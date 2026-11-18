from __future__ import annotations

import gzip
import tempfile
import unittest
from pathlib import Path

from comavi.domain import PolymerType, StructureMethod, StructureProvider
from comavi.structures import (
    NonpolymerClass,
    StructureInspectionError,
    StructureIssueSeverity,
    inspect_mmcif,
)


FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class StructureInspectionTests(unittest.TestCase):
    def test_cryo_em_inventory_is_method_aware(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        summary = bundle.summary()
        self.assertEqual(bundle.structure_source.method, StructureMethod.CRYO_EM)
        self.assertEqual(bundle.structure_source.global_resolution_angstrom, 3.7)
        self.assertEqual(summary["selected_assembly_id"], "1")
        self.assertEqual(summary["component_count"], 5)
        self.assertEqual(summary["residue_count"], 5)
        self.assertEqual(summary["polymer_component_counts"]["protein"], 2)
        self.assertEqual(summary["polymer_component_counts"]["dna"], 2)
        self.assertNotIn("plddt", bundle.structure_source.to_record())

    def test_repeated_components_and_chain_names_remain_distinct(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        proteins = [
            item
            for item in bundle.components
            if item.component.polymer_type is PolymerType.PROTEIN
        ]
        self.assertEqual([item.component.copy_index for item in proteins], [1, 2])
        self.assertNotEqual(
            proteins[0].component.component_id,
            proteins[1].component.component_id,
        )
        self.assertEqual(proteins[0].component.author_chain_id, "X")
        self.assertEqual(proteins[1].component.author_chain_id, "Y")
        self.assertEqual(proteins[0].component.gene, "GENE1")
        self.assertEqual(
            proteins[0].component.sequence_accession.display,
            "P12345",
        )

    def test_residue_completeness_is_explicit(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        residues = {item.source_asym_id: item for item in bundle.residues}
        alanine = residues["A"]
        cysteine = residues["B"]
        self.assertTrue(alanine.backbone_complete)
        self.assertTrue(alanine.sidechain_complete)
        self.assertIn("alternate_locations", alanine.quality_flags)
        self.assertIn("partial_occupancy", alanine.quality_flags)
        self.assertTrue(cysteine.backbone_complete)
        self.assertFalse(cysteine.sidechain_complete)
        self.assertIn("missing_heavy_atoms:SG", cysteine.quality_flags)

    def test_nonpolymer_ion_classification_is_reviewable(self) -> None:
        bundle = inspect_mmcif(FIXTURE)
        zinc = next(
            item
            for item in bundle.components
            if item.component.polymer_type is PolymerType.NONPOLYMER
        )
        self.assertEqual(zinc.chemical_component_id, "ZN")
        self.assertEqual(zinc.nonpolymer_class, NonpolymerClass.ION)
        self.assertEqual(zinc.retention_default, "review_ion_or_cofactor")
        self.assertTrue(zinc.in_selected_assembly)

    def test_water_is_distinguished_from_other_nonpolymers(self) -> None:
        text = (
            FIXTURE.read_text(encoding="utf-8")
            .replace("'ZINC ION'", "'WATER'")
            .replace("E 3 ZN Z 500", "E 3 HOH Z 500")
            .replace(". ZN E 3 . ?", ". HOH E 3 . ?")
            .replace("500 ZN Z ZN 1", "500 HOH Z O 1")
        )
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "water.cif"
            source.write_text(text, encoding="utf-8")
            bundle = inspect_mmcif(source)
        water = next(
            item
            for item in bundle.components
            if item.component.polymer_type is PolymerType.NONPOLYMER
        )
        self.assertEqual(water.nonpolymer_class, NonpolymerClass.WATER)
        self.assertEqual(water.retention_default, "drop_water_by_default")

    def test_provider_and_accession_can_be_supplied_explicitly(self) -> None:
        bundle = inspect_mmcif(
            FIXTURE,
            provider=StructureProvider.PDB,
            accession="6LTJ",
        )
        self.assertEqual(bundle.structure_source.provider, StructureProvider.PDB)
        self.assertEqual(bundle.structure_source.accession, "6LTJ")

    def test_gzipped_mmcif_is_supported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            target = Path(temporary) / "source.cif.gz"
            with gzip.open(target, "wt", encoding="utf-8") as handle:
                handle.write(FIXTURE.read_text(encoding="utf-8"))
            bundle = inspect_mmcif(target)
        self.assertEqual(bundle.structure_source.method, StructureMethod.CRYO_EM)
        self.assertEqual(len(bundle.components), 5)

    def test_missing_requested_assembly_fails_closed(self) -> None:
        with self.assertRaisesRegex(StructureInspectionError, "available"):
            inspect_mmcif(FIXTURE, assembly_id="99")

    def test_nonidentity_operator_blocks_unexpanded_assembly(self) -> None:
        text = FIXTURE.read_text(encoding="utf-8").replace(
            "1 1 A,B,C,D,E\n",
            "1 '(1,2)' A,B,C,D,E\n",
        )
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "expanded.cif"
            source.write_text(text, encoding="utf-8")
            bundle = inspect_mmcif(source)
        matching = [
            issue
            for issue in bundle.issues
            if issue.code == "assembly_coordinate_expansion_required"
        ]
        self.assertEqual(len(matching), 1)
        self.assertEqual(matching[0].severity, StructureIssueSeverity.ERROR)
        self.assertTrue(bundle.has_errors)
        self.assertEqual(bundle.summary()["inspection_status"], "blocked")
        assembly = bundle.assemblies[0]
        self.assertTrue(assembly.requires_coordinate_expansion)

    def test_multiple_assemblies_require_explicit_selection(self) -> None:
        text = FIXTURE.read_text(encoding="utf-8").replace(
            "1 'author_defined_assembly' 'author evidence' pentameric 5\n",
            "1 'author_defined_assembly' 'author evidence' pentameric 5\n"
            "2 'alternate assembly' 'test evidence' dimeric 2\n",
        ).replace(
            "1 1 A,B,C,D,E\n",
            "1 1 A,B,C,D,E\n2 1 A,B\n",
        )
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "multiple.cif"
            source.write_text(text, encoding="utf-8")
            unresolved = inspect_mmcif(source)
            selected = inspect_mmcif(source, assembly_id="2")
        self.assertTrue(unresolved.has_errors)
        self.assertIn(
            "assembly_selection_required",
            {issue.code for issue in unresolved.issues},
        )
        self.assertEqual(selected.selected_assembly_id, "2")
        selected_by_asym = {
            item.component.source_asym_id: item.in_selected_assembly
            for item in selected.components
        }
        self.assertTrue(selected_by_asym["A"])
        self.assertTrue(selected_by_asym["B"])
        self.assertFalse(selected_by_asym["C"])

    def test_ambiguous_author_chain_mapping_is_not_guessed(self) -> None:
        extra = (
            "ATOM 17 C CA . ALA A 1 1 ? 1.0 0.0 0.0 1.00 20.0 "
            "10 ALA Q CA 1\n"
        )
        # Insert immediately before the final atom-loop terminator.
        text = FIXTURE.read_text(encoding="utf-8")
        marker = "HETATM 16 ZN ZN . ZN E 3 . ? 5.0 5.0 5.0 1.00 15.0 500 ZN Z ZN 1\n"
        text = text.replace(marker, marker + extra)
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "ambiguous_chain.cif"
            source.write_text(text, encoding="utf-8")
            bundle = inspect_mmcif(source)
        component_a = next(
            item.component
            for item in bundle.components
            if item.component.source_asym_id == "A"
        )
        self.assertIsNone(component_a.author_chain_id)
        self.assertIn(
            "ambiguous_author_chain_mapping",
            {issue.code for issue in bundle.issues},
        )
        self.assertTrue(bundle.has_errors)

    def test_unrecognized_method_is_visible_warning(self) -> None:
        text = FIXTURE.read_text(encoding="utf-8").replace(
            "_exptl.method 'ELECTRON MICROSCOPY'\n",
            "",
        )
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "methodless.cif"
            source.write_text(text, encoding="utf-8")
            bundle = inspect_mmcif(source)
        self.assertEqual(bundle.structure_source.method, StructureMethod.OTHER)
        self.assertIn(
            "unrecognized_structure_method",
            {issue.code for issue in bundle.issues},
        )

    def test_non_mmcif_extension_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "source.txt"
            source.write_text("data_TEST\n", encoding="utf-8")
            with self.assertRaisesRegex(StructureInspectionError, "accepts"):
                inspect_mmcif(source)


if __name__ == "__main__":
    unittest.main()
