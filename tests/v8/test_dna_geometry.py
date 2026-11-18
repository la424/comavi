from __future__ import annotations

import csv
import hashlib
import json
import random
import tempfile
import unittest
from collections.abc import Callable
from pathlib import Path

from comavi.cli import main
from comavi.dna import (
    DNAAtomRegion,
    ProteinDNAGeometryError,
    ProteinDNAGeometryParameters,
    ResidueDistanceStatus,
    ResidueProximityClass,
    analyze_protein_dna_contacts,
    classify_dna_atom_region,
    load_protein_dna_geometry,
    write_protein_dna_geometry,
)
from comavi.domain import PolymerType
from comavi.dna.geometry import _PDBAtom, _build_grid, _distance, _nearby_atoms
from comavi.structures import (
    inspect_mmcif,
    map_structure_references,
    prepare_analysis_view,
    realize_biological_assembly,
    write_assembly_realization,
    write_prepared_analysis_view,
    write_reference_mapping,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class ProteinDNAGeometryTests(unittest.TestCase):
    def _prepared_view(
        self,
        root: Path,
        *,
        dna_y: tuple[float, float] = (6.0, 9.0),
        include_dna: bool = True,
        source_transform: Callable[[str], str] | None = None,
        reference_sequence: str = "MMACVV",
        expected_amino_acid: str = "A",
    ) -> Path:
        source = root / "source.cif"
        text = FIXTURE.read_text(encoding="utf-8")
        text = text.replace("0.0 6.0 0.0", f"0.0 {dna_y[0]:.1f} 0.0")
        text = text.replace("1.0 6.0 0.0", f"1.0 {dna_y[0]:.1f} 0.0")
        text = text.replace("0.0 9.0 0.0", f"0.0 {dna_y[1]:.1f} 0.0")
        text = text.replace("1.0 9.0 0.0", f"1.0 {dna_y[1]:.1f} 0.0")
        if source_transform is not None:
            text = source_transform(text)
        source.write_text(text, encoding="utf-8")

        inspected = inspect_mmcif(source)
        inspection = root / "inspection"
        write_structure_inspection(inspected, inspection)
        assembly_bundle = realize_biological_assembly(source, inspection)
        assembly = root / "assembly"
        write_assembly_realization(assembly_bundle, assembly)

        source_a = next(
            item.component
            for item in inspected.components
            if item.component.source_asym_id == "A"
        )
        fasta = root / "references.fasta"
        fasta.write_text(
            f">protein_ref\n{reference_sequence}\n",
            encoding="utf-8",
        )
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
                    "notes": "geometry test",
                }
            )
        mapping_bundle = map_structure_references(
            inspection,
            reference_fasta=fasta,
            assignments_csv=assignments,
        )
        mapping = root / "mapping"
        write_reference_mapping(mapping_bundle, mapping)

        by_asym = {
            item.source_asym_id: item for item in assembly_bundle.components
        }
        protein_id = by_asym["A"].assembly_component_id
        dna_ids = (
            [
                by_asym["C"].assembly_component_id,
                by_asym["D"].assembly_component_id,
            ]
            if include_dna
            else []
        )
        spec = root / "view_spec.json"
        spec.write_text(
            json.dumps(
                {
                    "name": "dna_geometry_test_view",
                    "included_component_ids": [protein_id, *dna_ids],
                    "supported_axes": [
                        "contact_geometry",
                        *( ["protein_dna_binding"] if include_dna else [] ),
                    ],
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
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
        artifacts = prepare_analysis_view(
            source,
            inspection,
            assembly,
            mapping,
            spec,
        )
        view = root / "view"
        write_prepared_analysis_view(artifacts, view)
        return view

    def test_atom_region_classification_is_explicit(self) -> None:
        self.assertIs(classify_dna_atom_region("OP1"), DNAAtomRegion.PHOSPHATE)
        self.assertIs(classify_dna_atom_region("O5'"), DNAAtomRegion.SUGAR)
        self.assertIs(classify_dna_atom_region("O3T"), DNAAtomRegion.SUGAR)
        self.assertIs(classify_dna_atom_region("N7"), DNAAtomRegion.BASE)
        self.assertIs(classify_dna_atom_region("X1"), DNAAtomRegion.UNKNOWN)
        self.assertIs(classify_dna_atom_region(""), DNAAtomRegion.UNKNOWN)

    def test_direct_contacts_and_reference_mapping_are_reported(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)

        self.assertEqual(bundle.result.summary()["status"], "complete")
        self.assertGreater(bundle.result.contact_pair_count, 0)
        required = next(
            item for item in bundle.residue_summaries if item.required_residue
        )
        self.assertEqual(required.protein_accession, "P12345")
        self.assertEqual(required.reference_position, 3)
        self.assertEqual(required.reference_amino_acid, "A")
        self.assertIs(required.distance_status, ResidueDistanceStatus.EXACT)
        self.assertIs(required.proximity_class, ResidueProximityClass.DIRECT)
        self.assertLessEqual(required.minimum_distance_angstrom, 4.0)
        self.assertGreater(required.direct_atom_pair_count, 0)
        self.assertTrue(
            any(item.polar_close_contact for item in bundle.contact_pairs)
        )
        self.assertTrue(
            any(item.dna_region is DNAAtomRegion.SUGAR for item in bundle.contact_pairs)
        )

    def test_required_residue_gets_exact_distance_outside_nearby_cutoff(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(20.0, 24.0))
            bundle = analyze_protein_dna_contacts(view)

        required = next(
            item for item in bundle.residue_summaries if item.required_residue
        )
        self.assertEqual(bundle.result.contact_pair_count, 0)
        self.assertIs(required.distance_status, ResidueDistanceStatus.EXACT)
        self.assertIs(required.proximity_class, ResidueProximityClass.DISTAL)
        self.assertGreater(required.minimum_distance_angstrom, 8.0)
        self.assertTrue(
            any(
                issue.code == "no_direct_protein_dna_contacts"
                for issue in bundle.result.issues
            )
        )

    def test_geometry_bundle_round_trip_and_tamper_detection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)
            output = root / "geometry"
            write_protein_dna_geometry(bundle, output)
            loaded = load_protein_dna_geometry(output)
            self.assertEqual(loaded.result.to_record(), bundle.result.to_record())
            self.assertEqual(
                [item.to_record() for item in loaded.contact_pairs],
                [item.to_record() for item in bundle.contact_pairs],
            )
            with (output / "residue_geometry.csv").open(
                "a",
                encoding="utf-8",
            ) as handle:
                handle.write("tampered\n")
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "SHA-256 mismatch",
            ):
                load_protein_dna_geometry(output)

    def test_valid_bundle_can_be_replaced_but_tampered_bundle_cannot(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)
            output = root / "geometry"
            write_protein_dna_geometry(bundle, output)
            write_protein_dna_geometry(bundle, output, overwrite=True)
            self.assertEqual(
                load_protein_dna_geometry(output).result.geometry_id,
                bundle.result.geometry_id,
            )
            (output / "geometry_issues.csv").write_text(
                "tampered\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "SHA-256 mismatch",
            ):
                write_protein_dna_geometry(bundle, output, overwrite=True)

    def test_semantically_inconsistent_rehashed_bundle_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)
            output = root / "geometry"
            write_protein_dna_geometry(bundle, output)
            canonical = output / "protein_dna_geometry.json"
            record = json.loads(canonical.read_text(encoding="utf-8"))
            record["contact_pair_count"] += 1
            canonical.write_text(
                json.dumps(record, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            manifest_path = output / "protein_dna_geometry_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["output_sha256"][canonical.name] = hashlib.sha256(
                canonical.read_bytes()
            ).hexdigest()
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "contact_pair_count disagrees",
            ):
                load_protein_dna_geometry(output)

    def test_rehashed_scientific_contract_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)
            output = root / "geometry"
            write_protein_dna_geometry(bundle, output)
            manifest_path = output / "protein_dna_geometry_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["scientific_contract"]["energetic_effect_estimated"] = True
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "scientific contract is incomplete or altered",
            ):
                load_protein_dna_geometry(output)

    def test_symlink_geometry_directory_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            bundle = analyze_protein_dna_contacts(view)
            output = root / "geometry"
            write_protein_dna_geometry(bundle, output)
            link = root / "geometry_link"
            try:
                link.symlink_to(output, target_is_directory=True)
            except OSError:
                self.skipTest("directory symlinks are not supported on this platform")
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "not a regular directory",
            ):
                load_protein_dna_geometry(link)

    def test_geometry_is_deterministic_across_runs_and_output_paths(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            first = analyze_protein_dna_contacts(view)
            second = analyze_protein_dna_contacts(view)
            self.assertEqual(first.result.to_record(), second.result.to_record())
            self.assertEqual(
                [item.to_record() for item in first.contact_pairs],
                [item.to_record() for item in second.contact_pairs],
            )
            first_output = write_protein_dna_geometry(first, root / "first")
            second_output = write_protein_dna_geometry(second, root / "second")
            first_files = {
                path.name: path.read_bytes()
                for path in first_output.iterdir()
                if path.is_file()
            }
            second_files = {
                path.name: path.read_bytes()
                for path in second_output.iterdir()
                if path.is_file()
            }
            self.assertEqual(first_files, second_files)

    def test_hydrogens_are_excluded_by_default_and_optional_when_present(self) -> None:
        def add_hydrogen(text: str) -> str:
            row = (
                "ATOM 17 H H . ALA A 1 1 ? 0.0 2.5 0.0 1.00 20.0 "
                "10 ALA X H 1\n"
            )
            return text.replace("HETATM 16 ZN", row + "HETATM 16 ZN")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(
                root,
                dna_y=(3.0, 7.0),
                source_transform=add_hydrogen,
            )
            heavy_only = analyze_protein_dna_contacts(view)
            with_hydrogen = analyze_protein_dna_contacts(
                view,
                parameters=ProteinDNAGeometryParameters(
                    include_hydrogens=True,
                ),
            )
        self.assertFalse(
            any(item.protein_element == "H" for item in heavy_only.contact_pairs)
        )
        self.assertTrue(
            any(item.protein_element == "H" for item in with_hydrogen.contact_pairs)
        )
        self.assertGreater(
            with_hydrogen.result.contact_pair_count,
            heavy_only.result.contact_pair_count,
        )

    def test_basic_sidechain_to_phosphate_screen_is_conservative(self) -> None:
        def lysine_and_phosphate_oxygen(text: str) -> str:
            text = text.replace("1 'polypeptide(L)' AC", "1 'polypeptide(L)' KC")
            text = text.replace(" ALA A 1 1 ", " LYS A 1 1 ")
            text = text.replace(" 10 ALA X ", " 10 LYS X ")
            text = text.replace(
                (
                    "ATOM 5 C CB A LYS A 1 1 ? 1.0 1.0 0.0 0.60 "
                    "20.0 10 LYS X CB 1"
                ),
                (
                    "ATOM 5 N NZ A LYS A 1 1 ? 1.0 1.0 0.0 0.60 "
                    "20.0 10 LYS X NZ 1"
                ),
            )
            text = text.replace(
                (
                    "ATOM 6 C CB B LYS A 1 1 ? 1.1 1.1 0.0 0.40 "
                    "20.0 10 LYS X CB 1"
                ),
                (
                    "ATOM 6 N NZ B LYS A 1 1 ? 1.1 1.1 0.0 0.40 "
                    "20.0 10 LYS X NZ 1"
                ),
            )
            row = (
                "ATOM 17 O OP1 . DA C 2 1 ? 1.0 3.0 0.0 1.00 20.0 "
                "1 DA C OP1 1\n"
            )
            return text.replace("HETATM 16 ZN", row + "HETATM 16 ZN")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(
                root,
                dna_y=(3.0, 7.0),
                source_transform=lysine_and_phosphate_oxygen,
                reference_sequence="MMKCVV",
                expected_amino_acid="K",
            )
            bundle = analyze_protein_dna_contacts(view)
        screened = [
            item for item in bundle.contact_pairs if item.salt_bridge_compatible
        ]
        self.assertTrue(screened)
        self.assertTrue(all(item.protein_residue_name == "LYS" for item in screened))
        self.assertTrue(all(item.protein_atom_name == "NZ" for item in screened))
        self.assertTrue(all(item.dna_atom_name == "OP1" for item in screened))
        self.assertTrue(
            all(item.dna_region is DNAAtomRegion.PHOSPHATE for item in screened)
        )

    def test_grid_candidate_search_has_no_false_negatives(self) -> None:
        rng = random.Random(20261102)
        dna_atoms = tuple(
            _PDBAtom(
                serial=index,
                atom_name="P",
                residue_name="DA",
                chain_id="D",
                residue_number=index,
                insertion_code=None,
                x=rng.uniform(-30, 30),
                y=rng.uniform(-30, 30),
                z=rng.uniform(-30, 30),
                occupancy=1.0,
                element="P",
                assembly_component_id="dna",
                polymer_type=PolymerType.DNA,
            )
            for index in range(1, 301)
        )
        cutoff = 8.0
        grid = _build_grid(dna_atoms, cutoff)
        for index in range(1, 51):
            protein_atom = _PDBAtom(
                serial=1000 + index,
                atom_name="CA",
                residue_name="ALA",
                chain_id="A",
                residue_number=index,
                insertion_code=None,
                x=rng.uniform(-30, 30),
                y=rng.uniform(-30, 30),
                z=rng.uniform(-30, 30),
                occupancy=1.0,
                element="C",
                assembly_component_id="protein",
                polymer_type=PolymerType.PROTEIN,
            )
            expected = {
                atom.serial
                for atom in dna_atoms
                if _distance(protein_atom, atom) <= cutoff
            }
            candidates = {
                atom.serial
                for atom in _nearby_atoms(protein_atom, grid, cutoff)
                if _distance(protein_atom, atom) <= cutoff
            }
            self.assertEqual(candidates, expected)

    def test_source_view_cautions_are_propagated(self) -> None:
        def remove_sidechain(text: str) -> str:
            return "\n".join(
                line
                for line in text.splitlines()
                if not line.startswith(("ATOM 5 ", "ATOM 6 "))
            ) + "\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(
                root,
                dna_y=(3.0, 7.0),
                source_transform=remove_sidechain,
            )
            bundle = analyze_protein_dna_contacts(view)
        self.assertEqual(bundle.result.summary()["status"], "review_required")
        self.assertTrue(
            any(
                issue.code == "source_view_review_required"
                for issue in bundle.result.issues
            )
        )

    def test_view_without_declared_dna_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, include_dna=False)
            with self.assertRaisesRegex(
                ProteinDNAGeometryError,
                "nucleic_acid_component_ids",
            ):
                analyze_protein_dna_contacts(view)

    def test_cli_writes_geometry_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            view = self._prepared_view(root, dna_y=(3.0, 7.0))
            output = root / "geometry"
            status = main(
                [
                    "dna",
                    "contacts",
                    "--view",
                    str(view),
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(status, 0)
            self.assertTrue((output / "protein_dna_geometry_manifest.json").is_file())
            self.assertTrue((output / "contact_pairs.csv").is_file())

    def test_invalid_cutoff_order_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "cannot exceed"):
            ProteinDNAGeometryParameters(
                direct_contact_cutoff_angstrom=9.0,
                nearby_cutoff_angstrom=8.0,
            )


if __name__ == "__main__":
    unittest.main()
