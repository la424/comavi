from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.cli import main
from comavi.structures import (
    inspect_mmcif,
    map_structure_references,
    realize_biological_assembly,
    write_assembly_realization,
    write_reference_mapping,
    write_structure_inspection,
)

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class StructurePr06CliTests(unittest.TestCase):
    def _inputs(self, root: Path) -> tuple[Path, Path, Path, Path]:
        inspected = inspect_mmcif(FIXTURE)
        inspection = root / "inspection"
        write_structure_inspection(inspected, inspection)

        assembly_bundle = realize_biological_assembly(FIXTURE, inspection)
        assembly = root / "assembly"
        write_assembly_realization(assembly_bundle, assembly)

        source_a = next(
            item.component
            for item in inspected.components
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
                    "notes": "",
                }
            )
        mapped = map_structure_references(
            inspection,
            reference_fasta=fasta,
            assignments_csv=assignments,
        )
        mapping = root / "mapping"
        write_reference_mapping(mapped, mapping)

        by_asym = {
            item.source_asym_id: item for item in assembly_bundle.components
        }
        spec = root / "view.json"
        spec.write_text(
            json.dumps(
                {
                    "name": "cli_dna_view",
                    "included_component_ids": [
                        by_asym["A"].assembly_component_id,
                        by_asym["C"].assembly_component_id,
                        by_asym["D"].assembly_component_id,
                    ],
                    "supported_axes": [
                        "contact_geometry",
                        "protein_dna_binding",
                    ],
                    "target_component_id": by_asym["A"].assembly_component_id,
                    "partner_groups": [],
                    "nucleic_acid_component_ids": [
                        by_asym["C"].assembly_component_id,
                        by_asym["D"].assembly_component_id,
                    ],
                    "retained_nonpolymer_ids": [],
                    "required_reference_residues": [
                        {
                            "assembly_component_id": (
                                by_asym["A"].assembly_component_id
                            ),
                            "protein_accession": "P12345",
                            "reference_position": 3,
                            "expected_amino_acid": "A",
                        }
                    ],
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        return inspection, assembly, mapping, spec

    def test_structure_assemble_cli_writes_verified_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspected = inspect_mmcif(FIXTURE)
            inspection = root / "inspection"
            write_structure_inspection(inspected, inspection)
            output = root / "assembly"
            status = main(
                [
                    "structure",
                    "assemble",
                    str(FIXTURE),
                    "--inspection",
                    str(inspection),
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(status, 0)
            self.assertTrue(
                (output / "assembly_realization_manifest.json").is_file()
            )

    def test_prepare_view_cli_emits_pdb_only_after_gates_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection, assembly, mapping, spec = self._inputs(root)
            output = root / "view"
            status = main(
                [
                    "structure",
                    "prepare-view",
                    str(FIXTURE),
                    "--inspection",
                    str(inspection),
                    "--assembly",
                    str(assembly),
                    "--mapping",
                    str(mapping),
                    "--spec",
                    str(spec),
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(status, 0)
            self.assertTrue((output / "prepared_view.pdb").is_file())
            self.assertTrue((output / "analysis_view_manifest.json").is_file())


if __name__ == "__main__":
    unittest.main()
