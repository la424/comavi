from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

from comavi.cli import main
from comavi.structures import inspect_mmcif, write_structure_inspection

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class ReferenceMappingCliTests(unittest.TestCase):
    def test_structure_map_cli(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inspection_bundle = inspect_mmcif(FIXTURE)
            inspection = root / "inspection"
            write_structure_inspection(inspection_bundle, inspection)
            protein = next(
                item
                for item in inspection_bundle.components
                if item.component.polymer_type.value == "protein"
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
                    ],
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "component_id": protein.component.component_id,
                        "reference_id": "protein_ref",
                        "accession": "P12345",
                        "gene": "GENE1",
                    }
                )
            output = root / "mapping"
            result = main(
                [
                    "structure",
                    "map",
                    str(inspection),
                    "--fasta",
                    str(fasta),
                    "--assignments",
                    str(assignments),
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(result, 0)
            summary = json.loads(
                (output / "mapping_summary.json").read_text(encoding="utf-8")
            )
            self.assertEqual(summary["mapping_status"], "complete")
            self.assertEqual(summary["component_mapping_count"], 1)


if __name__ == "__main__":
    unittest.main()
