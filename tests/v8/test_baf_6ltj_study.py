from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from studies.baf_chd.prepare_6ltj import (
    BAF6LTJPreparationError,
    _build_view_specifications,
    _match_source_hash,
)

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "studies" / "baf_chd" / "structures" / "6LTJ.lock.json"
PILOT = ROOT / "studies" / "baf_chd" / "variants" / "6ltj_pilot.csv"
COMPLEX_EXPECTED = (
    ROOT
    / "validation"
    / "foldx"
    / "dna"
    / "6ltj_complexwithdna_v1"
    / "expected_result.json"
)


class BAF6LTJStudyTests(unittest.TestCase):
    def _fake_assembly(self):
        return {
            asym: SimpleNamespace(
                source_asym_id=asym,
                assembly_component_id=f"assembly_{asym}",
            )
            for asym in "ABCDEFGHIJKLMNOPQRST"
        }

    def test_view_blueprints_are_explicit_and_cover_pilot_sites(self) -> None:
        specs = _build_view_specifications(self._fake_assembly())
        self.assertEqual(
            set(specs),
            {
                "cbaf_arp_smarca4",
                "cbaf_arp_actl6a",
                "cbaf_arp_actb",
                "cbaf_atpase_nucleosome_smarca4",
            },
        )
        dna = specs["cbaf_atpase_nucleosome_smarca4"]
        self.assertEqual(
            dna["nucleic_acid_component_ids"],
            ["assembly_S", "assembly_T"],
        )
        self.assertIn("contact_geometry", dna["supported_axes"])
        self.assertIn("protein_dna_binding", dna["supported_axes"])
        for spec in specs.values():
            self.assertNotIn("all", spec["partner_groups"])
            for group in spec["partner_groups"]:
                self.assertEqual(len(group["member_component_ids"]), 2)

        declared_sites = {
            (
                spec["name"],
                item["protein_accession"],
                item["reference_position"],
                item["expected_amino_acid"],
            )
            for spec in specs.values()
            for item in spec["required_reference_residues"]
        }
        with PILOT.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 8)
        pilot_sites = {
            (
                row["primary_view"],
                row["protein_accession"],
                int(row["protein_position"]),
                row["reference_amino_acid"],
            )
            for row in rows
        }
        self.assertEqual(pilot_sites, declared_sites)

    def test_lock_pins_both_archive_forms_and_expected_goldens(self) -> None:
        lock = json.loads(LOCK.read_text(encoding="utf-8"))
        sources = lock["coordinate_sources"]
        self.assertEqual({item["compression"] for item in sources}, {"gzip", "none"})
        self.assertTrue(all(len(item["sha256"]) == 64 for item in sources))
        self.assertEqual(lock["expected_inspection"]["component_count"], 21)
        self.assertEqual(lock["expected_geometry"]["contact_pair_count"], 10)
        self.assertEqual(set(lock["expected_views"]), {
            "cbaf_arp_smarca4",
            "cbaf_arp_actl6a",
            "cbaf_arp_actb",
            "cbaf_atpase_nucleosome_smarca4",
        })

    def test_unpinned_source_hash_is_rejected(self) -> None:
        lock = json.loads(LOCK.read_text(encoding="utf-8"))
        with self.assertRaises(BAF6LTJPreparationError):
            _match_source_hash(lock, "0" * 64)

    def test_missing_required_asym_id_is_blocked(self) -> None:
        assembly = self._fake_assembly()
        del assembly["S"]
        with self.assertRaises(BAF6LTJPreparationError):
            _build_view_specifications(assembly)

    def test_complexwithdna_golden_is_explicitly_review_required(self) -> None:
        expected = json.loads(COMPLEX_EXPECTED.read_text(encoding="utf-8"))
        self.assertEqual(expected["status"], "review_required")
        self.assertTrue(expected["automatic_explicit_equivalent"] )
        self.assertEqual(expected["protein_chain_group"], "ABCDEFGHI")
        self.assertEqual(expected["dna_chain_group"], "JK")
        self.assertGreater(expected["prepared_interaction_energy"], 0)
        self.assertLess(expected["repaired_interaction_energy"], 0)
        self.assertIn(
            "assembly_level_energy_not_target_specific",
            expected["required_issue_codes"],
        )


if __name__ == "__main__":
    unittest.main()
