from __future__ import annotations

import hashlib
import unittest
from pathlib import Path

from comavi.dna.errors import FoldXDNAContactError
from comavi.dna.foldx_contact_models import (
    FoldXDNAContactCoordinateState,
    FoldXDNAContactSection,
)
from comavi.dna.foldx_contact_parser import (
    parse_foldx_dnacontact_file,
    parse_foldx_dnacontact_text,
)

FIXTURE = Path(__file__).parent / "fixtures" / "real_foldx51_dnacontact"


class FoldXDNAContactParserTests(unittest.TestCase):
    def test_real_prepared_output_preserves_independent_sets(self) -> None:
        parsed = parse_foldx_dnacontact_file(
            FIXTURE / "DC_prepared_view.fxout",
            coordinate_state=FoldXDNAContactCoordinateState.PREPARED,
        )
        self.assertEqual(parsed.structure_reference, "./prepared_view.pdb")
        self.assertEqual(
            [item.section for item in parsed.sections],
            list(FoldXDNAContactSection),
        )
        all_contacts = parsed.all_contacts
        self.assertEqual(len(all_contacts.dna_residues), 60)
        self.assertEqual(len(all_contacts.protein_residues), 99)
        self.assertNotEqual(
            len(all_contacts.dna_residues),
            len(all_contacts.protein_residues),
        )
        target = {
            item.token
            for item in all_contacts.protein_residues
            if item.chain_id == "I"
        }
        self.assertEqual(target, {"MI1040", "MI1105"})

    def test_real_repaired_output_parses_specific_sidechain_contacts(self) -> None:
        parsed = parse_foldx_dnacontact_file(
            FIXTURE / "DC_repaired_view.fxout",
            coordinate_state=FoldXDNAContactCoordinateState.REPAIRED,
        )
        all_contacts = parsed.all_contacts
        self.assertEqual(len(all_contacts.dna_residues), 63)
        self.assertEqual(len(all_contacts.protein_residues), 104)
        target = {
            item.token
            for item in all_contacts.protein_residues
            if item.chain_id == "I"
        }
        self.assertEqual(target, {"KI502", "RI842", "MI1105"})
        specific = parsed.sections[2]
        self.assertEqual(
            [item.token for item in specific.dna_residues],
            ["gJ53", "tK53", "gK115"],
        )
        self.assertEqual(
            [item.token for item in specific.protein_residues],
            ["RA80", "RE83", "RG42"],
        )

    def test_missing_section_is_rejected(self) -> None:
        text = (FIXTURE / "DC_prepared_view.fxout").read_text(encoding="utf-8")
        shortened = text.split(
            "Non Specific Contacts between DNA Strand and Protein SideChains"
        )[0]
        with self.assertRaisesRegex(FoldXDNAContactError, "ended before section"):
            parse_foldx_dnacontact_text(
                shortened,
                coordinate_state="prepared",
                source_file_name="DC.fxout",
                source_sha256=hashlib.sha256(shortened.encode()).hexdigest(),
            )

    def test_duplicate_token_is_rejected(self) -> None:
        text = (FIXTURE / "DC_prepared_view.fxout").read_text(encoding="utf-8")
        altered = text.replace("DNA\tJK\taJ23", "DNA\tJK\taJ23\taJ23", 1)
        with self.assertRaisesRegex(FoldXDNAContactError, "duplicate residue"):
            parse_foldx_dnacontact_text(
                altered,
                coordinate_state="prepared",
                source_file_name="DC.fxout",
                source_sha256=hashlib.sha256(altered.encode()).hexdigest(),
            )

    def test_unexpected_trailing_content_is_rejected(self) -> None:
        text = (FIXTURE / "DC_prepared_view.fxout").read_text(encoding="utf-8")
        altered = text + "unexpected\n"
        with self.assertRaisesRegex(FoldXDNAContactError, "unexpected content"):
            parse_foldx_dnacontact_text(
                altered,
                coordinate_state="prepared",
                source_file_name="DC.fxout",
                source_sha256=hashlib.sha256(altered.encode()).hexdigest(),
            )


if __name__ == "__main__":
    unittest.main()
