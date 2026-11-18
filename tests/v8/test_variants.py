from __future__ import annotations

import unittest

from comavi.domain import (
    ConsequenceType,
    DomainValidationError,
    GenomeBuild,
    GenomicAllele,
    GenomicVariantKind,
    ProteinConsequence,
    ProteinSubstitution,
    SequenceAccession,
    TranscriptConsequence,
)


class VariantModelTests(unittest.TestCase):
    def test_genomic_allele_is_normalized_and_stable(self) -> None:
        first = GenomicAllele(GenomeBuild.GRCH38, "7", 5529173, "c", "a")
        second = GenomicAllele(GenomeBuild.GRCH38, "chr7", 5529173, "C", "A")
        self.assertEqual(first, second)
        self.assertEqual(first.chromosome, "chr7")
        self.assertEqual(first.kind, GenomicVariantKind.SNV)
        self.assertEqual(first.allele_id, second.allele_id)
        self.assertEqual(first.canonical_key, "GRCh38:chr7:5529173:C:A")


    def test_enum_values_can_be_loaded_from_serialized_strings(self) -> None:
        allele = GenomicAllele("GRCh38", "7", 5529173, "C", "A")
        self.assertEqual(allele.genome_build, GenomeBuild.GRCH38)

    def test_indel_kind_uses_vcf_anchored_alleles(self) -> None:
        deletion = GenomicAllele(GenomeBuild.GRCH38, "chr1", 10, "AT", "A")
        insertion = GenomicAllele(GenomeBuild.GRCH38, "chr1", 10, "A", "AT")
        self.assertEqual(deletion.kind, GenomicVariantKind.DELETION)
        self.assertEqual(insertion.kind, GenomicVariantKind.INSERTION)

    def test_symbolic_or_empty_alleles_are_rejected(self) -> None:
        with self.assertRaises(DomainValidationError):
            GenomicAllele(GenomeBuild.GRCH38, "1", 10, "A", "<DEL>")
        with self.assertRaises(DomainValidationError):
            GenomicAllele(GenomeBuild.GRCH38, "1", 10, "N", "A")
        with self.assertRaises(DomainValidationError):
            GenomicAllele(GenomeBuild.GRCH38, "1", 10, "A", "A")

    def test_accession_parses_and_checks_version(self) -> None:
        accession = SequenceAccession("NM_001101.5")
        self.assertEqual(accession.accession, "NM_001101")
        self.assertEqual(accession.version, 5)
        self.assertEqual(accession.display, "NM_001101.5")
        with self.assertRaises(DomainValidationError):
            SequenceAccession("NM_001101.5", version=4)

    def test_transcript_and_protein_consequences_remain_linked(self) -> None:
        allele = GenomicAllele(GenomeBuild.GRCH38, "7", 5529173, "C", "A")
        transcript = TranscriptConsequence(
            allele_id=allele.allele_id,
            gene="actb",
            transcript=SequenceAccession("NM_001101.5"),
            consequence_type=ConsequenceType.MISSENSE,
            hgvsc="c.351G>T",
        )
        protein = ProteinConsequence(
            transcript_consequence_id=transcript.consequence_id,
            gene="ACTB",
            protein=SequenceAccession("NP_001092.1"),
            consequence_type=ConsequenceType.MISSENSE,
            hgvsp="p.Glu117Asp",
            reference_amino_acid="E",
            protein_position=117,
            alternate_amino_acid="D",
        )
        self.assertTrue(protein.is_structurally_scorable_missense)
        self.assertEqual(protein.gene, "ACTB")

    def test_missense_requires_complete_residue_identity(self) -> None:
        with self.assertRaises(DomainValidationError):
            ProteinConsequence(
                transcript_consequence_id="tc_example",
                gene="ACTB",
                protein=SequenceAccession("NP_001092.1"),
                consequence_type=ConsequenceType.MISSENSE,
                hgvsp="p.Glu117Asp",
            )

    def test_protein_only_substitution_is_supported_without_genomic_guess(self) -> None:
        variant = ProteinSubstitution(
            gene="actb",
            protein_accession=SequenceAccession("P60709", version=1),
            reference_amino_acid="E",
            protein_position=117,
            alternate_amino_acid="D",
        )
        self.assertEqual(variant.gene, "ACTB")
        self.assertEqual(variant.hgvsp_short, "p.E117D")
        self.assertTrue(variant.variant_id.startswith("pv_"))


if __name__ == "__main__":
    unittest.main()
