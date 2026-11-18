from __future__ import annotations

import unittest

from comavi.domain import GenomicAllele, GenomeBuild, ProteinSubstitution
from comavi.domain.common import DomainValidationError
from comavi.inputs import (
    InputFormat,
    InputIssue,
    IssueSeverity,
    VariantInputBundle,
    VariantSourceLink,
)


class InputModelTests(unittest.TestCase):
    def test_bundle_counts_and_source_links(self) -> None:
        protein = ProteinSubstitution("ACTB", "E", 117, "D")
        issue = InputIssue(
            severity=IssueSeverity.WARNING,
            code="review_needed",
            message="review this record",
            source_name="variants.csv",
            line_number=2,
        )
        link = VariantSourceLink(
            source_name="variants.csv",
            line_number=2,
            variant_id=protein.variant_id,
        )
        bundle = VariantInputBundle(
            source_name="variants.csv",
            source_sha256="a" * 64,
            source_format=InputFormat.LEGACY_PROTEIN_CSV,
            protein_substitutions=(protein,),
            source_links=(link,),
            issues=(issue,),
        )
        self.assertFalse(bundle.has_errors)
        self.assertEqual(bundle.warning_count, 1)
        self.assertEqual(bundle.summary()["protein_substitution_count"], 1)

    def test_bundle_rejects_link_to_missing_identity(self) -> None:
        link = VariantSourceLink(
            source_name="variants.csv",
            line_number=2,
            variant_id="pv_missing",
        )
        with self.assertRaisesRegex(DomainValidationError, "absent from the bundle"):
            VariantInputBundle(
                source_name="variants.csv",
                source_sha256="b" * 64,
                source_format=InputFormat.LEGACY_PROTEIN_CSV,
                source_links=(link,),
            )

    def test_bundle_rejects_mixed_genome_build(self) -> None:
        allele = GenomicAllele(GenomeBuild.GRCH37, "1", 100, "A", "G")
        with self.assertRaisesRegex(DomainValidationError, "match bundle genome_build"):
            VariantInputBundle(
                source_name="variants.csv",
                source_sha256="c" * 64,
                source_format=InputFormat.GENOMIC_CSV,
                genome_build=GenomeBuild.GRCH38,
                genomic_alleles=(allele,),
            )


    def test_bundle_serialization_does_not_expose_validation_caches(self) -> None:
        protein = ProteinSubstitution("ACTB", "E", 117, "D")
        bundle = VariantInputBundle(
            source_name="variants.csv",
            source_sha256="d" * 64,
            source_format=InputFormat.LEGACY_PROTEIN_CSV,
            protein_substitutions=(protein,),
            source_links=(
                VariantSourceLink(
                    source_name="variants.csv",
                    line_number=2,
                    variant_id=protein.variant_id,
                ),
            ),
        )
        record = bundle.to_record()
        self.assertNotIn("_protein_ids", record)
        self.assertNotIn("_allele_ids", record)

    def test_source_link_requires_identity(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "at least one"):
            VariantSourceLink(source_name="x.csv", line_number=2)

    def test_issue_code_is_machine_safe(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "input issue code"):
            InputIssue(
                severity=IssueSeverity.ERROR,
                code="Bad Code",
                message="bad",
                source_name="x.csv",
            )


if __name__ == "__main__":
    unittest.main()
