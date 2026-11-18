"""Mutable accumulation helper used internally by input parsers."""

from __future__ import annotations

from dataclasses import dataclass, field

from ..domain import (
    GenomicAllele,
    GenomeBuild,
    ProteinConsequence,
    ProteinSubstitution,
    TranscriptConsequence,
)
from .models import (
    InputFormat,
    InputIssue,
    IssueSeverity,
    VariantInputBundle,
    VariantSourceLink,
)


@dataclass(slots=True)
class BundleBuilder:
    source_name: str
    source_sha256: str
    source_format: InputFormat
    genome_build: GenomeBuild | None = None
    metadata: dict[str, str] = field(default_factory=dict)
    protein_substitutions: dict[str, ProteinSubstitution] = field(default_factory=dict)
    genomic_alleles: dict[str, GenomicAllele] = field(default_factory=dict)
    transcript_consequences: dict[str, TranscriptConsequence] = field(
        default_factory=dict
    )
    protein_consequences: dict[str, ProteinConsequence] = field(default_factory=dict)
    source_links: list[VariantSourceLink] = field(default_factory=list)
    issues: list[InputIssue] = field(default_factory=list)

    def add_protein_substitution(self, record: ProteinSubstitution) -> bool:
        return _add_unique(self.protein_substitutions, record.variant_id, record)

    def add_genomic_allele(self, record: GenomicAllele) -> bool:
        return _add_unique(self.genomic_alleles, record.allele_id, record)

    def add_transcript_consequence(self, record: TranscriptConsequence) -> bool:
        return _add_unique(
            self.transcript_consequences,
            record.consequence_id,
            record,
        )

    def add_protein_consequence(self, record: ProteinConsequence) -> bool:
        return _add_unique(
            self.protein_consequences,
            record.protein_consequence_id,
            record,
        )

    def issue(
        self,
        severity: IssueSeverity,
        code: str,
        message: str,
        *,
        line_number: int | None = None,
        field_name: str | None = None,
        record_label: str | None = None,
    ) -> None:
        self.issues.append(
            InputIssue(
                severity=severity,
                code=code,
                message=message,
                source_name=self.source_name,
                line_number=line_number,
                field_name=field_name,
                record_label=record_label,
            )
        )

    def add_duplicate_info(
        self,
        identity_kind: str,
        identity: str,
        *,
        line_number: int,
        record_label: str | None = None,
    ) -> None:
        self.issue(
            IssueSeverity.INFO,
            "duplicate_normalized_identity",
            f"source record maps to an already observed {identity_kind}: {identity}",
            line_number=line_number,
            record_label=record_label,
        )

    def build(self) -> VariantInputBundle:
        return VariantInputBundle(
            source_name=self.source_name,
            source_sha256=self.source_sha256,
            source_format=self.source_format,
            genome_build=self.genome_build,
            protein_substitutions=tuple(self.protein_substitutions.values()),
            genomic_alleles=tuple(self.genomic_alleles.values()),
            transcript_consequences=tuple(self.transcript_consequences.values()),
            protein_consequences=tuple(self.protein_consequences.values()),
            source_links=tuple(self.source_links),
            issues=tuple(self.issues),
            metadata=tuple(sorted(self.metadata.items())),
        )


def _add_unique(mapping: dict[str, object], key: str, value: object) -> bool:
    if key in mapping:
        return False
    mapping[key] = value
    return True
