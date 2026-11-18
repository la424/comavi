"""Input-layer records for traceable variant normalization.

The input layer deliberately separates source-row provenance from normalized
scientific identities. It never reconstructs a genomic allele from a protein
substitution and never treats an empty value as a negative result.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import Enum

from ..domain import (
    GenomicAllele,
    GenomeBuild,
    ProteinConsequence,
    ProteinSubstitution,
    TranscriptConsequence,
)
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    validate_sha256,
)

_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")


class InputFormat(str, Enum):
    """Supported variant-source formats."""

    AUTO = "auto"
    LEGACY_PROTEIN_CSV = "legacy_protein_csv"
    GENOMIC_CSV = "genomic_csv"
    VCF = "vcf"


class IssueSeverity(str, Enum):
    """Severity of an input-normalization observation."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


@dataclass(frozen=True, slots=True)
class InputIssue(JsonRecordMixin):
    """A machine-readable error, warning, or informational observation."""

    severity: IssueSeverity
    code: str
    message: str
    source_name: str
    line_number: int | None = None
    field_name: str | None = None
    record_label: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, IssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "input issue code must begin with a lowercase letter and contain "
                "only lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        source_name = require_nonempty(self.source_name, "source_name")
        if self.line_number is not None and self.line_number <= 0:
            raise DomainValidationError("line_number must be positive")
        field_name = self.field_name.strip() if self.field_name else None
        record_label = self.record_label.strip() if self.record_label else None
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "field_name", field_name)
        object.__setattr__(self, "record_label", record_label)


@dataclass(frozen=True, slots=True)
class VariantSourceLink(JsonRecordMixin):
    """Link one source record to one or more normalized identities."""

    source_name: str
    line_number: int
    source_record_id: str | None = None
    source_subrecord_index: int | None = None
    variant_id: str | None = None
    allele_id: str | None = None
    transcript_consequence_id: str | None = None
    protein_consequence_id: str | None = None
    normalization_actions: tuple[str, ...] = ()
    metadata: tuple[tuple[str, str], ...] = ()

    def __post_init__(self) -> None:
        source_name = require_nonempty(self.source_name, "source_name")
        if self.line_number <= 0:
            raise DomainValidationError("line_number must be positive")
        if self.source_subrecord_index is not None and self.source_subrecord_index <= 0:
            raise DomainValidationError("source_subrecord_index must be positive")
        identities = (
            self.variant_id,
            self.allele_id,
            self.transcript_consequence_id,
            self.protein_consequence_id,
        )
        if not any(value and value.strip() for value in identities):
            raise DomainValidationError(
                "VariantSourceLink requires at least one normalized identity"
            )
        for field_name in (
            "source_record_id",
            "variant_id",
            "allele_id",
            "transcript_consequence_id",
            "protein_consequence_id",
        ):
            value = getattr(self, field_name)
            if value is not None:
                object.__setattr__(
                    self,
                    field_name,
                    require_nonempty(value, field_name),
                )
        actions = tuple(
            require_nonempty(action, "normalization_action")
            for action in self.normalization_actions
        )
        metadata: list[tuple[str, str]] = []
        seen_keys: set[str] = set()
        for key, value in self.metadata:
            clean_key = require_nonempty(key, "metadata key")
            clean_value = value.strip()
            if clean_key in seen_keys:
                raise DomainValidationError(
                    f"duplicate VariantSourceLink metadata key: {clean_key}"
                )
            seen_keys.add(clean_key)
            metadata.append((clean_key, clean_value))
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "normalization_actions", actions)
        object.__setattr__(self, "metadata", tuple(metadata))


@dataclass(frozen=True, slots=True)
class VariantInputBundle(JsonRecordMixin):
    """Normalized identities, source links, and issues from one input file."""

    source_name: str
    source_sha256: str
    source_format: InputFormat
    genome_build: GenomeBuild | None = None
    protein_substitutions: tuple[ProteinSubstitution, ...] = ()
    genomic_alleles: tuple[GenomicAllele, ...] = ()
    transcript_consequences: tuple[TranscriptConsequence, ...] = ()
    protein_consequences: tuple[ProteinConsequence, ...] = ()
    source_links: tuple[VariantSourceLink, ...] = ()
    issues: tuple[InputIssue, ...] = ()
    metadata: tuple[tuple[str, str], ...] = ()

    def __post_init__(self) -> None:
        source_name = require_nonempty(self.source_name, "source_name")
        source_sha256 = validate_sha256(self.source_sha256, "source_sha256")
        source_format = coerce_enum(self.source_format, InputFormat, "source_format")
        if source_format is InputFormat.AUTO:
            raise DomainValidationError(
                "VariantInputBundle source_format must be resolved, not 'auto'"
            )
        genome_build = self.genome_build
        if genome_build is not None:
            genome_build = coerce_enum(genome_build, GenomeBuild, "genome_build")

        protein_ids = _unique_ids(
            self.protein_substitutions, "variant_id", "protein substitution"
        )
        allele_ids = _unique_ids(self.genomic_alleles, "allele_id", "genomic allele")
        transcript_ids = _unique_ids(
            self.transcript_consequences,
            "consequence_id",
            "transcript consequence",
        )
        protein_consequence_ids = _unique_ids(
            self.protein_consequences,
            "protein_consequence_id",
            "protein consequence",
        )

        for allele in self.genomic_alleles:
            if genome_build is not None and allele.genome_build is not genome_build:
                raise DomainValidationError(
                    "all genomic alleles in a bundle must match bundle genome_build"
                )
        for consequence in self.transcript_consequences:
            if consequence.allele_id not in allele_ids:
                raise DomainValidationError(
                    "transcript consequence references an allele absent from the bundle"
                )
        for consequence in self.protein_consequences:
            if consequence.transcript_consequence_id not in transcript_ids:
                raise DomainValidationError(
                    "protein consequence references a transcript consequence absent "
                    "from the bundle"
                )
        for link in self.source_links:
            _validate_link_identity(link.variant_id, protein_ids, "variant_id")
            _validate_link_identity(link.allele_id, allele_ids, "allele_id")
            _validate_link_identity(
                link.transcript_consequence_id,
                transcript_ids,
                "transcript_consequence_id",
            )
            _validate_link_identity(
                link.protein_consequence_id,
                protein_consequence_ids,
                "protein_consequence_id",
            )

        metadata = _validate_metadata(self.metadata)
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", source_sha256)
        object.__setattr__(self, "source_format", source_format)
        object.__setattr__(self, "genome_build", genome_build)
        object.__setattr__(self, "metadata", metadata)

    @property
    def error_count(self) -> int:
        return sum(issue.severity is IssueSeverity.ERROR for issue in self.issues)

    @property
    def warning_count(self) -> int:
        return sum(issue.severity is IssueSeverity.WARNING for issue in self.issues)

    @property
    def info_count(self) -> int:
        return sum(issue.severity is IssueSeverity.INFO for issue in self.issues)

    @property
    def has_errors(self) -> bool:
        return self.error_count > 0

    def summary(self) -> dict[str, object]:
        """Return a stable summary suitable for CLI and manifest output."""

        return {
            "source_name": self.source_name,
            "source_sha256": self.source_sha256,
            "source_format": self.source_format.value,
            "genome_build": self.genome_build.value if self.genome_build else None,
            "protein_substitution_count": len(self.protein_substitutions),
            "genomic_allele_count": len(self.genomic_alleles),
            "transcript_consequence_count": len(self.transcript_consequences),
            "protein_consequence_count": len(self.protein_consequences),
            "source_link_count": len(self.source_links),
            "error_count": self.error_count,
            "warning_count": self.warning_count,
            "info_count": self.info_count,
        }


def _unique_ids(records: tuple[object, ...], field_name: str, label: str) -> set[str]:
    values: set[str] = set()
    for record in records:
        value = getattr(record, field_name)
        if value in values:
            raise DomainValidationError(f"duplicate {label} identity: {value}")
        values.add(value)
    return values


def _validate_link_identity(
    value: str | None,
    known_values: set[str],
    field_name: str,
) -> None:
    if value is not None and value not in known_values:
        raise DomainValidationError(
            f"source link {field_name} references an identity absent from the bundle"
        )


def _validate_metadata(
    metadata: tuple[tuple[str, str], ...],
) -> tuple[tuple[str, str], ...]:
    cleaned: list[tuple[str, str]] = []
    seen: set[str] = set()
    for key, value in metadata:
        clean_key = require_nonempty(key, "metadata key")
        if clean_key in seen:
            raise DomainValidationError(f"duplicate bundle metadata key: {clean_key}")
        seen.add(clean_key)
        cleaned.append((clean_key, value.strip()))
    return tuple(cleaned)
