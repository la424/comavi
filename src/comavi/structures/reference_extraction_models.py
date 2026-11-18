"""Reference-segment records extracted from authoritative mmCIF metadata."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from ..domain import SequenceAccession
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from .mapping_models import ComponentReferenceAssignment
from .models import StructureIssueSeverity

_ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWYUBZOJX")
_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")


@dataclass(frozen=True, slots=True)
class ExtractedReferenceSegment(JsonRecordMixin):
    """One accession-specific sequence interval declared by an mmCIF source."""

    component_id: str
    source_asym_id: str
    author_chain_ids: tuple[str, ...]
    struct_ref_id: str
    db_name: str
    accession: SequenceAccession
    record_id: str
    sequence: str
    coordinate_start: int
    coordinate_end: int
    description: str | None = None
    gene: str | None = None
    segment_id: str = field(init=False)

    def __post_init__(self) -> None:
        component_id = require_nonempty(self.component_id, "component_id")
        asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        author_ids = tuple(
            require_nonempty(item, "author_chain_id")
            for item in self.author_chain_ids
        )
        ref_id = require_nonempty(self.struct_ref_id, "struct_ref_id")
        db_name = require_nonempty(self.db_name, "db_name").upper()
        record_id = require_nonempty(self.record_id, "record_id")
        sequence = "".join(self.sequence.split()).upper()
        if not sequence:
            raise DomainValidationError("reference segment sequence must not be empty")
        invalid = sorted(set(sequence) - _ALLOWED_AA)
        if invalid:
            raise DomainValidationError(
                "reference segment contains unsupported amino-acid codes: "
                + ", ".join(invalid)
            )
        if self.coordinate_start <= 0 or self.coordinate_end < self.coordinate_start:
            raise DomainValidationError("reference segment coordinates are invalid")
        expected_end = self.coordinate_start + len(sequence) - 1
        if self.coordinate_end != expected_end:
            raise DomainValidationError(
                "reference segment coordinate span does not match sequence length"
            )
        description = self.description.strip() if self.description else None
        gene = self.gene.upper().strip() if self.gene else None
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "source_asym_id", asym_id)
        object.__setattr__(self, "author_chain_ids", author_ids)
        object.__setattr__(self, "struct_ref_id", ref_id)
        object.__setattr__(self, "db_name", db_name)
        object.__setattr__(self, "record_id", record_id)
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "description", description)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(
            self,
            "segment_id",
            stable_identifier(
                "refseg",
                component_id,
                asym_id,
                ref_id,
                db_name,
                self.accession.display,
                self.coordinate_start,
                self.coordinate_end,
                sequence,
            ),
        )


@dataclass(frozen=True, slots=True)
class ReferenceExtractionIssue(JsonRecordMixin):
    """One machine-readable observation from mmCIF reference extraction."""

    severity: StructureIssueSeverity
    code: str
    message: str
    component_id: str | None = None
    struct_ref_id: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "reference-extraction issue code must use lowercase snake_case"
            )
        message = require_nonempty(self.message, "message")
        component = (
            require_nonempty(self.component_id, "component_id")
            if self.component_id is not None
            else None
        )
        ref_id = (
            require_nonempty(self.struct_ref_id, "struct_ref_id")
            if self.struct_ref_id is not None
            else None
        )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "component_id", component)
        object.__setattr__(self, "struct_ref_id", ref_id)


@dataclass(frozen=True, slots=True)
class ReferenceExtractionBundle(JsonRecordMixin):
    """Reviewable mmCIF-derived reference segments and mapping assignments."""

    structure_id: str
    source_name: str
    source_sha256: str
    source_inspection_name: str
    source_inspection_manifest_sha256: str
    selected_component_ids: tuple[str, ...]
    segments: tuple[ExtractedReferenceSegment, ...]
    assignments: tuple[ComponentReferenceAssignment, ...]
    issues: tuple[ReferenceExtractionIssue, ...]
    parser_name: str
    parser_version: str

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        source_name = require_nonempty(self.source_name, "source_name")
        source_sha = validate_sha256(self.source_sha256, "source_sha256")
        inspection_name = require_nonempty(
            self.source_inspection_name, "source_inspection_name"
        )
        inspection_sha = validate_sha256(
            self.source_inspection_manifest_sha256,
            "source_inspection_manifest_sha256",
        )
        selected = tuple(
            require_nonempty(item, "selected_component_id")
            for item in self.selected_component_ids
        )
        if len(set(selected)) != len(selected):
            raise DomainValidationError("selected_component_ids must be unique")
        segment_components = [item.component_id for item in self.segments]
        assignment_components = [item.component_id for item in self.assignments]
        if len(set(segment_components)) != len(segment_components):
            raise DomainValidationError(
                "reference extraction may emit at most one segment per component"
            )
        if len(set(assignment_components)) != len(assignment_components):
            raise DomainValidationError(
                "reference extraction may emit at most one assignment per component"
            )
        if set(segment_components) != set(assignment_components):
            raise DomainValidationError(
                "reference segments and assignments must cover the same components"
            )
        parser_name = require_nonempty(self.parser_name, "parser_name")
        parser_version = require_nonempty(self.parser_version, "parser_version")
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", source_sha)
        object.__setattr__(self, "source_inspection_name", inspection_name)
        object.__setattr__(
            self, "source_inspection_manifest_sha256", inspection_sha
        )
        object.__setattr__(self, "selected_component_ids", selected)
        object.__setattr__(self, "parser_name", parser_name)
        object.__setattr__(self, "parser_version", parser_version)

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is StructureIssueSeverity.ERROR for item in self.issues
        )

    @property
    def has_warnings(self) -> bool:
        return any(
            item.severity is StructureIssueSeverity.WARNING for item in self.issues
        )

    def summary(self) -> dict[str, object]:
        if self.has_errors:
            status = "blocked"
        elif self.has_warnings:
            status = "review_required"
        else:
            status = "complete"
        return {
            "structure_id": self.structure_id,
            "source_name": self.source_name,
            "selected_component_count": len(self.selected_component_ids),
            "reference_segment_count": len(self.segments),
            "assignment_count": len(self.assignments),
            "error_count": sum(
                item.severity is StructureIssueSeverity.ERROR
                for item in self.issues
            ),
            "warning_count": sum(
                item.severity is StructureIssueSeverity.WARNING
                for item in self.issues
            ),
            "info_count": sum(
                item.severity is StructureIssueSeverity.INFO
                for item in self.issues
            ),
            "extraction_status": status,
        }
