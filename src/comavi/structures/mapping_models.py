"""Reference-sequence and residue-mapping records for structure components."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field

from ..domain import (
    MappingMethod,
    MappingStatus,
    PolymerType,
    ResidueAddress,
    SequenceAccession,
)
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from ..domain.enums import SequenceMappingStatus
from .models import StructureIssueSeverity

_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_ALLOWED_REFERENCE_AA = _CANONICAL_AA | frozenset("UBZOJX")
_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")


@dataclass(frozen=True, slots=True)
class ReferenceSequence(JsonRecordMixin):
    """One explicit protein reference sequence supplied for structure mapping."""

    record_id: str
    accession: SequenceAccession
    sequence: str
    source_name: str
    source_sha256: str
    coordinate_start: int = 1
    gene: str | None = None
    description: str | None = None
    reference_sequence_id: str = field(init=False)

    def __post_init__(self) -> None:
        record_id = require_nonempty(self.record_id, "record_id")
        source_name = require_nonempty(self.source_name, "source_name")
        source_sha256 = validate_sha256(self.source_sha256, "source_sha256")
        sequence = "".join(self.sequence.split()).upper()
        if not sequence:
            raise DomainValidationError("reference sequence must not be empty")
        if self.coordinate_start <= 0:
            raise DomainValidationError("coordinate_start must be positive")
        invalid = sorted(set(sequence) - _ALLOWED_REFERENCE_AA)
        if invalid:
            raise DomainValidationError(
                "reference sequence contains unsupported amino-acid codes: "
                + ", ".join(invalid)
            )
        gene = self.gene.upper().strip() if self.gene is not None else None
        if gene == "":
            raise DomainValidationError("gene must not be blank when supplied")
        description = self.description.strip() if self.description else None
        object.__setattr__(self, "record_id", record_id)
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", source_sha256)
        object.__setattr__(self, "sequence", sequence)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(self, "description", description)
        identity_parts = [
            record_id,
            self.accession.display,
            hashlib.sha256(sequence.encode("ascii")).hexdigest(),
        ]
        if self.coordinate_start != 1:
            identity_parts.extend(["coordinate_start", self.coordinate_start])
        identity_parts.append(gene)
        object.__setattr__(
            self,
            "reference_sequence_id",
            stable_identifier("refseq", *identity_parts),
        )

    @property
    def coordinate_end(self) -> int:
        """Inclusive canonical coordinate represented by the final residue."""

        return self.coordinate_start + len(self.sequence) - 1

    @property
    def canonical_fraction(self) -> float:
        return sum(residue in _CANONICAL_AA for residue in self.sequence) / len(
            self.sequence
        )


@dataclass(frozen=True, slots=True)
class ComponentReferenceAssignment(JsonRecordMixin):
    """Declare which reference sequence one physical component should use."""

    component_id: str
    reference_record_id: str
    accession: SequenceAccession
    reference_start: int = 1
    gene: str | None = None
    notes: str | None = None
    assignment_id: str = field(init=False)

    def __post_init__(self) -> None:
        component_id = require_nonempty(self.component_id, "component_id")
        reference_record_id = require_nonempty(
            self.reference_record_id, "reference_record_id"
        )
        if self.reference_start <= 0:
            raise DomainValidationError("reference_start must be positive")
        gene = self.gene.upper().strip() if self.gene is not None else None
        if gene == "":
            raise DomainValidationError("gene must not be blank when supplied")
        notes = self.notes.strip() if self.notes else None
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "reference_record_id", reference_record_id)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(self, "notes", notes)
        identity_parts = [
            component_id,
            reference_record_id,
            self.accession.display,
        ]
        if self.reference_start != 1:
            identity_parts.extend(["reference_start", self.reference_start])
        identity_parts.append(gene)
        object.__setattr__(
            self,
            "assignment_id",
            stable_identifier("assign", *identity_parts),
        )


@dataclass(frozen=True, slots=True)
class ComponentSequenceMapping(JsonRecordMixin):
    """Summary of one component-to-reference sequence alignment."""

    structure_id: str
    component_id: str
    reference_sequence_id: str
    method: MappingMethod
    status: SequenceMappingStatus
    alignment_score: float
    structure_sequence_length: int
    reference_sequence_length: int
    mapped_structure_positions: int
    identical_positions: int
    mismatch_positions: int
    unaligned_structure_positions: int
    structure_coverage: float
    reference_coverage: float
    sequence_identity: float
    alignment_ambiguous: bool
    scoring_scheme: str
    notes: tuple[str, ...] = ()
    component_mapping_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        component_id = require_nonempty(self.component_id, "component_id")
        reference_sequence_id = require_nonempty(
            self.reference_sequence_id, "reference_sequence_id"
        )
        method = coerce_enum(self.method, MappingMethod, "method")
        status = coerce_enum(self.status, SequenceMappingStatus, "status")
        lengths = {
            "structure_sequence_length": self.structure_sequence_length,
            "reference_sequence_length": self.reference_sequence_length,
            "mapped_structure_positions": self.mapped_structure_positions,
            "identical_positions": self.identical_positions,
            "mismatch_positions": self.mismatch_positions,
            "unaligned_structure_positions": self.unaligned_structure_positions,
        }
        for name, value in lengths.items():
            if value < 0:
                raise DomainValidationError(f"{name} cannot be negative")
        if self.structure_sequence_length <= 0 or self.reference_sequence_length <= 0:
            raise DomainValidationError("sequence lengths must be positive")
        if self.mapped_structure_positions > self.structure_sequence_length:
            raise DomainValidationError(
                "mapped_structure_positions exceeds structure sequence length"
            )
        if self.identical_positions + self.mismatch_positions > self.mapped_structure_positions:
            raise DomainValidationError(
                "identity and mismatch counts exceed mapped positions"
            )
        for name, value in (
            ("structure_coverage", self.structure_coverage),
            ("reference_coverage", self.reference_coverage),
            ("sequence_identity", self.sequence_identity),
        ):
            if not 0 <= value <= 1:
                raise DomainValidationError(f"{name} must be between 0 and 1")
        if status is SequenceMappingStatus.EXACT:
            if self.alignment_ambiguous:
                raise DomainValidationError("an exact mapping cannot be ambiguous")
            if self.mismatch_positions or self.unaligned_structure_positions:
                raise DomainValidationError(
                    "an exact mapping cannot contain mismatches or unaligned positions"
                )
            if self.structure_coverage != 1 or self.sequence_identity != 1:
                raise DomainValidationError(
                    "an exact mapping requires full structure coverage and identity"
                )
        if status is SequenceMappingStatus.AMBIGUOUS and not self.alignment_ambiguous:
            raise DomainValidationError(
                "an ambiguous mapping must record alignment_ambiguous=true"
            )
        scoring_scheme = require_nonempty(self.scoring_scheme, "scoring_scheme")
        notes = tuple(require_nonempty(note, "note") for note in self.notes)
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "reference_sequence_id", reference_sequence_id)
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "scoring_scheme", scoring_scheme)
        object.__setattr__(self, "notes", notes)
        object.__setattr__(
            self,
            "component_mapping_id",
            stable_identifier(
                "cmap",
                structure_id,
                component_id,
                reference_sequence_id,
                method.value,
                status.value,
                self.alignment_score,
                self.structure_sequence_length,
                self.reference_sequence_length,
                self.mapped_structure_positions,
                self.identical_positions,
                self.mismatch_positions,
                self.unaligned_structure_positions,
                self.alignment_ambiguous,
                scoring_scheme,
            ),
        )


@dataclass(frozen=True, slots=True)
class ResidueSequenceMapping(JsonRecordMixin):
    """Map one observed structure residue to an explicit reference position."""

    structure_id: str
    component_id: str
    component_mapping_id: str
    reference_sequence_id: str
    protein_accession: SequenceAccession
    observed_residue_id: str
    residue: ResidueAddress
    structure_sequence_position: int | None
    reference_position: int | None
    polymer_amino_acid: str | None
    observed_amino_acid: str | None
    reference_amino_acid: str | None
    method: MappingMethod
    status: MappingStatus
    reference_identity_confirmed: bool
    notes: tuple[str, ...] = ()
    residue_mapping_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        component_id = require_nonempty(self.component_id, "component_id")
        component_mapping_id = require_nonempty(
            self.component_mapping_id, "component_mapping_id"
        )
        reference_sequence_id = require_nonempty(
            self.reference_sequence_id, "reference_sequence_id"
        )
        observed_residue_id = require_nonempty(
            self.observed_residue_id, "observed_residue_id"
        )
        method = coerce_enum(self.method, MappingMethod, "method")
        status = coerce_enum(self.status, MappingStatus, "status")
        for name, value in (
            ("structure_sequence_position", self.structure_sequence_position),
            ("reference_position", self.reference_position),
        ):
            if value is not None and value <= 0:
                raise DomainValidationError(f"{name} must be positive")
        amino_acids: dict[str, str | None] = {}
        for name in (
            "polymer_amino_acid",
            "observed_amino_acid",
            "reference_amino_acid",
        ):
            value = getattr(self, name)
            if value is None:
                amino_acids[name] = None
                continue
            cleaned = value.upper().strip()
            if len(cleaned) != 1 or cleaned not in _ALLOWED_REFERENCE_AA:
                raise DomainValidationError(
                    f"{name} must be a supported one-letter amino-acid code"
                )
            amino_acids[name] = cleaned
        if status is MappingStatus.MISSING and self.reference_position is not None:
            raise DomainValidationError(
                "a missing residue mapping cannot have a reference position"
            )
        if status is MappingStatus.EXACT:
            if self.reference_position is None:
                raise DomainValidationError(
                    "an exact residue mapping requires a reference position"
                )
            if not self.reference_identity_confirmed:
                raise DomainValidationError(
                    "an exact residue mapping requires confirmed reference identity"
                )
        if self.reference_identity_confirmed:
            values = {
                amino_acids["polymer_amino_acid"],
                amino_acids["observed_amino_acid"],
                amino_acids["reference_amino_acid"],
            }
            if None in values or len(values) != 1:
                raise DomainValidationError(
                    "confirmed reference identity requires matching polymer, observed, "
                    "and reference amino acids"
                )
        notes = tuple(require_nonempty(note, "note") for note in self.notes)
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "component_mapping_id", component_mapping_id)
        object.__setattr__(self, "reference_sequence_id", reference_sequence_id)
        object.__setattr__(self, "observed_residue_id", observed_residue_id)
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "notes", notes)
        for name, value in amino_acids.items():
            object.__setattr__(self, name, value)
        object.__setattr__(
            self,
            "residue_mapping_id",
            stable_identifier(
                "rmap",
                structure_id,
                component_id,
                reference_sequence_id,
                observed_residue_id,
                self.residue.source_asym_id,
                self.residue.label_seq_id,
                self.residue.author_seq_id,
                self.residue.insertion_code,
                self.structure_sequence_position,
                self.reference_position,
                amino_acids["polymer_amino_acid"],
                amino_acids["observed_amino_acid"],
                amino_acids["reference_amino_acid"],
                method.value,
                status.value,
            ),
        )


@dataclass(frozen=True, slots=True)
class MappingIssue(JsonRecordMixin):
    """One machine-readable mapping observation or failure."""

    severity: StructureIssueSeverity
    code: str
    message: str
    component_id: str | None = None
    reference_record_id: str | None = None
    observed_residue_id: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "mapping issue code must begin with a lowercase letter and contain "
                "only lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        for name in (
            "component_id",
            "reference_record_id",
            "observed_residue_id",
        ):
            value = getattr(self, name)
            object.__setattr__(
                self,
                name,
                require_nonempty(value, name) if value is not None else None,
            )


@dataclass(frozen=True, slots=True)
class ReferenceMappingBundle(JsonRecordMixin):
    """Complete output of one structure-to-reference mapping operation."""

    structure_id: str
    source_inspection_manifest_sha256: str
    source_inspection_name: str
    reference_fasta_name: str
    reference_fasta_sha256: str
    assignment_name: str
    assignment_sha256: str
    references: tuple[ReferenceSequence, ...]
    assignments: tuple[ComponentReferenceAssignment, ...]
    component_mappings: tuple[ComponentSequenceMapping, ...]
    residue_mappings: tuple[ResidueSequenceMapping, ...]
    issues: tuple[MappingIssue, ...]
    aligner_name: str
    aligner_version: str
    scoring_scheme: str

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        source_manifest_sha = validate_sha256(
            self.source_inspection_manifest_sha256,
            "source_inspection_manifest_sha256",
        )
        reference_sha = validate_sha256(
            self.reference_fasta_sha256, "reference_fasta_sha256"
        )
        assignment_sha = validate_sha256(
            self.assignment_sha256, "assignment_sha256"
        )
        source_name = require_nonempty(
            self.source_inspection_name, "source_inspection_name"
        )
        fasta_name = require_nonempty(
            self.reference_fasta_name, "reference_fasta_name"
        )
        assignment_name = require_nonempty(self.assignment_name, "assignment_name")
        aligner_name = require_nonempty(self.aligner_name, "aligner_name")
        aligner_version = require_nonempty(self.aligner_version, "aligner_version")
        scoring_scheme = require_nonempty(self.scoring_scheme, "scoring_scheme")
        reference_ids = [item.reference_sequence_id for item in self.references]
        if len(set(reference_ids)) != len(reference_ids):
            raise DomainValidationError("reference sequence IDs must be unique")
        record_ids = [item.record_id for item in self.references]
        if len(set(record_ids)) != len(record_ids):
            raise DomainValidationError("reference FASTA record IDs must be unique")
        assignment_components = [item.component_id for item in self.assignments]
        if len(set(assignment_components)) != len(assignment_components):
            raise DomainValidationError(
                "a component may have only one reference assignment per mapping run"
            )
        mapping_components = [item.component_id for item in self.component_mappings]
        if len(set(mapping_components)) != len(mapping_components):
            raise DomainValidationError(
                "a component may have only one sequence mapping per mapping run"
            )
        reference_id_set = set(reference_ids)
        component_mapping_ids = {
            item.component_mapping_id for item in self.component_mappings
        }
        for mapping in self.component_mappings:
            if mapping.structure_id != structure_id:
                raise DomainValidationError(
                    "component mapping structure_id differs from bundle structure_id"
                )
            if mapping.reference_sequence_id not in reference_id_set:
                raise DomainValidationError(
                    "component mapping refers to an absent reference sequence"
                )
        for mapping in self.residue_mappings:
            if mapping.structure_id != structure_id:
                raise DomainValidationError(
                    "residue mapping structure_id differs from bundle structure_id"
                )
            if mapping.reference_sequence_id not in reference_id_set:
                raise DomainValidationError(
                    "residue mapping refers to an absent reference sequence"
                )
            if mapping.component_mapping_id not in component_mapping_ids:
                raise DomainValidationError(
                    "residue mapping refers to an absent component mapping"
                )
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(
            self,
            "source_inspection_manifest_sha256",
            source_manifest_sha,
        )
        object.__setattr__(self, "source_inspection_name", source_name)
        object.__setattr__(self, "reference_fasta_name", fasta_name)
        object.__setattr__(self, "reference_fasta_sha256", reference_sha)
        object.__setattr__(self, "assignment_name", assignment_name)
        object.__setattr__(self, "assignment_sha256", assignment_sha)
        object.__setattr__(self, "aligner_name", aligner_name)
        object.__setattr__(self, "aligner_version", aligner_version)
        object.__setattr__(self, "scoring_scheme", scoring_scheme)

    @property
    def has_errors(self) -> bool:
        return any(
            issue.severity is StructureIssueSeverity.ERROR for issue in self.issues
        )

    def summary(self) -> dict[str, object]:
        severity_counts = {item.value: 0 for item in StructureIssueSeverity}
        for issue in self.issues:
            severity_counts[issue.severity.value] += 1
        status_counts = {item.value: 0 for item in SequenceMappingStatus}
        for mapping in self.component_mappings:
            status_counts[mapping.status.value] += 1
        exact_residues = sum(
            item.status is MappingStatus.EXACT for item in self.residue_mappings
        )
        mismatched_residues = sum(
            item.status is MappingStatus.REFERENCE_MISMATCH
            for item in self.residue_mappings
        )
        missing_residues = sum(
            item.status is MappingStatus.MISSING for item in self.residue_mappings
        )
        ambiguous_residues = sum(
            item.status is MappingStatus.AMBIGUOUS for item in self.residue_mappings
        )
        status = (
            "blocked"
            if severity_counts[StructureIssueSeverity.ERROR.value]
            else (
                "review_required"
                if severity_counts[StructureIssueSeverity.WARNING.value]
                else "complete"
            )
        )
        return {
            "mapping_status": status,
            "structure_id": self.structure_id,
            "reference_sequence_count": len(self.references),
            "assignment_count": len(self.assignments),
            "component_mapping_count": len(self.component_mappings),
            "residue_mapping_count": len(self.residue_mappings),
            "component_mapping_status_counts": status_counts,
            "exact_residue_mapping_count": exact_residues,
            "reference_mismatch_residue_count": mismatched_residues,
            "missing_residue_mapping_count": missing_residues,
            "ambiguous_residue_mapping_count": ambiguous_residues,
            "error_count": severity_counts[StructureIssueSeverity.ERROR.value],
            "warning_count": severity_counts[StructureIssueSeverity.WARNING.value],
            "info_count": severity_counts[StructureIssueSeverity.INFO.value],
        }
