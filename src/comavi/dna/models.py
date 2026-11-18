"""Validated records for independent protein-DNA contact geometry."""

from __future__ import annotations

import math
import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field
from enum import Enum

from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from ..structures.models import StructureIssueSeverity

_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_ELEMENT_RE = re.compile(r"^[A-Z][A-Z]?$", re.ASCII)
_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


class DNAAtomRegion(str, Enum):
    """Coarse chemical region of a DNA nucleotide."""

    PHOSPHATE = "phosphate"
    SUGAR = "sugar"
    BASE = "base"
    UNKNOWN = "unknown"


class ResidueDistanceStatus(str, Enum):
    """Interpretation of the reported residue-to-DNA minimum distance."""

    EXACT = "exact"
    GREATER_THAN_CUTOFF = "greater_than_cutoff"


class ResidueProximityClass(str, Enum):
    """Distance-based, non-energetic protein-DNA proximity class."""

    DIRECT = "direct"
    NEARBY = "nearby"
    DISTAL = "distal"


@dataclass(frozen=True, slots=True)
class ProteinDNAGeometryParameters(JsonRecordMixin):
    """Predeclared distance thresholds for contact geometry."""

    direct_contact_cutoff_angstrom: float = 4.0
    nearby_cutoff_angstrom: float = 8.0
    polar_close_contact_cutoff_angstrom: float = 3.5
    salt_bridge_compatible_cutoff_angstrom: float = 4.0
    include_hydrogens: bool = False

    def __post_init__(self) -> None:
        for field_name in (
            "direct_contact_cutoff_angstrom",
            "nearby_cutoff_angstrom",
            "polar_close_contact_cutoff_angstrom",
            "salt_bridge_compatible_cutoff_angstrom",
        ):
            raw_value = getattr(self, field_name)
            if isinstance(raw_value, bool):
                raise DomainValidationError(f"{field_name} must be numeric")
            value = float(raw_value)
            if not math.isfinite(value) or value <= 0:
                raise DomainValidationError(
                    f"{field_name} must be finite and positive"
                )
            object.__setattr__(self, field_name, value)
        if not isinstance(self.include_hydrogens, bool):
            raise DomainValidationError("include_hydrogens must be boolean")
        if self.direct_contact_cutoff_angstrom > self.nearby_cutoff_angstrom:
            raise DomainValidationError(
                "direct_contact_cutoff_angstrom cannot exceed "
                "nearby_cutoff_angstrom"
            )
        if (
            self.polar_close_contact_cutoff_angstrom
            > self.direct_contact_cutoff_angstrom
        ):
            raise DomainValidationError(
                "polar_close_contact_cutoff_angstrom cannot exceed the direct "
                "cutoff"
            )
        if (
            self.salt_bridge_compatible_cutoff_angstrom
            > self.direct_contact_cutoff_angstrom
        ):
            raise DomainValidationError(
                "salt_bridge_compatible_cutoff_angstrom cannot exceed the "
                "direct cutoff"
            )


@dataclass(frozen=True, slots=True)
class ProteinDNAGeometryIssue(JsonRecordMixin):
    """One machine-readable geometry observation."""

    severity: StructureIssueSeverity
    code: str
    message: str
    exported_residue_id: str | None = None
    nucleotide_id: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "geometry issue code must begin with a lowercase letter and "
                "contain only lowercase letters, digits, and underscores"
            )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(
            self,
            "message",
            require_nonempty(self.message, "message"),
        )
        for field_name in ("exported_residue_id", "nucleotide_id"):
            value = getattr(self, field_name)
            object.__setattr__(
                self,
                field_name,
                _optional_text(value, field_name),
            )


@dataclass(frozen=True, slots=True)
class ProteinDNAContactPair(JsonRecordMixin):
    """One protein-DNA atom pair within the direct-contact cutoff."""

    target_component_id: str
    exported_residue_id: str
    protein_chain_id: str
    protein_residue_number: int
    protein_insertion_code: str | None
    protein_residue_name: str
    protein_atom_name: str
    protein_element: str
    protein_accession: str | None
    reference_position: int | None
    reference_amino_acid: str | None
    nucleic_acid_component_id: str
    nucleotide_id: str
    dna_chain_id: str
    dna_residue_number: int
    dna_insertion_code: str | None
    dna_residue_name: str
    dna_atom_name: str
    dna_element: str
    dna_region: DNAAtomRegion
    distance_angstrom: float
    polar_close_contact: bool
    salt_bridge_compatible: bool
    contact_pair_id: str = field(init=False)

    def __post_init__(self) -> None:
        for field_name in (
            "target_component_id",
            "exported_residue_id",
            "protein_atom_name",
            "nucleic_acid_component_id",
            "nucleotide_id",
            "dna_atom_name",
        ):
            value = require_nonempty(str(getattr(self, field_name)), field_name)
            object.__setattr__(self, field_name, value)
        object.__setattr__(
            self,
            "protein_chain_id",
            _chain_id(self.protein_chain_id, "protein_chain_id"),
        )
        object.__setattr__(
            self,
            "dna_chain_id",
            _chain_id(self.dna_chain_id, "dna_chain_id"),
        )
        object.__setattr__(
            self,
            "protein_insertion_code",
            _insertion_code(
                self.protein_insertion_code,
                "protein_insertion_code",
            ),
        )
        object.__setattr__(
            self,
            "dna_insertion_code",
            _insertion_code(self.dna_insertion_code, "dna_insertion_code"),
        )
        object.__setattr__(
            self,
            "protein_residue_name",
            require_nonempty(
                self.protein_residue_name,
                "protein_residue_name",
            ).upper(),
        )
        object.__setattr__(
            self,
            "dna_residue_name",
            require_nonempty(self.dna_residue_name, "dna_residue_name").upper(),
        )
        object.__setattr__(
            self,
            "protein_atom_name",
            self.protein_atom_name.upper(),
        )
        object.__setattr__(self, "dna_atom_name", self.dna_atom_name.upper())
        object.__setattr__(
            self,
            "protein_element",
            _element(self.protein_element, "protein_element"),
        )
        object.__setattr__(
            self,
            "dna_element",
            _element(self.dna_element, "dna_element"),
        )
        _require_integer(self.protein_residue_number, "protein_residue_number")
        _require_integer(self.dna_residue_number, "dna_residue_number")
        accession, reference_aa = _reference_identity(
            self.protein_accession,
            self.reference_position,
            self.reference_amino_acid,
        )
        distance = _nonnegative_number(
            self.distance_angstrom,
            "distance_angstrom",
        )
        region = coerce_enum(self.dna_region, DNAAtomRegion, "dna_region")
        if not isinstance(self.polar_close_contact, bool):
            raise DomainValidationError("polar_close_contact must be boolean")
        if not isinstance(self.salt_bridge_compatible, bool):
            raise DomainValidationError("salt_bridge_compatible must be boolean")
        if self.salt_bridge_compatible and (
            region is not DNAAtomRegion.PHOSPHATE or self.dna_element != "O"
        ):
            raise DomainValidationError(
                "salt_bridge_compatible requires a phosphate oxygen"
            )
        object.__setattr__(self, "protein_accession", accession)
        object.__setattr__(self, "reference_amino_acid", reference_aa)
        object.__setattr__(self, "distance_angstrom", distance)
        object.__setattr__(self, "dna_region", region)
        object.__setattr__(
            self,
            "contact_pair_id",
            stable_identifier(
                "pdnac",
                self.exported_residue_id,
                self.protein_atom_name,
                self.nucleotide_id,
                self.dna_atom_name,
                f"{distance:.6f}",
            ),
        )


@dataclass(frozen=True, slots=True)
class ResidueContactSummary(JsonRecordMixin):
    """Geometry summary for one residue in the target protein component."""

    target_component_id: str
    exported_residue_id: str
    protein_chain_id: str
    protein_residue_number: int
    protein_insertion_code: str | None
    protein_residue_name: str
    protein_accession: str | None
    reference_position: int | None
    reference_amino_acid: str | None
    required_residue: bool
    distance_status: ResidueDistanceStatus
    proximity_class: ResidueProximityClass
    minimum_distance_angstrom: float | None
    distance_lower_bound_angstrom: float | None
    nearest_nucleotide_id: str | None
    direct_atom_pair_count: int
    contacted_nucleotide_ids: tuple[str, ...]
    phosphate_pair_count: int
    sugar_pair_count: int
    base_pair_count: int
    unknown_region_pair_count: int
    polar_close_contact_count: int
    salt_bridge_compatible_count: int
    residue_summary_id: str = field(init=False)

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "target_component_id",
            require_nonempty(self.target_component_id, "target_component_id"),
        )
        object.__setattr__(
            self,
            "exported_residue_id",
            require_nonempty(self.exported_residue_id, "exported_residue_id"),
        )
        object.__setattr__(
            self,
            "protein_chain_id",
            _chain_id(self.protein_chain_id, "protein_chain_id"),
        )
        _require_integer(self.protein_residue_number, "protein_residue_number")
        object.__setattr__(
            self,
            "protein_insertion_code",
            _insertion_code(
                self.protein_insertion_code,
                "protein_insertion_code",
            ),
        )
        object.__setattr__(
            self,
            "protein_residue_name",
            require_nonempty(
                self.protein_residue_name,
                "protein_residue_name",
            ).upper(),
        )
        accession, reference_aa = _reference_identity(
            self.protein_accession,
            self.reference_position,
            self.reference_amino_acid,
        )
        if not isinstance(self.required_residue, bool):
            raise DomainValidationError("required_residue must be boolean")
        status = coerce_enum(
            self.distance_status,
            ResidueDistanceStatus,
            "distance_status",
        )
        proximity = coerce_enum(
            self.proximity_class,
            ResidueProximityClass,
            "proximity_class",
        )
        minimum, lower, nearest = _residue_distance_fields(
            status=status,
            minimum=self.minimum_distance_angstrom,
            lower=self.distance_lower_bound_angstrom,
            nearest_nucleotide_id=self.nearest_nucleotide_id,
        )
        counts = _validated_counts(
            direct_atom_pair_count=self.direct_atom_pair_count,
            phosphate_pair_count=self.phosphate_pair_count,
            sugar_pair_count=self.sugar_pair_count,
            base_pair_count=self.base_pair_count,
            unknown_region_pair_count=self.unknown_region_pair_count,
            polar_close_contact_count=self.polar_close_contact_count,
            salt_bridge_compatible_count=self.salt_bridge_compatible_count,
        )
        nucleotide_ids = _unique_text_tuple(
            self.contacted_nucleotide_ids,
            "contacted_nucleotide_ids",
        )
        _validate_contact_links(
            direct_count=counts["direct"],
            linked_ids=nucleotide_ids,
            linked_field="contacted_nucleotide_ids",
        )
        if counts["direct"] > 0 and proximity is not ResidueProximityClass.DIRECT:
            raise DomainValidationError(
                "direct atom pairs require the direct proximity class"
            )
        if counts["direct"] == 0 and proximity is ResidueProximityClass.DIRECT:
            raise DomainValidationError(
                "the direct proximity class requires at least one direct atom pair"
            )
        if (
            status is ResidueDistanceStatus.GREATER_THAN_CUTOFF
            and proximity is not ResidueProximityClass.DISTAL
        ):
            raise DomainValidationError(
                "greater_than_cutoff distance status requires distal proximity"
            )
        object.__setattr__(self, "protein_accession", accession)
        object.__setattr__(self, "reference_amino_acid", reference_aa)
        object.__setattr__(self, "distance_status", status)
        object.__setattr__(self, "proximity_class", proximity)
        object.__setattr__(self, "minimum_distance_angstrom", minimum)
        object.__setattr__(self, "distance_lower_bound_angstrom", lower)
        object.__setattr__(self, "nearest_nucleotide_id", nearest)
        object.__setattr__(self, "contacted_nucleotide_ids", nucleotide_ids)
        object.__setattr__(
            self,
            "residue_summary_id",
            stable_identifier(
                "pdnar",
                self.exported_residue_id,
                status.value,
                proximity.value,
                minimum,
                lower,
                nucleotide_ids,
            ),
        )


@dataclass(frozen=True, slots=True)
class NucleotideContactSummary(JsonRecordMixin):
    """Geometry summary for one DNA nucleotide."""

    nucleic_acid_component_id: str
    nucleotide_id: str
    dna_chain_id: str
    dna_residue_number: int
    dna_insertion_code: str | None
    dna_residue_name: str
    minimum_distance_angstrom: float | None
    distance_lower_bound_angstrom: float | None
    direct_atom_pair_count: int
    contacted_exported_residue_ids: tuple[str, ...]
    phosphate_pair_count: int
    sugar_pair_count: int
    base_pair_count: int
    unknown_region_pair_count: int
    polar_close_contact_count: int
    salt_bridge_compatible_count: int
    nucleotide_summary_id: str = field(init=False)

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "nucleic_acid_component_id",
            require_nonempty(
                self.nucleic_acid_component_id,
                "nucleic_acid_component_id",
            ),
        )
        object.__setattr__(
            self,
            "nucleotide_id",
            require_nonempty(self.nucleotide_id, "nucleotide_id"),
        )
        object.__setattr__(
            self,
            "dna_chain_id",
            _chain_id(self.dna_chain_id, "dna_chain_id"),
        )
        _require_integer(self.dna_residue_number, "dna_residue_number")
        object.__setattr__(
            self,
            "dna_insertion_code",
            _insertion_code(self.dna_insertion_code, "dna_insertion_code"),
        )
        object.__setattr__(
            self,
            "dna_residue_name",
            require_nonempty(self.dna_residue_name, "dna_residue_name").upper(),
        )
        minimum, lower = _nucleotide_distance_fields(
            self.minimum_distance_angstrom,
            self.distance_lower_bound_angstrom,
        )
        counts = _validated_counts(
            direct_atom_pair_count=self.direct_atom_pair_count,
            phosphate_pair_count=self.phosphate_pair_count,
            sugar_pair_count=self.sugar_pair_count,
            base_pair_count=self.base_pair_count,
            unknown_region_pair_count=self.unknown_region_pair_count,
            polar_close_contact_count=self.polar_close_contact_count,
            salt_bridge_compatible_count=self.salt_bridge_compatible_count,
        )
        residue_ids = _unique_text_tuple(
            self.contacted_exported_residue_ids,
            "contacted_exported_residue_ids",
        )
        _validate_contact_links(
            direct_count=counts["direct"],
            linked_ids=residue_ids,
            linked_field="contacted_exported_residue_ids",
        )
        if counts["direct"] > 0 and minimum is None:
            raise DomainValidationError(
                "direct atom pairs require an exact nucleotide minimum distance"
            )
        object.__setattr__(self, "minimum_distance_angstrom", minimum)
        object.__setattr__(self, "distance_lower_bound_angstrom", lower)
        object.__setattr__(self, "contacted_exported_residue_ids", residue_ids)
        object.__setattr__(
            self,
            "nucleotide_summary_id",
            stable_identifier(
                "pdnan",
                self.nucleotide_id,
                minimum,
                lower,
                residue_ids,
            ),
        )


@dataclass(frozen=True, slots=True)
class ProteinDNAGeometryResult(JsonRecordMixin):
    """Canonical metadata for one independent protein-DNA geometry analysis."""

    geometry_id: str
    engine_version: str
    schema_version: int
    specification: str
    analysis_view_manifest_sha256: str
    view_id: str
    target_component_id: str
    nucleic_acid_component_ids: tuple[str, ...]
    parameters: ProteinDNAGeometryParameters
    contact_pair_count: int
    residue_summary_count: int
    nucleotide_summary_count: int
    required_residue_count: int
    issues: tuple[ProteinDNAGeometryIssue, ...]

    def __post_init__(self) -> None:
        for field_name in (
            "geometry_id",
            "engine_version",
            "specification",
            "view_id",
            "target_component_id",
        ):
            value = require_nonempty(str(getattr(self, field_name)), field_name)
            object.__setattr__(self, field_name, value)
        _require_positive_integer(self.schema_version, "schema_version")
        object.__setattr__(
            self,
            "analysis_view_manifest_sha256",
            validate_sha256(
                self.analysis_view_manifest_sha256,
                "analysis_view_manifest_sha256",
            ),
        )
        nucleic_acids = _unique_text_tuple(
            self.nucleic_acid_component_ids,
            "nucleic_acid_component_ids",
        )
        if not nucleic_acids:
            raise DomainValidationError(
                "nucleic_acid_component_ids must be nonempty"
            )
        for field_name in (
            "contact_pair_count",
            "residue_summary_count",
            "nucleotide_summary_count",
            "required_residue_count",
        ):
            _require_nonnegative_integer(getattr(self, field_name), field_name)
        if self.required_residue_count > self.residue_summary_count:
            raise DomainValidationError(
                "required_residue_count cannot exceed residue_summary_count"
            )
        if not isinstance(self.parameters, ProteinDNAGeometryParameters):
            raise DomainValidationError(
                "parameters must be ProteinDNAGeometryParameters"
            )
        if not all(
            isinstance(issue, ProteinDNAGeometryIssue) for issue in self.issues
        ):
            raise DomainValidationError(
                "issues must contain ProteinDNAGeometryIssue records"
            )
        object.__setattr__(self, "nucleic_acid_component_ids", nucleic_acids)

    @property
    def has_errors(self) -> bool:
        return any(
            issue.severity is StructureIssueSeverity.ERROR for issue in self.issues
        )

    def summary(self) -> dict[str, object]:
        counts = {severity.value: 0 for severity in StructureIssueSeverity}
        for issue in self.issues:
            counts[issue.severity.value] += 1
        status = (
            "blocked"
            if counts[StructureIssueSeverity.ERROR.value]
            else (
                "review_required"
                if counts[StructureIssueSeverity.WARNING.value]
                else "complete"
            )
        )
        return {
            "geometry_id": self.geometry_id,
            "status": status,
            "view_id": self.view_id,
            "target_component_id": self.target_component_id,
            "nucleic_acid_component_count": len(
                self.nucleic_acid_component_ids
            ),
            "contact_pair_count": self.contact_pair_count,
            "residue_summary_count": self.residue_summary_count,
            "nucleotide_summary_count": self.nucleotide_summary_count,
            "required_residue_count": self.required_residue_count,
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
            "specification": self.specification,
        }


@dataclass(frozen=True, slots=True)
class ProteinDNAGeometryBundle:
    """Complete in-memory protein-DNA geometry output."""

    result: ProteinDNAGeometryResult
    contact_pairs: tuple[ProteinDNAContactPair, ...]
    residue_summaries: tuple[ResidueContactSummary, ...]
    nucleotide_summaries: tuple[NucleotideContactSummary, ...]

    def __post_init__(self) -> None:
        if len(self.contact_pairs) != self.result.contact_pair_count:
            raise DomainValidationError(
                "contact_pair_count disagrees with records"
            )
        if len(self.residue_summaries) != self.result.residue_summary_count:
            raise DomainValidationError(
                "residue_summary_count disagrees with records"
            )
        if len(self.nucleotide_summaries) != self.result.nucleotide_summary_count:
            raise DomainValidationError(
                "nucleotide_summary_count disagrees with records"
            )
        _require_unique_ids(
            (item.contact_pair_id for item in self.contact_pairs),
            "contact_pair_id",
        )
        _require_unique_ids(
            (item.residue_summary_id for item in self.residue_summaries),
            "residue_summary_id",
        )
        _require_unique_ids(
            (item.nucleotide_summary_id for item in self.nucleotide_summaries),
            "nucleotide_summary_id",
        )
        residue_by_id = {
            item.exported_residue_id: item for item in self.residue_summaries
        }
        nucleotide_by_id = {
            item.nucleotide_id: item for item in self.nucleotide_summaries
        }
        if len(residue_by_id) != len(self.residue_summaries):
            raise DomainValidationError(
                "exported_residue_id values must be unique in residue summaries"
            )
        if len(nucleotide_by_id) != len(self.nucleotide_summaries):
            raise DomainValidationError(
                "nucleotide_id values must be unique in nucleotide summaries"
            )
        required_count = sum(
            item.required_residue for item in self.residue_summaries
        )
        if required_count != self.result.required_residue_count:
            raise DomainValidationError(
                "required_residue_count disagrees with residue summaries"
            )
        residue_pairs: dict[str, list[ProteinDNAContactPair]] = {
            identifier: [] for identifier in residue_by_id
        }
        nucleotide_pairs: dict[str, list[ProteinDNAContactPair]] = {
            identifier: [] for identifier in nucleotide_by_id
        }
        allowed_nucleic_components = set(
            self.result.nucleic_acid_component_ids
        )
        for summary in self.residue_summaries:
            if summary.target_component_id != self.result.target_component_id:
                raise DomainValidationError(
                    "residue summary target component disagrees with the result"
                )
            if (
                summary.nearest_nucleotide_id is not None
                and summary.nearest_nucleotide_id not in nucleotide_by_id
            ):
                raise DomainValidationError(
                    "residue summary names an absent nearest nucleotide"
                )
        for summary in self.nucleotide_summaries:
            if summary.nucleic_acid_component_id not in allowed_nucleic_components:
                raise DomainValidationError(
                    "nucleotide summary references an undeclared component"
                )
        for pair in self.contact_pairs:
            if pair.target_component_id != self.result.target_component_id:
                raise DomainValidationError(
                    "contact pair target component disagrees with the result"
                )
            if pair.nucleic_acid_component_id not in allowed_nucleic_components:
                raise DomainValidationError(
                    "contact pair references an undeclared nucleic-acid component"
                )
            if pair.exported_residue_id not in residue_pairs:
                raise DomainValidationError(
                    "contact pair references an absent residue summary"
                )
            if pair.nucleotide_id not in nucleotide_pairs:
                raise DomainValidationError(
                    "contact pair references an absent nucleotide summary"
                )
            residue_pairs[pair.exported_residue_id].append(pair)
            nucleotide_pairs[pair.nucleotide_id].append(pair)
        for residue_id, summary in residue_by_id.items():
            _validate_residue_aggregation(summary, residue_pairs[residue_id])
        for nucleotide_id, summary in nucleotide_by_id.items():
            _validate_nucleotide_aggregation(
                summary,
                nucleotide_pairs[nucleotide_id],
            )


def _optional_text(value: str | None, field_name: str) -> str | None:
    return require_nonempty(value, field_name) if value is not None else None


def _chain_id(value: str, field_name: str) -> str:
    cleaned = require_nonempty(value, field_name)
    if len(cleaned) != 1:
        raise DomainValidationError(f"{field_name} must be one character")
    return cleaned


def _insertion_code(value: str | None, field_name: str) -> str | None:
    cleaned = value.strip() if value else None
    if cleaned is not None and len(cleaned) != 1:
        raise DomainValidationError(
            f"{field_name} must be one character when present"
        )
    return cleaned


def _element(value: str, field_name: str) -> str:
    cleaned = require_nonempty(value, field_name).upper()
    if not _ELEMENT_RE.fullmatch(cleaned):
        raise DomainValidationError(
            f"{field_name} must be a one- or two-letter element symbol"
        )
    return cleaned


def _reference_identity(
    accession: str | None,
    position: int | None,
    amino_acid: str | None,
) -> tuple[str | None, str | None]:
    normalized_accession = _optional_text(accession, "protein_accession")
    normalized_aa = (
        require_nonempty(amino_acid, "reference_amino_acid").upper()
        if amino_acid is not None
        else None
    )
    if normalized_aa is not None and normalized_aa not in _CANONICAL_AA:
        raise DomainValidationError(
            "reference_amino_acid must be a canonical one-letter code"
        )
    if position is not None:
        _require_positive_integer(position, "reference_position")
        if normalized_accession is None:
            raise DomainValidationError(
                "reference_position requires protein_accession"
            )
    if normalized_aa is not None and position is None:
        raise DomainValidationError(
            "reference_amino_acid requires reference_position"
        )
    return normalized_accession, normalized_aa


def _require_integer(value: int, field_name: str) -> None:
    if isinstance(value, bool) or not isinstance(value, int):
        raise DomainValidationError(f"{field_name} must be an integer")


def _require_positive_integer(value: int, field_name: str) -> None:
    _require_integer(value, field_name)
    if value <= 0:
        raise DomainValidationError(f"{field_name} must be positive")


def _require_nonnegative_integer(value: int, field_name: str) -> None:
    _require_integer(value, field_name)
    if value < 0:
        raise DomainValidationError(f"{field_name} cannot be negative")


def _nonnegative_number(value: float, field_name: str) -> float:
    if isinstance(value, bool):
        raise DomainValidationError(f"{field_name} must be numeric")
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise DomainValidationError(
            f"{field_name} must be finite and nonnegative"
        )
    return number


def _positive_number(value: float, field_name: str) -> float:
    number = _nonnegative_number(value, field_name)
    if number <= 0:
        raise DomainValidationError(f"{field_name} must be positive")
    return number


def _residue_distance_fields(
    *,
    status: ResidueDistanceStatus,
    minimum: float | None,
    lower: float | None,
    nearest_nucleotide_id: str | None,
) -> tuple[float | None, float | None, str | None]:
    nearest = _optional_text(nearest_nucleotide_id, "nearest_nucleotide_id")
    if status is ResidueDistanceStatus.EXACT:
        if minimum is None:
            raise DomainValidationError(
                "exact distance status requires a finite nonnegative minimum"
            )
        normalized_minimum = _nonnegative_number(
            minimum,
            "minimum_distance_angstrom",
        )
        if lower is not None:
            raise DomainValidationError(
                "exact distance status cannot carry a lower-bound distance"
            )
        if nearest is None:
            raise DomainValidationError(
                "exact distance status requires nearest_nucleotide_id"
            )
        return normalized_minimum, None, nearest
    if minimum is not None:
        raise DomainValidationError(
            "greater_than_cutoff distance status cannot carry an exact minimum"
        )
    if lower is None:
        raise DomainValidationError(
            "greater_than_cutoff requires a finite positive lower bound"
        )
    normalized_lower = _positive_number(
        lower,
        "distance_lower_bound_angstrom",
    )
    if nearest is not None:
        raise DomainValidationError(
            "greater_than_cutoff cannot name a nearest nucleotide"
        )
    return None, normalized_lower, None


def _nucleotide_distance_fields(
    minimum: float | None,
    lower: float | None,
) -> tuple[float | None, float | None]:
    if minimum is None:
        if lower is None:
            raise DomainValidationError(
                "a nucleotide without an exact minimum requires a positive "
                "lower bound"
            )
        return None, _positive_number(
            lower,
            "distance_lower_bound_angstrom",
        )
    normalized_minimum = _nonnegative_number(
        minimum,
        "minimum_distance_angstrom",
    )
    if lower is not None:
        raise DomainValidationError(
            "an exact nucleotide minimum cannot carry a lower bound"
        )
    return normalized_minimum, None


def _validated_counts(
    *,
    direct_atom_pair_count: int,
    phosphate_pair_count: int,
    sugar_pair_count: int,
    base_pair_count: int,
    unknown_region_pair_count: int,
    polar_close_contact_count: int,
    salt_bridge_compatible_count: int,
) -> dict[str, int]:
    values = {
        "direct": direct_atom_pair_count,
        "phosphate": phosphate_pair_count,
        "sugar": sugar_pair_count,
        "base": base_pair_count,
        "unknown": unknown_region_pair_count,
        "polar": polar_close_contact_count,
        "salt": salt_bridge_compatible_count,
    }
    for name, value in values.items():
        _require_nonnegative_integer(value, f"{name}_contact_count")
    region_total = (
        values["phosphate"]
        + values["sugar"]
        + values["base"]
        + values["unknown"]
    )
    if region_total != values["direct"]:
        raise DomainValidationError(
            "DNA-region pair counts must sum to direct_atom_pair_count"
        )
    if values["polar"] > values["direct"] or values["salt"] > values["direct"]:
        raise DomainValidationError(
            "contact-subtype counts cannot exceed direct_atom_pair_count"
        )
    return values


def _unique_text_tuple(values: Iterable[str], field_name: str) -> tuple[str, ...]:
    normalized = tuple(require_nonempty(item, field_name) for item in values)
    unique = tuple(sorted(set(normalized)))
    if len(unique) != len(normalized):
        raise DomainValidationError(f"{field_name} values must be unique")
    return unique


def _validate_contact_links(
    *,
    direct_count: int,
    linked_ids: tuple[str, ...],
    linked_field: str,
) -> None:
    if direct_count == 0 and linked_ids:
        raise DomainValidationError(
            f"{linked_field} require at least one direct atom pair"
        )
    if direct_count > 0 and not linked_ids:
        raise DomainValidationError(
            f"direct atom pairs require at least one {linked_field} entry"
        )


def _require_unique_ids(values: Iterable[str], field_name: str) -> None:
    identifiers = tuple(values)
    if len(set(identifiers)) != len(identifiers):
        raise DomainValidationError(f"{field_name} values must be unique")


def _pair_counts(
    pairs: list[ProteinDNAContactPair],
) -> tuple[Counter[DNAAtomRegion], int, int]:
    return (
        Counter(item.dna_region for item in pairs),
        sum(item.polar_close_contact for item in pairs),
        sum(item.salt_bridge_compatible for item in pairs),
    )


def _validate_residue_aggregation(
    summary: ResidueContactSummary,
    pairs: list[ProteinDNAContactPair],
) -> None:
    regions, polar_count, salt_count = _pair_counts(pairs)
    expected_nucleotides = tuple(
        sorted({item.nucleotide_id for item in pairs})
    )
    observed = (
        summary.direct_atom_pair_count,
        summary.contacted_nucleotide_ids,
        summary.phosphate_pair_count,
        summary.sugar_pair_count,
        summary.base_pair_count,
        summary.unknown_region_pair_count,
        summary.polar_close_contact_count,
        summary.salt_bridge_compatible_count,
    )
    expected = (
        len(pairs),
        expected_nucleotides,
        regions[DNAAtomRegion.PHOSPHATE],
        regions[DNAAtomRegion.SUGAR],
        regions[DNAAtomRegion.BASE],
        regions[DNAAtomRegion.UNKNOWN],
        polar_count,
        salt_count,
    )
    if observed != expected:
        raise DomainValidationError(
            "residue summary disagrees with its contact-pair aggregation"
        )


def _validate_nucleotide_aggregation(
    summary: NucleotideContactSummary,
    pairs: list[ProteinDNAContactPair],
) -> None:
    regions, polar_count, salt_count = _pair_counts(pairs)
    expected_residues = tuple(
        sorted({item.exported_residue_id for item in pairs})
    )
    observed = (
        summary.direct_atom_pair_count,
        summary.contacted_exported_residue_ids,
        summary.phosphate_pair_count,
        summary.sugar_pair_count,
        summary.base_pair_count,
        summary.unknown_region_pair_count,
        summary.polar_close_contact_count,
        summary.salt_bridge_compatible_count,
    )
    expected = (
        len(pairs),
        expected_residues,
        regions[DNAAtomRegion.PHOSPHATE],
        regions[DNAAtomRegion.SUGAR],
        regions[DNAAtomRegion.BASE],
        regions[DNAAtomRegion.UNKNOWN],
        polar_count,
        salt_count,
    )
    if observed != expected:
        raise DomainValidationError(
            "nucleotide summary disagrees with its contact-pair aggregation"
        )
