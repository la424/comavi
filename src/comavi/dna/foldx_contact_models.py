"""Domain records for FoldX DNAContact capture verification.

FoldX DNAContact reports *sets* of contacting protein and DNA residues for a
small number of contact classes.  It does not emit residue-pair assignments,
distances, mutation effects, or binding energies.  The records in this module
preserve that boundary explicitly.
"""

from __future__ import annotations

import math
import re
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

_CHAIN_RE = re.compile(r"^[A-Za-z0-9]$")
_INSERTION_RE = re.compile(r"^[A-Za-z0-9]$")
_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_DNA_BASES = frozenset("ACGTU")


class FoldXDNAContactSection(str, Enum):
    """Contact classes emitted by FoldX DNAContact 5.1."""

    ALL_CONTACTS = "all_contacts"
    SPECIFIC_BASE_BACKBONE = "specific_base_backbone"
    SPECIFIC_BASE_SIDECHAIN = "specific_base_sidechain"
    NONSPECIFIC_STRAND_BACKBONE = "nonspecific_strand_backbone"
    NONSPECIFIC_STRAND_SIDECHAIN = "nonspecific_strand_sidechain"


class FoldXDNAContactCoordinateState(str, Enum):
    """Coordinate state used as input to DNAContact."""

    PREPARED = "prepared"
    REPAIRED = "repaired"


class FoldXDNAContactScope(str, Enum):
    """Residue-set scope used for geometry comparison."""

    ALL_PROTEIN = "all_protein"
    TARGET_PROTEIN = "target_protein"
    DNA = "dna"


class RequiredResidueContactConclusion(str, Enum):
    """Joint interpretation of geometry and FoldX contact membership."""

    CONCORDANT_DIRECT = "concordant_direct"
    GEOMETRY_ONLY_DIRECT = "geometry_only_direct"
    FOLDX_ONLY_CONTACT = "foldx_only_contact"
    CONCORDANT_NONCONTACT = "concordant_noncontact"


@dataclass(frozen=True, slots=True)
class FoldXProteinResidueAddress(JsonRecordMixin):
    """One protein residue token parsed from a DNAContact output."""

    token: str
    amino_acid: str
    chain_id: str
    residue_number: int
    insertion_code: str | None = None
    address_id: str = field(init=False)

    def __post_init__(self) -> None:
        token = require_nonempty(self.token, "token")
        amino_acid = require_nonempty(self.amino_acid, "amino_acid").upper()
        if amino_acid not in _CANONICAL_AA:
            raise DomainValidationError(
                f"amino_acid must be canonical; received {amino_acid!r}"
            )
        chain_id = _chain(self.chain_id, "chain_id")
        residue_number = _integer(self.residue_number, "residue_number")
        insertion = _insertion(self.insertion_code)
        object.__setattr__(self, "token", token)
        object.__setattr__(self, "amino_acid", amino_acid)
        object.__setattr__(self, "chain_id", chain_id)
        object.__setattr__(self, "residue_number", residue_number)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(
            self,
            "address_id",
            stable_identifier(
                "fxpres",
                amino_acid,
                chain_id,
                residue_number,
                insertion,
            ),
        )

    @property
    def canonical_key(self) -> tuple[str, int, str | None, str]:
        return (
            self.chain_id,
            self.residue_number,
            self.insertion_code,
            self.amino_acid,
        )


@dataclass(frozen=True, slots=True)
class FoldXDNAResidueAddress(JsonRecordMixin):
    """One DNA residue token parsed from a DNAContact output."""

    token: str
    base: str
    chain_id: str
    residue_number: int
    insertion_code: str | None = None
    address_id: str = field(init=False)

    def __post_init__(self) -> None:
        token = require_nonempty(self.token, "token")
        base = require_nonempty(self.base, "base").upper()
        if base not in _DNA_BASES:
            raise DomainValidationError(
                f"base must be one of {sorted(_DNA_BASES)}; received {base!r}"
            )
        chain_id = _chain(self.chain_id, "chain_id")
        residue_number = _integer(self.residue_number, "residue_number")
        insertion = _insertion(self.insertion_code)
        object.__setattr__(self, "token", token)
        object.__setattr__(self, "base", base)
        object.__setattr__(self, "chain_id", chain_id)
        object.__setattr__(self, "residue_number", residue_number)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(
            self,
            "address_id",
            stable_identifier(
                "fxdna",
                base,
                chain_id,
                residue_number,
                insertion,
            ),
        )

    @property
    def canonical_key(self) -> tuple[str, int, str | None, str]:
        return (
            self.chain_id,
            self.residue_number,
            self.insertion_code,
            self.base,
        )


@dataclass(frozen=True, slots=True)
class FoldXDNAContactSectionResult(JsonRecordMixin):
    """One FoldX contact class represented as independent residue sets."""

    section: FoldXDNAContactSection
    dna_chain_group: str
    protein_chain_group: str
    dna_residues: tuple[FoldXDNAResidueAddress, ...]
    protein_residues: tuple[FoldXProteinResidueAddress, ...]
    section_id: str = field(init=False)

    def __post_init__(self) -> None:
        section = coerce_enum(self.section, FoldXDNAContactSection, "section")
        dna_group = _chain_group(self.dna_chain_group, "dna_chain_group")
        protein_group = _chain_group(
            self.protein_chain_group,
            "protein_chain_group",
        )
        if not all(
            isinstance(item, FoldXDNAResidueAddress) for item in self.dna_residues
        ):
            raise DomainValidationError(
                "dna_residues must contain FoldXDNAResidueAddress records"
            )
        if not all(
            isinstance(item, FoldXProteinResidueAddress)
            for item in self.protein_residues
        ):
            raise DomainValidationError(
                "protein_residues must contain FoldXProteinResidueAddress records"
            )
        _unique_ids(
            (item.address_id for item in self.dna_residues),
            "DNA residue address",
        )
        _unique_ids(
            (item.address_id for item in self.protein_residues),
            "protein residue address",
        )
        if any(item.chain_id not in dna_group for item in self.dna_residues):
            raise DomainValidationError(
                "DNAContact DNA residue lies outside the declared DNA chain group"
            )
        if any(
            item.chain_id not in protein_group for item in self.protein_residues
        ):
            raise DomainValidationError(
                "DNAContact protein residue lies outside the declared protein "
                "chain group"
            )
        object.__setattr__(self, "section", section)
        object.__setattr__(self, "dna_chain_group", dna_group)
        object.__setattr__(self, "protein_chain_group", protein_group)
        object.__setattr__(
            self,
            "section_id",
            stable_identifier(
                "fxdcsec",
                section.value,
                dna_group,
                protein_group,
                tuple(item.address_id for item in self.dna_residues),
                tuple(item.address_id for item in self.protein_residues),
            ),
        )


@dataclass(frozen=True, slots=True)
class ParsedFoldXDNAContactOutput(JsonRecordMixin):
    """Complete parsed FoldX DNAContact output for one coordinate state."""

    coordinate_state: FoldXDNAContactCoordinateState
    source_file_name: str
    source_sha256: str
    structure_reference: str
    sections: tuple[FoldXDNAContactSectionResult, ...]
    output_id: str = field(init=False)

    def __post_init__(self) -> None:
        state = coerce_enum(
            self.coordinate_state,
            FoldXDNAContactCoordinateState,
            "coordinate_state",
        )
        file_name = require_nonempty(self.source_file_name, "source_file_name")
        if "/" in file_name or "\\" in file_name:
            raise DomainValidationError("source_file_name must be a base name")
        source_sha = validate_sha256(self.source_sha256, "source_sha256")
        structure_reference = require_nonempty(
            self.structure_reference,
            "structure_reference",
        )
        if not all(
            isinstance(item, FoldXDNAContactSectionResult) for item in self.sections
        ):
            raise DomainValidationError(
                "sections must contain FoldXDNAContactSectionResult records"
            )
        expected = tuple(FoldXDNAContactSection)
        observed = tuple(item.section for item in self.sections)
        if observed != expected:
            raise DomainValidationError(
                "DNAContact output sections are missing, duplicated, or out of order"
            )
        dna_groups = {item.dna_chain_group for item in self.sections}
        protein_groups = {item.protein_chain_group for item in self.sections}
        if len(dna_groups) != 1 or len(protein_groups) != 1:
            raise DomainValidationError(
                "DNAContact chain groups must remain constant across sections"
            )
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "source_file_name", file_name)
        object.__setattr__(self, "source_sha256", source_sha)
        object.__setattr__(self, "structure_reference", structure_reference)
        object.__setattr__(
            self,
            "output_id",
            stable_identifier("fxdcout", state.value, source_sha),
        )

    @property
    def all_contacts(self) -> FoldXDNAContactSectionResult:
        return self.sections[0]


@dataclass(frozen=True, slots=True)
class FoldXContactMappedResidue(JsonRecordMixin):
    """One FoldX-reported residue mapped back to a reviewed COMAVI view."""

    coordinate_state: FoldXDNAContactCoordinateState
    section: FoldXDNAContactSection
    polymer_kind: str
    token: str
    address_id: str
    chain_id: str
    residue_number: int
    insertion_code: str | None
    residue_symbol: str
    assembly_component_id: str
    exported_residue_id: str
    target_component: bool
    required_residue: bool
    protein_accession: str | None = None
    reference_position: int | None = None
    reference_amino_acid: str | None = None
    mapped_residue_id: str = field(init=False)

    def __post_init__(self) -> None:
        state = coerce_enum(
            self.coordinate_state,
            FoldXDNAContactCoordinateState,
            "coordinate_state",
        )
        section = coerce_enum(self.section, FoldXDNAContactSection, "section")
        kind = require_nonempty(self.polymer_kind, "polymer_kind").lower()
        if kind not in {"protein", "dna"}:
            raise DomainValidationError("polymer_kind must be protein or dna")
        token = require_nonempty(self.token, "token")
        address_id = require_nonempty(self.address_id, "address_id")
        chain_id = _chain(self.chain_id, "chain_id")
        residue_number = _integer(self.residue_number, "residue_number")
        insertion = _insertion(self.insertion_code)
        symbol = require_nonempty(self.residue_symbol, "residue_symbol").upper()
        if kind == "protein" and symbol not in _CANONICAL_AA:
            raise DomainValidationError("protein residue symbol must be canonical")
        if kind == "dna" and symbol not in _DNA_BASES:
            raise DomainValidationError("DNA residue symbol must be canonical")
        component_id = require_nonempty(
            self.assembly_component_id,
            "assembly_component_id",
        )
        exported_id = require_nonempty(
            self.exported_residue_id,
            "exported_residue_id",
        )
        if not isinstance(self.target_component, bool):
            raise DomainValidationError("target_component must be boolean")
        if not isinstance(self.required_residue, bool):
            raise DomainValidationError("required_residue must be boolean")
        accession = _optional_text(self.protein_accession, "protein_accession")
        reference_aa = _optional_text(
            self.reference_amino_acid,
            "reference_amino_acid",
        )
        if reference_aa is not None:
            reference_aa = reference_aa.upper()
            if reference_aa not in _CANONICAL_AA:
                raise DomainValidationError(
                    "reference_amino_acid must be canonical"
                )
        if self.reference_position is not None:
            _positive_integer(self.reference_position, "reference_position")
        if kind == "dna" and any(
            item is not None
            for item in (accession, self.reference_position, reference_aa)
        ):
            raise DomainValidationError(
                "DNA mapped residues cannot carry protein reference identity"
            )
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "section", section)
        object.__setattr__(self, "polymer_kind", kind)
        object.__setattr__(self, "token", token)
        object.__setattr__(self, "address_id", address_id)
        object.__setattr__(self, "chain_id", chain_id)
        object.__setattr__(self, "residue_number", residue_number)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(self, "residue_symbol", symbol)
        object.__setattr__(self, "assembly_component_id", component_id)
        object.__setattr__(self, "exported_residue_id", exported_id)
        object.__setattr__(self, "protein_accession", accession)
        object.__setattr__(self, "reference_amino_acid", reference_aa)
        object.__setattr__(
            self,
            "mapped_residue_id",
            stable_identifier(
                "fxdcmap",
                state.value,
                section.value,
                kind,
                address_id,
                component_id,
                exported_id,
            ),
        )


@dataclass(frozen=True, slots=True)
class FoldXGeometrySetComparison(JsonRecordMixin):
    """Residue-set comparison between DNAContact and independent geometry."""

    coordinate_state: FoldXDNAContactCoordinateState
    scope: FoldXDNAContactScope
    foldx_residue_count: int
    geometry_residue_count: int
    intersection_count: int
    foldx_only_ids: tuple[str, ...]
    geometry_only_ids: tuple[str, ...]
    foldx_support_fraction: float | None
    geometry_coverage_fraction: float | None
    jaccard_fraction: float | None
    comparison_id: str = field(init=False)

    def __post_init__(self) -> None:
        state = coerce_enum(
            self.coordinate_state,
            FoldXDNAContactCoordinateState,
            "coordinate_state",
        )
        scope = coerce_enum(self.scope, FoldXDNAContactScope, "scope")
        for field_name in (
            "foldx_residue_count",
            "geometry_residue_count",
            "intersection_count",
        ):
            _nonnegative_integer(getattr(self, field_name), field_name)
        if self.intersection_count > min(
            self.foldx_residue_count,
            self.geometry_residue_count,
        ):
            raise DomainValidationError(
                "intersection_count exceeds one or both set sizes"
            )
        foldx_only = _unique_text_tuple(self.foldx_only_ids, "foldx_only_ids")
        geometry_only = _unique_text_tuple(
            self.geometry_only_ids,
            "geometry_only_ids",
        )
        if len(foldx_only) != self.foldx_residue_count - self.intersection_count:
            raise DomainValidationError("foldx_only_ids disagree with set counts")
        if len(geometry_only) != self.geometry_residue_count - self.intersection_count:
            raise DomainValidationError("geometry_only_ids disagree with set counts")
        for field_name in (
            "foldx_support_fraction",
            "geometry_coverage_fraction",
            "jaccard_fraction",
        ):
            value = getattr(self, field_name)
            if value is not None:
                number = float(value)
                if not math.isfinite(number) or not 0 <= number <= 1:
                    raise DomainValidationError(
                        f"{field_name} must be between zero and one"
                    )
                object.__setattr__(self, field_name, number)
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "scope", scope)
        object.__setattr__(self, "foldx_only_ids", foldx_only)
        object.__setattr__(self, "geometry_only_ids", geometry_only)
        object.__setattr__(
            self,
            "comparison_id",
            stable_identifier(
                "fxdccomp",
                state.value,
                scope.value,
                self.foldx_residue_count,
                self.geometry_residue_count,
                self.intersection_count,
                foldx_only,
                geometry_only,
            ),
        )


@dataclass(frozen=True, slots=True)
class FoldXContactCoordinateSensitivity(JsonRecordMixin):
    """Raw-versus-repaired contact-set sensitivity."""

    scope: FoldXDNAContactScope
    prepared_count: int
    repaired_count: int
    intersection_count: int
    prepared_only_ids: tuple[str, ...]
    repaired_only_ids: tuple[str, ...]
    jaccard_fraction: float | None
    sensitivity_id: str = field(init=False)

    def __post_init__(self) -> None:
        scope = coerce_enum(self.scope, FoldXDNAContactScope, "scope")
        for field_name in (
            "prepared_count",
            "repaired_count",
            "intersection_count",
        ):
            _nonnegative_integer(getattr(self, field_name), field_name)
        if self.intersection_count > min(self.prepared_count, self.repaired_count):
            raise DomainValidationError(
                "intersection_count exceeds prepared or repaired set size"
            )
        prepared_only = _unique_text_tuple(
            self.prepared_only_ids,
            "prepared_only_ids",
        )
        repaired_only = _unique_text_tuple(
            self.repaired_only_ids,
            "repaired_only_ids",
        )
        if len(prepared_only) != self.prepared_count - self.intersection_count:
            raise DomainValidationError(
                "prepared_only_ids disagree with set counts"
            )
        if len(repaired_only) != self.repaired_count - self.intersection_count:
            raise DomainValidationError(
                "repaired_only_ids disagree with set counts"
            )
        jaccard = self.jaccard_fraction
        if jaccard is not None:
            jaccard = float(jaccard)
            if not math.isfinite(jaccard) or not 0 <= jaccard <= 1:
                raise DomainValidationError(
                    "jaccard_fraction must be between zero and one"
                )
        object.__setattr__(self, "scope", scope)
        object.__setattr__(self, "prepared_only_ids", prepared_only)
        object.__setattr__(self, "repaired_only_ids", repaired_only)
        object.__setattr__(self, "jaccard_fraction", jaccard)
        object.__setattr__(
            self,
            "sensitivity_id",
            stable_identifier(
                "fxdcsens",
                scope.value,
                self.prepared_count,
                self.repaired_count,
                self.intersection_count,
                prepared_only,
                repaired_only,
            ),
        )


@dataclass(frozen=True, slots=True)
class FoldXRepairCoordinateSummary(JsonRecordMixin):
    """Matched-atom coordinate changes introduced by FoldX RepairPDB."""

    matched_protein_atom_count: int
    matched_dna_atom_count: int
    added_protein_atom_count: int
    removed_protein_atom_count: int
    added_dna_atom_count: int
    removed_dna_atom_count: int
    protein_rms_displacement_angstrom: float
    protein_mean_displacement_angstrom: float
    protein_max_displacement_angstrom: float
    target_rms_displacement_angstrom: float
    target_mean_displacement_angstrom: float
    target_max_displacement_angstrom: float
    dna_rms_displacement_angstrom: float
    dna_mean_displacement_angstrom: float
    dna_max_displacement_angstrom: float

    def __post_init__(self) -> None:
        for field_name in (
            "matched_protein_atom_count",
            "matched_dna_atom_count",
            "added_protein_atom_count",
            "removed_protein_atom_count",
            "added_dna_atom_count",
            "removed_dna_atom_count",
        ):
            _nonnegative_integer(getattr(self, field_name), field_name)
        for field_name in (
            "protein_rms_displacement_angstrom",
            "protein_mean_displacement_angstrom",
            "protein_max_displacement_angstrom",
            "target_rms_displacement_angstrom",
            "target_mean_displacement_angstrom",
            "target_max_displacement_angstrom",
            "dna_rms_displacement_angstrom",
            "dna_mean_displacement_angstrom",
            "dna_max_displacement_angstrom",
        ):
            value = float(getattr(self, field_name))
            if not math.isfinite(value) or value < 0:
                raise DomainValidationError(
                    f"{field_name} must be finite and nonnegative"
                )
            object.__setattr__(self, field_name, value)


@dataclass(frozen=True, slots=True)
class RequiredResidueContactEvidence(JsonRecordMixin):
    """Joint evidence for one reviewed variant residue."""

    exported_residue_id: str
    assembly_component_id: str
    protein_accession: str
    reference_position: int
    reference_amino_acid: str
    chain_id: str
    residue_number: int
    insertion_code: str | None
    prepared_minimum_distance_angstrom: float
    repaired_minimum_distance_angstrom: float
    prepared_geometry_direct: bool
    repaired_geometry_direct: bool
    prepared_foldx_contact: bool
    repaired_foldx_contact: bool
    prepared_conclusion: RequiredResidueContactConclusion
    repaired_conclusion: RequiredResidueContactConclusion
    evidence_id: str = field(init=False)

    def __post_init__(self) -> None:
        exported_id = require_nonempty(
            self.exported_residue_id,
            "exported_residue_id",
        )
        component_id = require_nonempty(
            self.assembly_component_id,
            "assembly_component_id",
        )
        accession = require_nonempty(self.protein_accession, "protein_accession")
        _positive_integer(self.reference_position, "reference_position")
        amino_acid = require_nonempty(
            self.reference_amino_acid,
            "reference_amino_acid",
        ).upper()
        if amino_acid not in _CANONICAL_AA:
            raise DomainValidationError(
                "reference_amino_acid must be canonical"
            )
        chain_id = _chain(self.chain_id, "chain_id")
        residue_number = _integer(self.residue_number, "residue_number")
        insertion = _insertion(self.insertion_code)
        prepared_distance = _nonnegative_number(
            self.prepared_minimum_distance_angstrom,
            "prepared_minimum_distance_angstrom",
        )
        repaired_distance = _nonnegative_number(
            self.repaired_minimum_distance_angstrom,
            "repaired_minimum_distance_angstrom",
        )
        for field_name in (
            "prepared_geometry_direct",
            "repaired_geometry_direct",
            "prepared_foldx_contact",
            "repaired_foldx_contact",
        ):
            if not isinstance(getattr(self, field_name), bool):
                raise DomainValidationError(f"{field_name} must be boolean")
        prepared_conclusion = coerce_enum(
            self.prepared_conclusion,
            RequiredResidueContactConclusion,
            "prepared_conclusion",
        )
        repaired_conclusion = coerce_enum(
            self.repaired_conclusion,
            RequiredResidueContactConclusion,
            "repaired_conclusion",
        )
        if prepared_conclusion is not contact_conclusion(
            self.prepared_geometry_direct,
            self.prepared_foldx_contact,
        ):
            raise DomainValidationError(
                "prepared_conclusion disagrees with contact indicators"
            )
        if repaired_conclusion is not contact_conclusion(
            self.repaired_geometry_direct,
            self.repaired_foldx_contact,
        ):
            raise DomainValidationError(
                "repaired_conclusion disagrees with contact indicators"
            )
        object.__setattr__(self, "exported_residue_id", exported_id)
        object.__setattr__(self, "assembly_component_id", component_id)
        object.__setattr__(self, "protein_accession", accession)
        object.__setattr__(self, "reference_amino_acid", amino_acid)
        object.__setattr__(self, "chain_id", chain_id)
        object.__setattr__(self, "residue_number", residue_number)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(
            self,
            "prepared_minimum_distance_angstrom",
            prepared_distance,
        )
        object.__setattr__(
            self,
            "repaired_minimum_distance_angstrom",
            repaired_distance,
        )
        object.__setattr__(self, "prepared_conclusion", prepared_conclusion)
        object.__setattr__(self, "repaired_conclusion", repaired_conclusion)
        object.__setattr__(
            self,
            "evidence_id",
            stable_identifier(
                "fxdcreq",
                exported_id,
                prepared_distance,
                repaired_distance,
                prepared_conclusion.value,
                repaired_conclusion.value,
            ),
        )


@dataclass(frozen=True, slots=True)
class FoldXDNAContactIssue(JsonRecordMixin):
    """One structured capture, parsing, mapping, or comparison finding."""

    severity: StructureIssueSeverity
    code: str
    message: str
    coordinate_state: FoldXDNAContactCoordinateState | None = None
    relative_path: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "issue code must contain lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        state = self.coordinate_state
        if state is not None:
            state = coerce_enum(
                state,
                FoldXDNAContactCoordinateState,
                "coordinate_state",
            )
        relative = _optional_text(self.relative_path, "relative_path")
        if relative is not None and (
            relative.startswith("/") or ".." in relative.split("/")
        ):
            raise DomainValidationError("relative_path must be a safe relative path")
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "relative_path", relative)


@dataclass(frozen=True, slots=True)
class FoldXDNAContactCaptureResult(JsonRecordMixin):
    """Canonical verification and comparison report for one capture."""

    capture_id: str
    engine_version: str
    schema_version: int
    specification: str
    capture_scope: str
    foldx_binary_name: str
    foldx_binary_sha256: str
    analysis_view_manifest_sha256: str
    geometry_manifest_sha256: str
    view_id: str
    target_component_id: str
    direct_contact_cutoff_angstrom: float
    primary_coordinate_state: FoldXDNAContactCoordinateState
    parsed_outputs: tuple[ParsedFoldXDNAContactOutput, ...]
    mapped_residue_count: int
    comparisons: tuple[FoldXGeometrySetComparison, ...]
    coordinate_sensitivities: tuple[FoldXContactCoordinateSensitivity, ...]
    repair_summary: FoldXRepairCoordinateSummary
    required_residue_evidence: tuple[RequiredResidueContactEvidence, ...]
    issues: tuple[FoldXDNAContactIssue, ...]
    checksum_count: int
    result_id: str = field(init=False)

    def __post_init__(self) -> None:
        capture_id = require_nonempty(self.capture_id, "capture_id")
        engine_version = require_nonempty(self.engine_version, "engine_version")
        _positive_integer(self.schema_version, "schema_version")
        specification = require_nonempty(self.specification, "specification")
        capture_scope = require_nonempty(self.capture_scope, "capture_scope")
        binary_name = require_nonempty(self.foldx_binary_name, "foldx_binary_name")
        if "/" in binary_name or "\\" in binary_name:
            raise DomainValidationError("foldx_binary_name must be a base name")
        binary_sha = validate_sha256(
            self.foldx_binary_sha256,
            "foldx_binary_sha256",
        )
        view_manifest_sha = validate_sha256(
            self.analysis_view_manifest_sha256,
            "analysis_view_manifest_sha256",
        )
        geometry_manifest_sha = validate_sha256(
            self.geometry_manifest_sha256,
            "geometry_manifest_sha256",
        )
        view_id = require_nonempty(self.view_id, "view_id")
        target_id = require_nonempty(
            self.target_component_id,
            "target_component_id",
        )
        cutoff = _positive_number(
            self.direct_contact_cutoff_angstrom,
            "direct_contact_cutoff_angstrom",
        )
        primary_state = coerce_enum(
            self.primary_coordinate_state,
            FoldXDNAContactCoordinateState,
            "primary_coordinate_state",
        )
        if tuple(item.coordinate_state for item in self.parsed_outputs) != (
            FoldXDNAContactCoordinateState.PREPARED,
            FoldXDNAContactCoordinateState.REPAIRED,
        ):
            raise DomainValidationError(
                "parsed_outputs must contain prepared then repaired outputs"
            )
        _nonnegative_integer(self.mapped_residue_count, "mapped_residue_count")
        expected_comparisons = {
            (state, scope)
            for state in FoldXDNAContactCoordinateState
            for scope in FoldXDNAContactScope
        }
        observed_comparisons = {
            (item.coordinate_state, item.scope) for item in self.comparisons
        }
        if observed_comparisons != expected_comparisons:
            raise DomainValidationError(
                "comparisons must cover every coordinate-state and scope pair"
            )
        if {item.scope for item in self.coordinate_sensitivities} != set(
            FoldXDNAContactScope
        ):
            raise DomainValidationError(
                "coordinate_sensitivities must cover every scope"
            )
        if not isinstance(self.repair_summary, FoldXRepairCoordinateSummary):
            raise DomainValidationError(
                "repair_summary must be FoldXRepairCoordinateSummary"
            )
        if not all(
            isinstance(item, RequiredResidueContactEvidence)
            for item in self.required_residue_evidence
        ):
            raise DomainValidationError(
                "required_residue_evidence contains an invalid record"
            )
        if not all(isinstance(item, FoldXDNAContactIssue) for item in self.issues):
            raise DomainValidationError("issues contain an invalid record")
        _nonnegative_integer(self.checksum_count, "checksum_count")
        object.__setattr__(self, "capture_id", capture_id)
        object.__setattr__(self, "engine_version", engine_version)
        object.__setattr__(self, "specification", specification)
        object.__setattr__(self, "capture_scope", capture_scope)
        object.__setattr__(self, "foldx_binary_name", binary_name)
        object.__setattr__(self, "foldx_binary_sha256", binary_sha)
        object.__setattr__(
            self,
            "analysis_view_manifest_sha256",
            view_manifest_sha,
        )
        object.__setattr__(self, "geometry_manifest_sha256", geometry_manifest_sha)
        object.__setattr__(self, "view_id", view_id)
        object.__setattr__(self, "target_component_id", target_id)
        object.__setattr__(self, "direct_contact_cutoff_angstrom", cutoff)
        object.__setattr__(self, "primary_coordinate_state", primary_state)
        object.__setattr__(
            self,
            "result_id",
            stable_identifier(
                "fxdcreport",
                capture_id,
                view_manifest_sha,
                geometry_manifest_sha,
                binary_sha,
                cutoff,
            ),
        )

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is StructureIssueSeverity.ERROR for item in self.issues
        )

    def summary(self) -> dict[str, object]:
        counts = {
            severity.value: sum(item.severity is severity for item in self.issues)
            for severity in StructureIssueSeverity
        }
        status = (
            "blocked"
            if counts[StructureIssueSeverity.ERROR.value]
            else (
                "review_required"
                if counts[StructureIssueSeverity.WARNING.value]
                else "complete"
            )
        )
        target_sensitivity = next(
            item
            for item in self.coordinate_sensitivities
            if item.scope is FoldXDNAContactScope.TARGET_PROTEIN
        )
        return {
            "result_id": self.result_id,
            "capture_id": self.capture_id,
            "status": status,
            "view_id": self.view_id,
            "target_component_id": self.target_component_id,
            "foldx_binary_sha256": self.foldx_binary_sha256,
            "mapped_residue_count": self.mapped_residue_count,
            "primary_coordinate_state": self.primary_coordinate_state.value,
            "required_residue_count": len(self.required_residue_evidence),
            "target_prepared_contact_count": target_sensitivity.prepared_count,
            "target_repaired_contact_count": target_sensitivity.repaired_count,
            "target_raw_repaired_jaccard": target_sensitivity.jaccard_fraction,
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
            "specification": self.specification,
        }


@dataclass(frozen=True, slots=True)
class FoldXDNAContactCaptureBundle:
    """Complete in-memory FoldX DNAContact verification bundle."""

    result: FoldXDNAContactCaptureResult
    mapped_residues: tuple[FoldXContactMappedResidue, ...]

    def __post_init__(self) -> None:
        if len(self.mapped_residues) != self.result.mapped_residue_count:
            raise DomainValidationError(
                "mapped_residue_count disagrees with mapped_residues"
            )
        _unique_ids(
            (item.mapped_residue_id for item in self.mapped_residues),
            "mapped_residue_id",
        )


@dataclass(frozen=True, slots=True)
class FoldXDNAContactVerificationOutcome:
    """Location and summary of a written DNAContact verification bundle."""

    output_directory: str
    summary: dict[str, object]


def contact_conclusion(
    geometry_direct: bool,
    foldx_contact: bool,
) -> RequiredResidueContactConclusion:
    if geometry_direct and foldx_contact:
        return RequiredResidueContactConclusion.CONCORDANT_DIRECT
    if geometry_direct:
        return RequiredResidueContactConclusion.GEOMETRY_ONLY_DIRECT
    if foldx_contact:
        return RequiredResidueContactConclusion.FOLDX_ONLY_CONTACT
    return RequiredResidueContactConclusion.CONCORDANT_NONCONTACT


def _chain(value: str, field_name: str) -> str:
    cleaned = require_nonempty(str(value), field_name)
    if not _CHAIN_RE.fullmatch(cleaned):
        raise DomainValidationError(f"{field_name} must be one alphanumeric character")
    return cleaned


def _chain_group(value: str, field_name: str) -> str:
    cleaned = require_nonempty(str(value), field_name)
    if any(not _CHAIN_RE.fullmatch(item) for item in cleaned):
        raise DomainValidationError(
            f"{field_name} must contain only one-character alphanumeric chain IDs"
        )
    if len(set(cleaned)) != len(cleaned):
        raise DomainValidationError(f"{field_name} contains duplicate chain IDs")
    return cleaned


def _insertion(value: str | None) -> str | None:
    if value is None:
        return None
    cleaned = str(value).strip()
    if not cleaned:
        return None
    if not _INSERTION_RE.fullmatch(cleaned):
        raise DomainValidationError(
            "insertion_code must be one alphanumeric character"
        )
    return cleaned


def _integer(value: int, field_name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise DomainValidationError(f"{field_name} must be an integer")
    return value


def _positive_integer(value: int, field_name: str) -> int:
    number = _integer(value, field_name)
    if number <= 0:
        raise DomainValidationError(f"{field_name} must be positive")
    return number


def _nonnegative_integer(value: int, field_name: str) -> int:
    number = _integer(value, field_name)
    if number < 0:
        raise DomainValidationError(f"{field_name} cannot be negative")
    return number


def _positive_number(value: float, field_name: str) -> float:
    if isinstance(value, bool):
        raise DomainValidationError(f"{field_name} must be numeric")
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise DomainValidationError(f"{field_name} must be finite and positive")
    return number


def _nonnegative_number(value: float, field_name: str) -> float:
    if isinstance(value, bool):
        raise DomainValidationError(f"{field_name} must be numeric")
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise DomainValidationError(f"{field_name} must be finite and nonnegative")
    return number


def _optional_text(value: str | None, field_name: str) -> str | None:
    if value is None:
        return None
    cleaned = str(value).strip()
    if not cleaned:
        raise DomainValidationError(f"{field_name} cannot be blank when present")
    return cleaned


def _unique_text_tuple(values: tuple[str, ...], field_name: str) -> tuple[str, ...]:
    cleaned = tuple(require_nonempty(str(value), field_name) for value in values)
    if len(set(cleaned)) != len(cleaned):
        raise DomainValidationError(f"{field_name} must contain unique values")
    return cleaned


def _unique_ids(values: object, field_name: str) -> None:
    identifiers = tuple(values)
    if len(set(identifiers)) != len(identifiers):
        raise DomainValidationError(f"{field_name} values must be unique")
