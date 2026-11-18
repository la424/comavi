"""Explicit analysis-view preparation records for COMAVI v8."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from enum import Enum

from ..domain import (
    AnalysisAxis,
    AnalysisView,
    PartnerGroup,
    PolymerType,
    QualityStatus,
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
from .models import StructureIssueSeverity

_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_CHAIN_ID_RE = re.compile(r"^[A-Za-z0-9]$")
_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


class AltlocPolicy(str, Enum):
    """Deterministic alternate-conformer selection policies."""

    HIGHEST_RESIDUE_OCCUPANCY = "highest_residue_occupancy"


@dataclass(frozen=True, slots=True)
class RequiredReferenceResidue(JsonRecordMixin):
    """A reference residue that must map exactly before view export."""

    assembly_component_id: str
    protein_accession: SequenceAccession
    reference_position: int
    expected_amino_acid: str
    label: str | None = None
    requirement_id: str = field(init=False)

    def __post_init__(self) -> None:
        component_id = require_nonempty(
            self.assembly_component_id, "assembly_component_id"
        )
        if self.reference_position <= 0:
            raise DomainValidationError("reference_position must be positive")
        amino_acid = require_nonempty(
            self.expected_amino_acid, "expected_amino_acid"
        ).upper()
        if amino_acid not in _CANONICAL_AA:
            raise DomainValidationError(
                "expected_amino_acid must be a canonical one-letter code"
            )
        label = self.label.strip() if self.label else None
        object.__setattr__(self, "assembly_component_id", component_id)
        object.__setattr__(self, "expected_amino_acid", amino_acid)
        object.__setattr__(self, "label", label)
        object.__setattr__(
            self,
            "requirement_id",
            stable_identifier(
                "reqres",
                component_id,
                self.protein_accession.display,
                self.reference_position,
                amino_acid,
                label,
            ),
        )


@dataclass(frozen=True, slots=True)
class AnalysisViewSpecification(JsonRecordMixin):
    """User-reviewed declaration of one FoldX-facing structural view."""

    name: str
    included_component_ids: tuple[str, ...]
    supported_axes: frozenset[AnalysisAxis]
    target_component_id: str | None = None
    partner_groups: tuple[PartnerGroup, ...] = ()
    nucleic_acid_component_ids: tuple[str, ...] = ()
    retained_nonpolymer_ids: tuple[str, ...] = ()
    required_reference_residues: tuple[RequiredReferenceResidue, ...] = ()
    altloc_policy: AltlocPolicy = AltlocPolicy.HIGHEST_RESIDUE_OCCUPANCY
    require_all_protein_mappings: bool = True
    notes: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        name = require_nonempty(self.name, "name")
        components = tuple(
            require_nonempty(item, "included_component_id")
            for item in self.included_component_ids
        )
        if not components:
            raise DomainValidationError(
                "analysis-view specification requires included components"
            )
        if len(set(components)) != len(components):
            raise DomainValidationError(
                "included_component_ids must not contain duplicates"
            )
        axes = frozenset(
            coerce_enum(item, AnalysisAxis, "supported_axes")
            for item in self.supported_axes
        )
        if not axes:
            raise DomainValidationError("supported_axes must not be empty")
        target = (
            require_nonempty(self.target_component_id, "target_component_id")
            if self.target_component_id is not None
            else None
        )
        if target is not None and target not in components:
            raise DomainValidationError(
                "target_component_id must be present in included_component_ids"
            )
        nucleic_acids = tuple(
            require_nonempty(item, "nucleic_acid_component_id")
            for item in self.nucleic_acid_component_ids
        )
        retained = tuple(
            require_nonempty(item, "retained_nonpolymer_id")
            for item in self.retained_nonpolymer_ids
        )
        for field_name, values in (
            ("nucleic_acid_component_ids", nucleic_acids),
            ("retained_nonpolymer_ids", retained),
        ):
            if len(set(values)) != len(values):
                raise DomainValidationError(f"{field_name} must not contain duplicates")
            missing = set(values) - set(components)
            if missing:
                raise DomainValidationError(
                    f"{field_name} contains components outside the view: "
                    + ", ".join(sorted(missing))
                )
        requirements = tuple(self.required_reference_residues)
        requirement_ids = [item.requirement_id for item in requirements]
        if len(set(requirement_ids)) != len(requirement_ids):
            raise DomainValidationError(
                "required_reference_residues must not contain duplicates"
            )
        missing_required = {
            item.assembly_component_id for item in requirements
        } - set(components)
        if missing_required:
            raise DomainValidationError(
                "required residues refer to components outside the view: "
                + ", ".join(sorted(missing_required))
            )
        altloc = coerce_enum(self.altloc_policy, AltlocPolicy, "altloc_policy")
        notes = tuple(require_nonempty(item, "note") for item in self.notes)
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "included_component_ids", components)
        object.__setattr__(self, "supported_axes", axes)
        object.__setattr__(self, "target_component_id", target)
        object.__setattr__(self, "nucleic_acid_component_ids", nucleic_acids)
        object.__setattr__(self, "retained_nonpolymer_ids", retained)
        object.__setattr__(self, "required_reference_residues", requirements)
        object.__setattr__(self, "altloc_policy", altloc)
        object.__setattr__(self, "notes", notes)

    def build_analysis_view(self, structure_id: str) -> AnalysisView:
        return AnalysisView(
            structure_id=structure_id,
            name=self.name,
            included_component_ids=self.included_component_ids,
            supported_axes=self.supported_axes,
            target_component_id=self.target_component_id,
            partner_groups=self.partner_groups,
            nucleic_acid_component_ids=self.nucleic_acid_component_ids,
            retained_nonpolymer_ids=self.retained_nonpolymer_ids,
        )


@dataclass(frozen=True, slots=True)
class ViewPreparationIssue(JsonRecordMixin):
    """One machine-readable view-preparation observation."""

    severity: StructureIssueSeverity
    code: str
    message: str
    assembly_component_id: str | None = None
    observed_residue_id: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "view issue code must begin with a lowercase letter and contain "
                "only lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        component = (
            require_nonempty(self.assembly_component_id, "assembly_component_id")
            if self.assembly_component_id is not None
            else None
        )
        residue = (
            require_nonempty(self.observed_residue_id, "observed_residue_id")
            if self.observed_residue_id is not None
            else None
        )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "assembly_component_id", component)
        object.__setattr__(self, "observed_residue_id", residue)


@dataclass(frozen=True, slots=True)
class FoldXChainAssignment(JsonRecordMixin):
    """Reversible map from a realized component to a one-character PDB chain."""

    assembly_component_id: str
    source_component_id: str
    source_asym_id: str
    operator_ids: tuple[str, ...]
    polymer_type: PolymerType
    foldx_chain_id: str
    chain_order: int
    chain_assignment_id: str = field(init=False)

    def __post_init__(self) -> None:
        assembly_component_id = require_nonempty(
            self.assembly_component_id, "assembly_component_id"
        )
        source_component_id = require_nonempty(
            self.source_component_id, "source_component_id"
        )
        source_asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        operator_ids = tuple(
            require_nonempty(item, "operator_id") for item in self.operator_ids
        )
        polymer_type = coerce_enum(self.polymer_type, PolymerType, "polymer_type")
        chain_id = require_nonempty(self.foldx_chain_id, "foldx_chain_id")
        if not _CHAIN_ID_RE.fullmatch(chain_id):
            raise DomainValidationError(
                "foldx_chain_id must be one alphanumeric character"
            )
        if self.chain_order <= 0:
            raise DomainValidationError("chain_order must be positive")
        object.__setattr__(self, "assembly_component_id", assembly_component_id)
        object.__setattr__(self, "source_component_id", source_component_id)
        object.__setattr__(self, "source_asym_id", source_asym_id)
        object.__setattr__(self, "operator_ids", operator_ids)
        object.__setattr__(self, "polymer_type", polymer_type)
        object.__setattr__(self, "foldx_chain_id", chain_id)
        object.__setattr__(
            self,
            "chain_assignment_id",
            stable_identifier(
                "chain",
                assembly_component_id,
                source_component_id,
                source_asym_id,
                *operator_ids,
                polymer_type.value,
                chain_id,
                self.chain_order,
            ),
        )


@dataclass(frozen=True, slots=True)
class AltlocSelection(JsonRecordMixin):
    """Deterministic alternate-conformer decision for one exported residue."""

    assembly_component_id: str
    residue_key: str
    candidate_altloc_ids: tuple[str, ...]
    selected_altloc_id: str | None
    retained_atom_count: int
    discarded_atom_count: int
    policy: AltlocPolicy
    selection_id: str = field(init=False)

    def __post_init__(self) -> None:
        component = require_nonempty(
            self.assembly_component_id, "assembly_component_id"
        )
        residue_key = require_nonempty(self.residue_key, "residue_key")
        candidates = tuple(
            require_nonempty(item, "candidate_altloc_id")
            for item in self.candidate_altloc_ids
        )
        if len(set(candidates)) != len(candidates):
            raise DomainValidationError("candidate_altloc_ids must be unique")
        selected = (
            require_nonempty(self.selected_altloc_id, "selected_altloc_id")
            if self.selected_altloc_id is not None
            else None
        )
        if selected is not None and selected not in candidates:
            raise DomainValidationError(
                "selected_altloc_id must be present in candidate_altloc_ids"
            )
        if self.retained_atom_count <= 0 or self.discarded_atom_count < 0:
            raise DomainValidationError("altloc atom counts are invalid")
        policy = coerce_enum(self.policy, AltlocPolicy, "policy")
        object.__setattr__(self, "assembly_component_id", component)
        object.__setattr__(self, "residue_key", residue_key)
        object.__setattr__(self, "candidate_altloc_ids", candidates)
        object.__setattr__(self, "selected_altloc_id", selected)
        object.__setattr__(self, "policy", policy)
        object.__setattr__(
            self,
            "selection_id",
            stable_identifier(
                "altloc",
                component,
                residue_key,
                *candidates,
                selected,
                self.retained_atom_count,
                self.discarded_atom_count,
                policy.value,
            ),
        )


@dataclass(frozen=True, slots=True)
class ExportedResidue(JsonRecordMixin):
    """Map a source residue to its deterministic PDB address in one view."""

    assembly_component_id: str
    source_component_id: str
    observed_residue_id: str | None
    residue_name: str
    foldx_chain_id: str
    pdb_residue_number: int
    insertion_code: str | None
    numbering_source: str
    protein_accession: SequenceAccession | None = None
    reference_position: int | None = None
    reference_amino_acid: str | None = None
    exported_residue_id: str = field(init=False)

    def __post_init__(self) -> None:
        assembly_component = require_nonempty(
            self.assembly_component_id, "assembly_component_id"
        )
        source_component = require_nonempty(
            self.source_component_id, "source_component_id"
        )
        observed = (
            require_nonempty(self.observed_residue_id, "observed_residue_id")
            if self.observed_residue_id is not None
            else None
        )
        residue_name = require_nonempty(self.residue_name, "residue_name").upper()
        if len(residue_name) > 3:
            raise DomainValidationError("PDB residue_name cannot exceed three characters")
        chain_id = require_nonempty(self.foldx_chain_id, "foldx_chain_id")
        if not _CHAIN_ID_RE.fullmatch(chain_id):
            raise DomainValidationError("foldx_chain_id must be alphanumeric")
        if self.pdb_residue_number < -999 or self.pdb_residue_number > 9999:
            raise DomainValidationError(
                "pdb_residue_number must fit the four-column legacy PDB field"
            )
        insertion = self.insertion_code.strip() if self.insertion_code else None
        if insertion is not None and len(insertion) != 1:
            raise DomainValidationError("insertion_code must be one character")
        numbering_source = require_nonempty(self.numbering_source, "numbering_source")
        if self.reference_position is not None and self.reference_position <= 0:
            raise DomainValidationError("reference_position must be positive")
        reference_aa = (
            self.reference_amino_acid.upper()
            if self.reference_amino_acid is not None
            else None
        )
        if reference_aa is not None and reference_aa not in _CANONICAL_AA:
            raise DomainValidationError(
                "reference_amino_acid must be a canonical one-letter code"
            )
        if self.reference_position is not None and self.protein_accession is None:
            raise DomainValidationError(
                "reference_position requires protein_accession"
            )
        object.__setattr__(self, "assembly_component_id", assembly_component)
        object.__setattr__(self, "source_component_id", source_component)
        object.__setattr__(self, "observed_residue_id", observed)
        object.__setattr__(self, "residue_name", residue_name)
        object.__setattr__(self, "foldx_chain_id", chain_id)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(self, "numbering_source", numbering_source)
        object.__setattr__(self, "reference_amino_acid", reference_aa)
        object.__setattr__(
            self,
            "exported_residue_id",
            stable_identifier(
                "xres",
                assembly_component,
                source_component,
                observed,
                residue_name,
                chain_id,
                self.pdb_residue_number,
                insertion,
                self.protein_accession.display if self.protein_accession else None,
                self.reference_position,
                reference_aa,
            ),
        )


@dataclass(frozen=True, slots=True)
class RequiredResidueCheck(JsonRecordMixin):
    """Outcome of one required reference-residue export gate."""

    requirement_id: str
    assembly_component_id: str
    status: QualityStatus
    message: str
    observed_residue_id: str | None = None
    exported_residue_id: str | None = None
    reference_identity_confirmed: bool = False
    backbone_complete: bool | None = None
    sidechain_complete: bool | None = None

    def __post_init__(self) -> None:
        requirement_id = require_nonempty(self.requirement_id, "requirement_id")
        component_id = require_nonempty(
            self.assembly_component_id, "assembly_component_id"
        )
        status = coerce_enum(self.status, QualityStatus, "status")
        message = require_nonempty(self.message, "message")
        if status in {QualityStatus.CAUTION, QualityStatus.FAIL} and not message:
            raise DomainValidationError("non-pass residue check requires a message")
        object.__setattr__(self, "requirement_id", requirement_id)
        object.__setattr__(self, "assembly_component_id", component_id)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "message", message)
        for field_name in ("observed_residue_id", "exported_residue_id"):
            value = getattr(self, field_name)
            object.__setattr__(
                self,
                field_name,
                require_nonempty(value, field_name) if value is not None else None,
            )


@dataclass(frozen=True, slots=True)
class PreparedAnalysisView(JsonRecordMixin):
    """Complete provenance and mapping record for one exported PDB view."""

    analysis_view: AnalysisView
    source_name: str
    source_sha256: str
    source_inspection_manifest_sha256: str
    assembly_manifest_sha256: str
    reference_mapping_manifest_sha256: str
    specification_name: str
    specification_sha256: str
    model_number: int
    chain_assignments: tuple[FoldXChainAssignment, ...]
    exported_residues: tuple[ExportedResidue, ...]
    altloc_selections: tuple[AltlocSelection, ...]
    required_residue_checks: tuple[RequiredResidueCheck, ...]
    removed_component_ids: tuple[str, ...]
    issues: tuple[ViewPreparationIssue, ...]
    pdb_atom_count: int
    pdb_sha256: str | None

    def __post_init__(self) -> None:
        source_name = require_nonempty(self.source_name, "source_name")
        source_sha = validate_sha256(self.source_sha256, "source_sha256")
        inspection_sha = validate_sha256(
            self.source_inspection_manifest_sha256,
            "source_inspection_manifest_sha256",
        )
        assembly_sha = validate_sha256(
            self.assembly_manifest_sha256, "assembly_manifest_sha256"
        )
        mapping_sha = validate_sha256(
            self.reference_mapping_manifest_sha256,
            "reference_mapping_manifest_sha256",
        )
        spec_name = require_nonempty(self.specification_name, "specification_name")
        spec_sha = validate_sha256(self.specification_sha256, "specification_sha256")
        pdb_sha = (
            validate_sha256(self.pdb_sha256, "pdb_sha256")
            if self.pdb_sha256 is not None
            else None
        )
        if self.model_number <= 0:
            raise DomainValidationError("model_number must be positive")
        if self.pdb_atom_count < 0:
            raise DomainValidationError("pdb_atom_count must be nonnegative")
        chain_ids = [item.foldx_chain_id for item in self.chain_assignments]
        if len(set(chain_ids)) != len(chain_ids):
            raise DomainValidationError("FoldX chain IDs must be unique")
        component_ids = [
            item.assembly_component_id for item in self.chain_assignments
        ]
        if len(set(component_ids)) != len(component_ids):
            raise DomainValidationError(
                "each assembly component may have only one FoldX chain assignment"
            )
        if set(component_ids) != set(self.analysis_view.included_component_ids):
            raise DomainValidationError(
                "chain assignments must cover exactly the analysis-view components"
            )
        blocked = any(
            item.severity is StructureIssueSeverity.ERROR for item in self.issues
        ) or any(
            item.status is QualityStatus.FAIL
            for item in self.required_residue_checks
        )
        if blocked:
            if self.pdb_atom_count != 0 or pdb_sha is not None:
                raise DomainValidationError(
                    "a blocked analysis view must not expose a prepared PDB"
                )
        elif self.pdb_atom_count <= 0 or pdb_sha is None:
            raise DomainValidationError(
                "an unblocked analysis view requires a nonempty prepared PDB"
            )
        removed = tuple(
            require_nonempty(item, "removed_component_id")
            for item in self.removed_component_ids
        )
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", source_sha)
        object.__setattr__(
            self, "source_inspection_manifest_sha256", inspection_sha
        )
        object.__setattr__(self, "assembly_manifest_sha256", assembly_sha)
        object.__setattr__(
            self, "reference_mapping_manifest_sha256", mapping_sha
        )
        object.__setattr__(self, "specification_name", spec_name)
        object.__setattr__(self, "specification_sha256", spec_sha)
        object.__setattr__(self, "removed_component_ids", removed)
        object.__setattr__(self, "pdb_sha256", pdb_sha)

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is StructureIssueSeverity.ERROR for item in self.issues
        ) or any(
            item.status is QualityStatus.FAIL
            for item in self.required_residue_checks
        )

    def summary(self) -> dict[str, object]:
        counts = {item.value: 0 for item in StructureIssueSeverity}
        for issue in self.issues:
            counts[issue.severity.value] += 1
        check_counts = {item.value: 0 for item in QualityStatus}
        for check in self.required_residue_checks:
            check_counts[check.status.value] += 1
        status = (
            "blocked"
            if self.has_errors
            else (
                "review_required"
                if counts[StructureIssueSeverity.WARNING.value]
                or check_counts[QualityStatus.CAUTION.value]
                else "complete"
            )
        )
        return {
            "view_status": status,
            "view_id": self.analysis_view.view_id,
            "view_name": self.analysis_view.name,
            "structure_id": self.analysis_view.structure_id,
            "model_number": self.model_number,
            "included_component_count": len(self.chain_assignments),
            "protein_component_count": sum(
                item.polymer_type is PolymerType.PROTEIN
                for item in self.chain_assignments
            ),
            "nucleic_acid_component_count": sum(
                item.polymer_type
                in {PolymerType.DNA, PolymerType.RNA, PolymerType.DNA_RNA_HYBRID}
                for item in self.chain_assignments
            ),
            "retained_nonpolymer_count": sum(
                item.polymer_type is PolymerType.NONPOLYMER
                for item in self.chain_assignments
            ),
            "pdb_atom_count": self.pdb_atom_count,
            "pdb_sha256": self.pdb_sha256,
            "exported_residue_count": len(self.exported_residues),
            "altloc_selection_count": len(self.altloc_selections),
            "required_residue_check_count": len(self.required_residue_checks),
            "required_residue_status_counts": check_counts,
            "removed_component_count": len(self.removed_component_ids),
            "supported_axes": sorted(
                item.value for item in self.analysis_view.supported_axes
            ),
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
        }
