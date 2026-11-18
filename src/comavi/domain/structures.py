"""Structure, component, residue-mapping, and analysis-view records."""

from __future__ import annotations

from dataclasses import dataclass, field

from .common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from .enums import (
    AnalysisAxis,
    MappingMethod,
    MappingStatus,
    PolymerType,
    QualityStatus,
    StructureFormat,
    StructureMethod,
    StructureProvider,
)
from .variants import SequenceAccession


@dataclass(frozen=True, slots=True)
class StructureSource(JsonRecordMixin):
    """An immutable source structure and its high-level provenance."""

    provider: StructureProvider
    method: StructureMethod
    source_format: StructureFormat
    source_sha256: str
    accession: str | None = None
    biological_assembly_id: str | None = None
    model_id: str | None = None
    global_resolution_angstrom: float | None = None
    structure_id: str = field(init=False)

    def __post_init__(self) -> None:
        provider = coerce_enum(self.provider, StructureProvider, "provider")
        method = coerce_enum(self.method, StructureMethod, "method")
        source_format = coerce_enum(
            self.source_format, StructureFormat, "source_format"
        )
        sha256 = validate_sha256(self.source_sha256, "source_sha256")
        accession = (
            require_nonempty(self.accession, "accession")
            if self.accession is not None
            else None
        )
        assembly = (
            require_nonempty(self.biological_assembly_id, "biological_assembly_id")
            if self.biological_assembly_id is not None
            else None
        )
        model_id = (
            require_nonempty(self.model_id, "model_id")
            if self.model_id is not None
            else None
        )
        if self.global_resolution_angstrom is not None:
            if self.global_resolution_angstrom <= 0:
                raise DomainValidationError(
                    "global_resolution_angstrom must be positive"
                )
            if method in {
                StructureMethod.ALPHAFOLD,
                StructureMethod.OTHER_PREDICTED,
            }:
                raise DomainValidationError(
                    "predicted structures must not use experimental resolution as a quality proxy"
                )
        object.__setattr__(self, "provider", provider)
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "source_format", source_format)
        object.__setattr__(self, "source_sha256", sha256)
        object.__setattr__(self, "accession", accession)
        object.__setattr__(self, "biological_assembly_id", assembly)
        object.__setattr__(self, "model_id", model_id)
        object.__setattr__(
            self,
            "structure_id",
            stable_identifier(
                "st",
                provider.value,
                method.value,
                accession,
                assembly,
                model_id,
                sha256,
            ),
        )

    @property
    def is_experimental(self) -> bool:
        return self.method in {
            StructureMethod.X_RAY,
            StructureMethod.CRYO_EM,
            StructureMethod.NMR,
        }


@dataclass(frozen=True, slots=True)
class Component(JsonRecordMixin):
    """One physical component instance in one structure source."""

    structure_id: str
    polymer_type: PolymerType
    source_asym_id: str
    copy_index: int
    label: str
    author_chain_id: str | None = None
    entity_id: str | None = None
    gene: str | None = None
    sequence_accession: SequenceAccession | None = None
    component_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        polymer_type = coerce_enum(self.polymer_type, PolymerType, "polymer_type")
        asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        label = require_nonempty(self.label, "label")
        if self.copy_index <= 0:
            raise DomainValidationError("copy_index must be positive")
        author_chain = (
            require_nonempty(self.author_chain_id, "author_chain_id")
            if self.author_chain_id is not None
            else None
        )
        entity_id = (
            require_nonempty(self.entity_id, "entity_id")
            if self.entity_id is not None
            else None
        )
        gene = self.gene.upper().strip() if self.gene is not None else None
        if gene == "":
            raise DomainValidationError("gene must not be blank when supplied")
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "polymer_type", polymer_type)
        object.__setattr__(self, "source_asym_id", asym_id)
        object.__setattr__(self, "label", label)
        object.__setattr__(self, "author_chain_id", author_chain)
        object.__setattr__(self, "entity_id", entity_id)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(
            self,
            "component_id",
            stable_identifier(
                "cmp",
                structure_id,
                polymer_type.value,
                asym_id,
                entity_id,
                self.copy_index,
                label,
            ),
        )


@dataclass(frozen=True, slots=True)
class ResidueAddress(JsonRecordMixin):
    """A residue address retaining both mmCIF label and author numbering."""

    source_asym_id: str
    label_seq_id: int | None
    author_seq_id: int | None
    insertion_code: str | None = None

    def __post_init__(self) -> None:
        asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        if self.label_seq_id is None and self.author_seq_id is None:
            raise DomainValidationError(
                "at least one of label_seq_id or author_seq_id is required"
            )
        if self.label_seq_id is not None and self.label_seq_id <= 0:
            raise DomainValidationError("label_seq_id must be positive")
        insertion = self.insertion_code
        if insertion is not None:
            insertion = insertion.strip()
            if len(insertion) > 1:
                raise DomainValidationError("insertion_code must be at most one character")
            if insertion == "":
                insertion = None
        object.__setattr__(self, "source_asym_id", asym_id)
        object.__setattr__(self, "insertion_code", insertion)


@dataclass(frozen=True, slots=True)
class ResidueMapping(JsonRecordMixin):
    """Map one reference-protein position to one explicit structure residue."""

    structure_id: str
    component_id: str
    protein_accession: SequenceAccession
    protein_position: int
    residue: ResidueAddress
    method: MappingMethod
    status: MappingStatus
    reference_identity_confirmed: bool
    notes: str | None = None
    mapping_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        component_id = require_nonempty(self.component_id, "component_id")
        method = coerce_enum(self.method, MappingMethod, "method")
        status = coerce_enum(self.status, MappingStatus, "status")
        if self.protein_position <= 0:
            raise DomainValidationError("protein_position must be positive")
        notes = self.notes.strip() if self.notes is not None else None
        if notes == "":
            notes = None
        if status is MappingStatus.EXACT and not self.reference_identity_confirmed:
            raise DomainValidationError(
                "an exact mapping requires confirmed reference-residue identity"
            )
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "notes", notes)
        object.__setattr__(
            self,
            "mapping_id",
            stable_identifier(
                "map",
                structure_id,
                component_id,
                self.protein_accession.display,
                self.protein_position,
                self.residue.source_asym_id,
                self.residue.label_seq_id,
                self.residue.author_seq_id,
                self.residue.insertion_code,
                method.value,
            ),
        )


@dataclass(frozen=True, slots=True)
class ResidueQualityAssessment(JsonRecordMixin):
    """Method-aware quality assessment for one mapped structure residue."""

    structure_id: str
    component_id: str
    mapping_id: str
    method: StructureMethod
    status: QualityStatus
    residue_modeled: bool
    backbone_complete: bool | None = None
    sidechain_complete: bool | None = None
    plddt: float | None = None
    local_resolution_angstrom: float | None = None
    occupancy: float | None = None
    reasons: tuple[str, ...] = ()
    assessment_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        component_id = require_nonempty(self.component_id, "component_id")
        mapping_id = require_nonempty(self.mapping_id, "mapping_id")
        method = coerce_enum(self.method, StructureMethod, "method")
        status = coerce_enum(self.status, QualityStatus, "status")
        reasons = tuple(require_nonempty(reason, "reason") for reason in self.reasons)

        if self.plddt is not None and not 0 <= self.plddt <= 100:
            raise DomainValidationError("plddt must be between 0 and 100")
        if self.local_resolution_angstrom is not None:
            if self.local_resolution_angstrom <= 0:
                raise DomainValidationError(
                    "local_resolution_angstrom must be positive"
                )
        if self.occupancy is not None and not 0 <= self.occupancy <= 1:
            raise DomainValidationError("occupancy must be between 0 and 1")

        experimental = {
            StructureMethod.X_RAY,
            StructureMethod.CRYO_EM,
            StructureMethod.NMR,
        }
        predicted = {
            StructureMethod.ALPHAFOLD,
            StructureMethod.OTHER_PREDICTED,
        }
        if method in experimental and self.plddt is not None:
            raise DomainValidationError(
                "experimental residue quality must not be represented as pLDDT"
            )
        if method in predicted and self.local_resolution_angstrom is not None:
            raise DomainValidationError(
                "predicted residue quality must not use experimental local resolution"
            )
        if not self.residue_modeled:
            if self.backbone_complete is True or self.sidechain_complete is True:
                raise DomainValidationError(
                    "an unmodeled residue cannot have complete coordinates"
                )
            if status is QualityStatus.PASS:
                raise DomainValidationError(
                    "an unmodeled residue cannot pass structural quality assessment"
                )
        if status in {QualityStatus.CAUTION, QualityStatus.FAIL} and not reasons:
            raise DomainValidationError(
                "caution or fail quality assessments require at least one reason"
            )

        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "mapping_id", mapping_id)
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "reasons", reasons)
        object.__setattr__(
            self,
            "assessment_id",
            stable_identifier(
                "qa",
                structure_id,
                component_id,
                mapping_id,
                method.value,
                status.value,
                self.residue_modeled,
                self.backbone_complete,
                self.sidechain_complete,
                self.plddt,
                self.local_resolution_angstrom,
                self.occupancy,
                *reasons,
            ),
        )


@dataclass(frozen=True, slots=True)
class PartnerGroup(JsonRecordMixin):
    """An explicit, biologically intended set of interacting components."""

    label: str
    member_component_ids: tuple[str, ...]
    partner_group_id: str = field(init=False)

    def __post_init__(self) -> None:
        label = require_nonempty(self.label, "label")
        members = tuple(
            require_nonempty(member, "member_component_id")
            for member in self.member_component_ids
        )
        if len(members) < 2:
            raise DomainValidationError(
                "a partner group must contain at least two components"
            )
        if len(set(members)) != len(members):
            raise DomainValidationError("partner group members must be unique")
        object.__setattr__(self, "label", label)
        object.__setattr__(self, "member_component_ids", members)
        object.__setattr__(
            self,
            "partner_group_id",
            stable_identifier("pg", label, *sorted(members)),
        )


@dataclass(frozen=True, slots=True)
class AnalysisView(JsonRecordMixin):
    """A declared scientific view extracted from a larger source assembly."""

    structure_id: str
    name: str
    included_component_ids: tuple[str, ...]
    supported_axes: frozenset[AnalysisAxis]
    target_component_id: str | None = None
    partner_groups: tuple[PartnerGroup, ...] = ()
    nucleic_acid_component_ids: tuple[str, ...] = ()
    retained_nonpolymer_ids: tuple[str, ...] = ()
    view_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        name = require_nonempty(self.name, "name")
        axes = frozenset(
            coerce_enum(axis, AnalysisAxis, "supported_axes")
            for axis in self.supported_axes
        )
        if not axes:
            raise DomainValidationError("supported_axes must not be empty")
        components = tuple(
            require_nonempty(component, "included_component_id")
            for component in self.included_component_ids
        )
        if not components:
            raise DomainValidationError(
                "an analysis view must contain at least one component"
            )
        if len(set(components)) != len(components):
            raise DomainValidationError(
                "included_component_ids must not contain duplicates"
            )
        target = self.target_component_id
        if target is not None:
            target = require_nonempty(target, "target_component_id")
            if target not in components:
                raise DomainValidationError(
                    "target_component_id must be included in the analysis view"
                )
        for group in self.partner_groups:
            missing = set(group.member_component_ids) - set(components)
            if missing:
                raise DomainValidationError(
                    "partner group contains components outside the analysis view: "
                    + ", ".join(sorted(missing))
                )
        if AnalysisAxis.PROTEIN_PROTEIN_BINDING in axes:
            if target is None:
                raise DomainValidationError(
                    "protein-protein binding requires an explicit target component"
                )
            if not self.partner_groups:
                raise DomainValidationError(
                    "protein-protein binding requires at least one explicit partner group; "
                    "v8 never infers all-versus-all partners"
                )
            for group in self.partner_groups:
                if target not in group.member_component_ids:
                    raise DomainValidationError(
                        "each protein-protein partner group must include the target component"
                    )
        nucleic_acids = tuple(
            require_nonempty(component, "nucleic_acid_component_id")
            for component in self.nucleic_acid_component_ids
        )
        if len(set(nucleic_acids)) != len(nucleic_acids):
            raise DomainValidationError(
                "nucleic_acid_component_ids must not contain duplicates"
            )
        missing_nucleic_acids = set(nucleic_acids) - set(components)
        if missing_nucleic_acids:
            raise DomainValidationError(
                "nucleic-acid components must be included in the analysis view: "
                + ", ".join(sorted(missing_nucleic_acids))
            )
        if (
            AnalysisAxis.PROTEIN_DNA_BINDING in axes
            or AnalysisAxis.PROTEIN_RNA_BINDING in axes
        ):
            if target is None:
                raise DomainValidationError(
                    "nucleic-acid binding analyses require an explicit target component"
                )
            if not nucleic_acids:
                raise DomainValidationError(
                    "nucleic-acid binding analyses require explicit nucleic-acid components"
                )
        retained = tuple(
            require_nonempty(entity, "retained_nonpolymer_id")
            for entity in self.retained_nonpolymer_ids
        )
        if len(set(retained)) != len(retained):
            raise DomainValidationError(
                "retained_nonpolymer_ids must not contain duplicates"
            )
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "included_component_ids", components)
        object.__setattr__(self, "supported_axes", axes)
        object.__setattr__(self, "target_component_id", target)
        object.__setattr__(
            self, "nucleic_acid_component_ids", nucleic_acids
        )
        object.__setattr__(self, "retained_nonpolymer_ids", retained)
        object.__setattr__(
            self,
            "view_id",
            stable_identifier(
                "view",
                structure_id,
                name,
                *sorted(components),
                *sorted(axis.value for axis in axes),
                target,
                *sorted(group.partner_group_id for group in self.partner_groups),
                *sorted(nucleic_acids),
                *sorted(retained),
            ),
        )


@dataclass(frozen=True, slots=True)
class StructuralSystem(JsonRecordMixin):
    """A named biological context spanning one or more structures and views."""

    name: str
    biological_context: str
    structure_ids: tuple[str, ...]
    view_ids: tuple[str, ...]
    primary_view_id: str
    system_id: str = field(init=False)

    def __post_init__(self) -> None:
        name = require_nonempty(self.name, "name")
        context = require_nonempty(self.biological_context, "biological_context")
        structures = tuple(
            require_nonempty(item, "structure_id") for item in self.structure_ids
        )
        views = tuple(require_nonempty(item, "view_id") for item in self.view_ids)
        primary = require_nonempty(self.primary_view_id, "primary_view_id")
        if not structures:
            raise DomainValidationError(
                "a structural system must reference at least one structure"
            )
        if not views:
            raise DomainValidationError(
                "a structural system must reference at least one analysis view"
            )
        if len(set(structures)) != len(structures):
            raise DomainValidationError("structure_ids must not contain duplicates")
        if len(set(views)) != len(views):
            raise DomainValidationError("view_ids must not contain duplicates")
        if primary not in views:
            raise DomainValidationError("primary_view_id must be present in view_ids")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "biological_context", context)
        object.__setattr__(self, "structure_ids", structures)
        object.__setattr__(self, "view_ids", views)
        object.__setattr__(self, "primary_view_id", primary)
        object.__setattr__(
            self,
            "system_id",
            stable_identifier(
                "sys",
                name,
                context,
                *sorted(structures),
                *sorted(views),
                primary,
            ),
        )
