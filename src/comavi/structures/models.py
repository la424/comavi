"""Traceable records produced by mmCIF structure inspection.

These records describe what is present in a supplied coordinate source. They do
not assert that a residue is mapped to a particular reference protein and they
do not imply that an assembly is ready for FoldX. Those stronger claims are
made only after explicit mapping and analysis-view construction.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from enum import Enum

from ..domain import Component, PolymerType, StructureSource
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)

_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")


class StructureIssueSeverity(str, Enum):
    """Severity of a structure-ingestion observation."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


class NonpolymerClass(str, Enum):
    """Coarse, review-oriented class for a nonpolymer coordinate component."""

    WATER = "water"
    ION = "ion"
    LIGAND = "ligand"
    OTHER = "other"


@dataclass(frozen=True, slots=True)
class StructureIssue(JsonRecordMixin):
    """One machine-readable structure-ingestion observation."""

    severity: StructureIssueSeverity
    code: str
    message: str
    source_name: str
    source_asym_id: str | None = None
    entity_id: str | None = None
    residue_label: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "structure issue code must begin with a lowercase letter and "
                "contain only lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        source_name = require_nonempty(self.source_name, "source_name")
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "source_name", source_name)
        for field_name in ("source_asym_id", "entity_id", "residue_label"):
            value = getattr(self, field_name)
            object.__setattr__(
                self,
                field_name,
                require_nonempty(value, field_name) if value is not None else None,
            )


@dataclass(frozen=True, slots=True)
class AssemblyGenerator(JsonRecordMixin):
    """One assembly-generation instruction from `_pdbx_struct_assembly_gen`."""

    assembly_id: str
    operator_expression: str
    asym_ids: tuple[str, ...]
    requires_coordinate_expansion: bool
    generator_id: str = field(init=False)

    def __post_init__(self) -> None:
        assembly_id = require_nonempty(self.assembly_id, "assembly_id")
        expression = require_nonempty(
            self.operator_expression, "operator_expression"
        )
        asym_ids = tuple(require_nonempty(item, "asym_id") for item in self.asym_ids)
        if not asym_ids:
            raise DomainValidationError("an assembly generator requires asym_ids")
        if len(set(asym_ids)) != len(asym_ids):
            raise DomainValidationError("assembly-generator asym_ids must be unique")
        object.__setattr__(self, "assembly_id", assembly_id)
        object.__setattr__(self, "operator_expression", expression)
        object.__setattr__(self, "asym_ids", asym_ids)
        object.__setattr__(
            self,
            "generator_id",
            stable_identifier(
                "agen",
                assembly_id,
                expression,
                self.requires_coordinate_expansion,
                *asym_ids,
            ),
        )


@dataclass(frozen=True, slots=True)
class AssemblyDefinition(JsonRecordMixin):
    """A biological-assembly declaration and its generation instructions."""

    assembly_id: str
    details: str | None = None
    method_details: str | None = None
    oligomeric_details: str | None = None
    oligomeric_count: int | None = None
    generators: tuple[AssemblyGenerator, ...] = ()

    def __post_init__(self) -> None:
        assembly_id = require_nonempty(self.assembly_id, "assembly_id")
        if self.oligomeric_count is not None and self.oligomeric_count <= 0:
            raise DomainValidationError("oligomeric_count must be positive")
        for generator in self.generators:
            if generator.assembly_id != assembly_id:
                raise DomainValidationError(
                    "assembly generator refers to a different assembly_id"
                )
        object.__setattr__(self, "assembly_id", assembly_id)
        for field_name in ("details", "method_details", "oligomeric_details"):
            value = getattr(self, field_name)
            cleaned = value.strip() if value is not None else None
            object.__setattr__(self, field_name, cleaned or None)

    @property
    def asym_ids(self) -> tuple[str, ...]:
        return tuple(
            sorted({asym for generator in self.generators for asym in generator.asym_ids})
        )

    @property
    def requires_coordinate_expansion(self) -> bool:
        return any(item.requires_coordinate_expansion for item in self.generators)


@dataclass(frozen=True, slots=True)
class InspectedComponent(JsonRecordMixin):
    """A source-chain component plus mmCIF entity and coordinate summaries."""

    component: Component
    entity_description: str | None
    polymer_sequence: str | None
    atom_count: int
    modeled_residue_count: int
    in_selected_assembly: bool | None
    author_chain_ids: tuple[str, ...] = ()
    gene_aliases: tuple[str, ...] = ()
    chemical_component_id: str | None = None
    nonpolymer_class: NonpolymerClass | None = None
    retention_default: str = "retain"

    def __post_init__(self) -> None:
        if self.atom_count < 0 or self.modeled_residue_count < 0:
            raise DomainValidationError("component atom/residue counts cannot be negative")
        description = (
            self.entity_description.strip()
            if self.entity_description is not None
            else None
        )
        sequence = (
            "".join(self.polymer_sequence.split()).upper()
            if self.polymer_sequence is not None
            else None
        )
        author_ids = tuple(
            require_nonempty(value, "author_chain_id")
            for value in self.author_chain_ids
        )
        if len(set(author_ids)) != len(author_ids):
            raise DomainValidationError("author_chain_ids must be unique")
        gene_aliases = tuple(
            sorted(
                {
                    require_nonempty(value, "gene_alias").upper()
                    for value in self.gene_aliases
                }
            )
        )
        chemical_component_id = (
            require_nonempty(self.chemical_component_id, "chemical_component_id").upper()
            if self.chemical_component_id is not None
            else None
        )
        nonpolymer_class = (
            coerce_enum(self.nonpolymer_class, NonpolymerClass, "nonpolymer_class")
            if self.nonpolymer_class is not None
            else None
        )
        if self.component.polymer_type is PolymerType.NONPOLYMER:
            if nonpolymer_class is None:
                raise DomainValidationError(
                    "a nonpolymer component requires nonpolymer_class"
                )
        elif chemical_component_id is not None or nonpolymer_class is not None:
            raise DomainValidationError(
                "chemical_component_id and nonpolymer_class apply only to "
                "nonpolymer components"
            )
        retention = require_nonempty(self.retention_default, "retention_default")
        object.__setattr__(self, "entity_description", description or None)
        object.__setattr__(self, "polymer_sequence", sequence or None)
        object.__setattr__(self, "author_chain_ids", author_ids)
        object.__setattr__(self, "gene_aliases", gene_aliases)
        object.__setattr__(self, "chemical_component_id", chemical_component_id)
        object.__setattr__(self, "nonpolymer_class", nonpolymer_class)
        object.__setattr__(self, "retention_default", retention)


@dataclass(frozen=True, slots=True)
class ObservedResidue(JsonRecordMixin):
    """Coordinate completeness for one modeled residue in one component."""

    component_id: str
    source_asym_id: str
    polymer_type: PolymerType
    residue_name: str
    label_seq_id: int | None
    author_seq_id: int | None
    insertion_code: str | None
    model_number: int
    atom_names: tuple[str, ...]
    altloc_ids: tuple[str, ...]
    mean_occupancy: float | None
    minimum_occupancy: float | None
    backbone_complete: bool | None
    sidechain_complete: bool | None
    one_letter_code: str | None = None
    quality_flags: tuple[str, ...] = ()
    residue_id: str = field(init=False)

    def __post_init__(self) -> None:
        component_id = require_nonempty(self.component_id, "component_id")
        asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        polymer_type = coerce_enum(self.polymer_type, PolymerType, "polymer_type")
        residue_name = require_nonempty(self.residue_name, "residue_name").upper()
        if self.label_seq_id is None and self.author_seq_id is None:
            raise DomainValidationError(
                "an observed residue requires label_seq_id or author_seq_id"
            )
        if self.label_seq_id is not None and self.label_seq_id <= 0:
            raise DomainValidationError("label_seq_id must be positive")
        if self.model_number <= 0:
            raise DomainValidationError("model_number must be positive")
        insertion = self.insertion_code.strip() if self.insertion_code else None
        if insertion is not None and len(insertion) > 1:
            raise DomainValidationError("insertion_code must be at most one character")
        atom_names = tuple(sorted({require_nonempty(a, "atom_name") for a in self.atom_names}))
        if not atom_names:
            raise DomainValidationError("an observed residue requires at least one atom")
        altlocs = tuple(sorted({require_nonempty(a, "altloc_id") for a in self.altloc_ids}))
        for field_name in ("mean_occupancy", "minimum_occupancy"):
            value = getattr(self, field_name)
            if value is not None and not 0 <= value <= 1:
                raise DomainValidationError(f"{field_name} must be between 0 and 1")
        if (
            self.mean_occupancy is not None
            and self.minimum_occupancy is not None
            and self.minimum_occupancy > self.mean_occupancy
        ):
            raise DomainValidationError(
                "minimum_occupancy cannot exceed mean_occupancy"
            )
        one_letter = self.one_letter_code.upper() if self.one_letter_code else None
        if one_letter is not None and len(one_letter) != 1:
            raise DomainValidationError("one_letter_code must be one character")
        flags = tuple(require_nonempty(flag, "quality_flag") for flag in self.quality_flags)
        object.__setattr__(self, "component_id", component_id)
        object.__setattr__(self, "source_asym_id", asym_id)
        object.__setattr__(self, "polymer_type", polymer_type)
        object.__setattr__(self, "residue_name", residue_name)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(self, "atom_names", atom_names)
        object.__setattr__(self, "altloc_ids", altlocs)
        object.__setattr__(self, "one_letter_code", one_letter)
        object.__setattr__(self, "quality_flags", flags)
        object.__setattr__(
            self,
            "residue_id",
            stable_identifier(
                "obsres",
                component_id,
                asym_id,
                self.label_seq_id,
                self.author_seq_id,
                insertion,
                self.model_number,
            ),
        )


@dataclass(frozen=True, slots=True)
class StructureInspectionBundle(JsonRecordMixin):
    """Complete, reviewable output of one mmCIF inspection."""

    source_name: str
    source_sha256: str
    structure_source: StructureSource
    selected_model_number: int
    selected_assembly_id: str | None
    assemblies: tuple[AssemblyDefinition, ...]
    components: tuple[InspectedComponent, ...]
    residues: tuple[ObservedResidue, ...]
    issues: tuple[StructureIssue, ...]
    parser_name: str
    parser_version: str

    def __post_init__(self) -> None:
        source_name = require_nonempty(self.source_name, "source_name")
        sha256 = validate_sha256(self.source_sha256, "source_sha256")
        if self.selected_model_number <= 0:
            raise DomainValidationError("selected_model_number must be positive")
        selected_assembly = (
            require_nonempty(self.selected_assembly_id, "selected_assembly_id")
            if self.selected_assembly_id is not None
            else None
        )
        assembly_ids = [item.assembly_id for item in self.assemblies]
        if len(set(assembly_ids)) != len(assembly_ids):
            raise DomainValidationError("assembly IDs must be unique")
        if selected_assembly is not None and selected_assembly not in assembly_ids:
            raise DomainValidationError(
                "selected_assembly_id must refer to a parsed assembly"
            )
        component_ids = [item.component.component_id for item in self.components]
        if len(set(component_ids)) != len(component_ids):
            raise DomainValidationError("component IDs must be unique")
        if self.structure_source.source_sha256 != sha256:
            raise DomainValidationError(
                "bundle source_sha256 must match structure_source.source_sha256"
            )
        component_id_set = set(component_ids)
        asym_by_component: dict[str, str] = {}
        for item in self.components:
            if item.component.structure_id != self.structure_source.structure_id:
                raise DomainValidationError(
                    "component structure_id must match the inspected structure source"
                )
            asym_by_component[item.component.component_id] = (
                item.component.source_asym_id
            )
        for residue in self.residues:
            if residue.component_id not in component_id_set:
                raise DomainValidationError(
                    "observed residue refers to a component absent from the bundle"
                )
            if asym_by_component[residue.component_id] != residue.source_asym_id:
                raise DomainValidationError(
                    "observed residue asym ID disagrees with its component"
                )
        parser_name = require_nonempty(self.parser_name, "parser_name")
        parser_version = require_nonempty(self.parser_version, "parser_version")
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", sha256)
        object.__setattr__(self, "selected_assembly_id", selected_assembly)
        object.__setattr__(self, "parser_name", parser_name)
        object.__setattr__(self, "parser_version", parser_version)

    @property
    def has_errors(self) -> bool:
        return any(item.severity is StructureIssueSeverity.ERROR for item in self.issues)

    def summary(self) -> dict[str, object]:
        counts = {severity.value: 0 for severity in StructureIssueSeverity}
        for issue in self.issues:
            counts[issue.severity.value] += 1
        polymer_counts = {polymer.value: 0 for polymer in PolymerType}
        for item in self.components:
            polymer_counts[item.component.polymer_type.value] += 1
        protein_residues = [
            item
            for item in self.residues
            if item.polymer_type is PolymerType.PROTEIN
        ]
        incomplete_backbones = sum(
            item.backbone_complete is False for item in protein_residues
        )
        incomplete_sidechains = sum(
            item.sidechain_complete is False for item in protein_residues
        )
        altloc_count = sum(bool(item.altloc_ids) for item in self.residues)
        partial_occupancy_count = sum(
            item.minimum_occupancy is not None and item.minimum_occupancy < 0.99
            for item in self.residues
        )
        expansion_required = any(
            item.requires_coordinate_expansion for item in self.assemblies
            if self.selected_assembly_id is None
            or item.assembly_id == self.selected_assembly_id
        )
        inspection_status = (
            "blocked"
            if counts[StructureIssueSeverity.ERROR.value]
            else (
                "review_required"
                if counts[StructureIssueSeverity.WARNING.value]
                else "complete"
            )
        )
        return {
            "source_name": self.source_name,
            "inspection_status": inspection_status,
            "source_sha256": self.source_sha256,
            "structure_id": self.structure_source.structure_id,
            "accession": self.structure_source.accession,
            "method": self.structure_source.method.value,
            "global_resolution_angstrom": (
                self.structure_source.global_resolution_angstrom
            ),
            "selected_model_number": self.selected_model_number,
            "selected_assembly_id": self.selected_assembly_id,
            "assembly_count": len(self.assemblies),
            "component_count": len(self.components),
            "residue_count": len(self.residues),
            "protein_residue_count": len(protein_residues),
            "incomplete_protein_backbone_count": incomplete_backbones,
            "incomplete_protein_sidechain_count": incomplete_sidechains,
            "alternate_location_residue_count": altloc_count,
            "partial_occupancy_residue_count": partial_occupancy_count,
            "assembly_coordinate_expansion_required": expansion_required,
            "polymer_component_counts": polymer_counts,
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
        }
