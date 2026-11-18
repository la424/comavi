"""Prepare deterministic, reviewable FoldX-compatible PDB analysis views."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import string
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, TextIO

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from ..domain import (
    AnalysisAxis,
    MappingStatus,
    PartnerGroup,
    PolymerType,
    QualityStatus,
    SequenceAccession,
)
from ..domain.enums import SequenceMappingStatus
from .assembly_bundle_io import (
    assembly_manifest_sha256,
    load_assembly_realization,
)
from .assembly_models import AssemblyComponentInstance
from .bundle_io import inspection_manifest_sha256, load_structure_inspection
from .errors import AnalysisViewPreparationError
from .mapping_bundle_io import (
    load_reference_mapping,
    reference_mapping_manifest_sha256,
)
from .mapping_models import ReferenceMappingBundle, ResidueSequenceMapping
from .models import (
    InspectedComponent,
    NonpolymerClass,
    ObservedResidue,
    StructureInspectionBundle,
    StructureIssueSeverity,
)
from .view_models import (
    AltlocPolicy,
    AltlocSelection,
    AnalysisViewSpecification,
    ExportedResidue,
    FoldXChainAssignment,
    PreparedAnalysisView,
    RequiredReferenceResidue,
    RequiredResidueCheck,
    ViewPreparationIssue,
)

_CHAIN_IDS = string.ascii_uppercase
_ALLOWED_SPEC_KEYS = frozenset(
    {
        "name",
        "included_component_ids",
        "supported_axes",
        "target_component_id",
        "partner_groups",
        "nucleic_acid_component_ids",
        "retained_nonpolymer_ids",
        "required_reference_residues",
        "altloc_policy",
        "require_all_protein_mappings",
        "notes",
    }
)


@dataclass(frozen=True, slots=True)
class PreparedViewArtifacts:
    """Prepared view metadata, normalized specification, and optional PDB text.

    ``pdb_text`` is absent when a fail-closed scientific gate blocks export.
    """

    specification: AnalysisViewSpecification
    prepared_view: PreparedAnalysisView
    pdb_text: str | None


@dataclass(frozen=True, slots=True)
class _SourceAtom:
    row_index: int
    group_pdb: str
    atom_id: str
    element: str
    label_atom_id: str
    auth_atom_id: str | None
    altloc_id: str | None
    label_comp_id: str
    auth_comp_id: str | None
    label_asym_id: str
    label_entity_id: str | None
    label_seq_id: int | None
    author_seq_id: int | None
    insertion_code: str | None
    x: float
    y: float
    z: float
    occupancy: float
    b_factor: float
    model_number: int

    @property
    def atom_name(self) -> str:
        return self.auth_atom_id or self.label_atom_id

    @property
    def residue_name(self) -> str:
        return (self.auth_comp_id or self.label_comp_id).upper()

    @property
    def residue_key(self) -> tuple[int | None, int | None, str | None, str]:
        return (
            self.label_seq_id,
            self.author_seq_id,
            self.insertion_code,
            self.label_comp_id.upper(),
        )


@dataclass(frozen=True, slots=True)
class _PreparedAtom:
    assembly_component_id: str
    polymer_type: PolymerType
    group_pdb: str
    element: str
    atom_name: str
    residue_name: str
    chain_id: str
    residue_number: int
    insertion_code: str | None
    x: float
    y: float
    z: float
    occupancy: float
    b_factor: float
    source_row_index: int
    residue_sort_index: int


@dataclass(frozen=True, slots=True)
class _ResidueExportWork:
    instance: AssemblyComponentInstance
    chain_id: str
    residue_key_text: str
    atoms: tuple[_SourceAtom, ...]
    selected_atoms: tuple[_SourceAtom, ...]
    observed_residue: ObservedResidue | None
    pdb_residue_number: int
    insertion_code: str | None
    numbering_source: str
    altloc_selection: AltlocSelection | None


def prepare_analysis_view(
    source_mmcif: str | Path,
    inspection_directory: str | Path,
    assembly_directory: str | Path,
    mapping_directory: str | Path,
    specification_json: str | Path,
) -> PreparedViewArtifacts:
    """Prepare a verified analysis view without invoking FoldX."""

    source_path = Path(source_mmcif)
    spec_path = Path(specification_json)
    if not source_path.is_file() or source_path.is_symlink():
        raise AnalysisViewPreparationError(
            f"source mmCIF is not a regular file: {source_path}"
        )
    if not spec_path.is_file() or spec_path.is_symlink():
        raise AnalysisViewPreparationError(
            f"analysis-view specification is not a regular file: {spec_path}"
        )

    inspection = load_structure_inspection(inspection_directory)
    assembly = load_assembly_realization(assembly_directory)
    mapping = load_reference_mapping(mapping_directory)
    spec = load_analysis_view_specification(spec_path)
    source_sha = _sha256_file(source_path)
    spec_sha = _sha256_file(spec_path)
    inspection_sha = inspection_manifest_sha256(inspection_directory)
    assembly_sha = assembly_manifest_sha256(assembly_directory)
    mapping_sha = reference_mapping_manifest_sha256(mapping_directory)

    _validate_bundle_relationships(
        source_sha=source_sha,
        inspection_sha=inspection_sha,
        inspection=inspection,
        assembly=assembly,
        mapping=mapping,
    )
    analysis_view = spec.build_analysis_view(assembly.structure_id)
    issues: list[ViewPreparationIssue] = []
    assembly_components = {
        item.assembly_component_id: item for item in assembly.components
    }
    inspected_components = {
        item.component.component_id: item for item in inspection.components
    }

    _validate_view_components(
        spec,
        assembly_components=assembly_components,
        inspected_components=inspected_components,
        mapping=mapping,
        assembly_has_errors=assembly.has_errors,
        issues=issues,
    )
    chain_assignments = _assign_foldx_chains(spec, assembly_components, issues)
    chain_by_component = {
        item.assembly_component_id: item.foldx_chain_id
        for item in chain_assignments
    }

    raw = _read_mmcif(source_path)
    source_atoms = _load_source_atoms(
        raw,
        model_number=assembly.model_number,
        selected_asym_ids={
            assembly_components[item].source_asym_id
            for item in spec.included_component_ids
            if item in assembly_components
        },
    )
    observed_lookup = _build_observed_lookup(inspection)
    residue_mapping_by_observed = {
        item.observed_residue_id: item for item in mapping.residue_mappings
    }

    residue_work: list[_ResidueExportWork] = []
    if not any(item.severity is StructureIssueSeverity.ERROR for item in issues):
        residue_work = _prepare_residue_work(
            spec,
            assembly_components=assembly_components,
            chain_by_component=chain_by_component,
            source_atoms=source_atoms,
            observed_lookup=observed_lookup,
            issues=issues,
        )

    exported_residues: list[ExportedResidue] = []
    prepared_atoms: list[_PreparedAtom] = []
    altloc_selections: list[AltlocSelection] = []
    if not any(item.severity is StructureIssueSeverity.ERROR for item in issues):
        for residue_index, work in enumerate(residue_work, start=1):
            if work.altloc_selection is not None:
                altloc_selections.append(work.altloc_selection)
            reference_mapping = (
                residue_mapping_by_observed.get(work.observed_residue.residue_id)
                if work.observed_residue is not None
                else None
            )
            export = _exported_residue_record(work, reference_mapping)
            exported_residues.append(export)
            for atom in work.selected_atoms:
                x, y, z = work.instance.transform((atom.x, atom.y, atom.z))
                _validate_pdb_coordinate(x, y, z, issues, work.instance)
                prepared_atoms.append(
                    _PreparedAtom(
                        assembly_component_id=work.instance.assembly_component_id,
                        polymer_type=work.instance.polymer_type,
                        group_pdb=atom.group_pdb,
                        element=atom.element,
                        atom_name=atom.atom_name,
                        residue_name=atom.residue_name,
                        chain_id=work.chain_id,
                        residue_number=work.pdb_residue_number,
                        insertion_code=work.insertion_code,
                        x=x,
                        y=y,
                        z=z,
                        occupancy=atom.occupancy,
                        b_factor=atom.b_factor,
                        source_row_index=atom.row_index,
                        residue_sort_index=residue_index,
                    )
                )

    required_checks = _check_required_residues(
        spec.required_reference_residues,
        assembly_components=assembly_components,
        inspection=inspection,
        mapping=mapping,
        exported_residues=tuple(exported_residues),
    )
    if any(item.status is QualityStatus.FAIL for item in required_checks):
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="required_reference_residue_gate_failed",
                message=(
                    "one or more required reference residues failed exact identity "
                    "or coordinate-export checks"
                ),
            )
        )

    pdb_text: str | None = None
    pdb_sha: str | None = None
    pdb_atom_count = 0
    if not any(item.severity is StructureIssueSeverity.ERROR for item in issues):
        pdb_text = _render_pdb(prepared_atoms, chain_assignments)
        pdb_bytes = pdb_text.encode("ascii")
        pdb_sha = hashlib.sha256(pdb_bytes).hexdigest()
        pdb_atom_count = len(prepared_atoms)

    removed = tuple(
        item.assembly_component_id
        for item in assembly.components
        if item.assembly_component_id not in set(spec.included_component_ids)
    )
    prepared_view = PreparedAnalysisView(
        analysis_view=analysis_view,
        source_name=source_path.name,
        source_sha256=source_sha,
        source_inspection_manifest_sha256=inspection_sha,
        assembly_manifest_sha256=assembly_sha,
        reference_mapping_manifest_sha256=mapping_sha,
        specification_name=spec_path.name,
        specification_sha256=spec_sha,
        model_number=assembly.model_number,
        chain_assignments=tuple(chain_assignments),
        exported_residues=tuple(exported_residues),
        altloc_selections=tuple(altloc_selections),
        required_residue_checks=tuple(required_checks),
        removed_component_ids=removed,
        issues=tuple(issues),
        pdb_atom_count=pdb_atom_count,
        pdb_sha256=pdb_sha,
    )
    return PreparedViewArtifacts(
        specification=spec,
        prepared_view=prepared_view,
        pdb_text=pdb_text,
    )


def load_analysis_view_specification(
    path: str | Path,
) -> AnalysisViewSpecification:
    spec_path = Path(path)
    try:
        value = json.loads(spec_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnalysisViewPreparationError(
            f"could not read analysis-view JSON {spec_path}: {exc}"
        ) from exc
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError(
            "analysis-view specification must contain a JSON object"
        )
    unknown = set(value) - _ALLOWED_SPEC_KEYS
    if unknown:
        raise AnalysisViewPreparationError(
            "analysis-view specification contains unknown keys: "
            + ", ".join(sorted(unknown))
        )
    try:
        partner_groups = tuple(
            _partner_group(item)
            for item in _required_list(value, "partner_groups", default=[])
        )
        requirements = tuple(
            _required_reference_residue(item)
            for item in _required_list(
                value, "required_reference_residues", default=[]
            )
        )
        notes_value = value.get("notes", [])
        notes = (
            (notes_value.strip(),)
            if isinstance(notes_value, str) and notes_value.strip()
            else _string_tuple(notes_value, "notes")
        )
        return AnalysisViewSpecification(
            name=_required_string(value, "name"),
            included_component_ids=_string_tuple(
                value.get("included_component_ids"), "included_component_ids"
            ),
            supported_axes=frozenset(
                AnalysisAxis(item)
                for item in _string_tuple(
                    value.get("supported_axes"), "supported_axes"
                )
            ),
            target_component_id=_optional_string(value.get("target_component_id")),
            partner_groups=partner_groups,
            nucleic_acid_component_ids=_string_tuple(
                value.get("nucleic_acid_component_ids", []),
                "nucleic_acid_component_ids",
            ),
            retained_nonpolymer_ids=_string_tuple(
                value.get("retained_nonpolymer_ids", []),
                "retained_nonpolymer_ids",
            ),
            required_reference_residues=requirements,
            altloc_policy=AltlocPolicy(
                value.get(
                    "altloc_policy",
                    AltlocPolicy.HIGHEST_RESIDUE_OCCUPANCY.value,
                )
            ),
            require_all_protein_mappings=_optional_bool(
                value.get("require_all_protein_mappings"), default=True
            ),
            notes=notes,
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise AnalysisViewPreparationError(
            f"analysis-view specification violates the v8 schema: {exc}"
        ) from exc


def _validate_bundle_relationships(
    *,
    source_sha: str,
    inspection_sha: str,
    inspection: StructureInspectionBundle,
    assembly: Any,
    mapping: ReferenceMappingBundle,
) -> None:
    if source_sha != inspection.source_sha256:
        raise AnalysisViewPreparationError(
            "source mmCIF SHA-256 differs from structure inspection"
        )
    if source_sha != assembly.source_sha256:
        raise AnalysisViewPreparationError(
            "source mmCIF SHA-256 differs from assembly realization"
        )
    structure_ids = {
        inspection.structure_source.structure_id,
        assembly.structure_id,
        mapping.structure_id,
    }
    if len(structure_ids) != 1:
        raise AnalysisViewPreparationError(
            "inspection, assembly, and mapping bundles refer to different structures"
        )
    if assembly.source_inspection_manifest_sha256 != inspection_sha:
        raise AnalysisViewPreparationError(
            "assembly realization does not reference the supplied inspection manifest"
        )
    if mapping.source_inspection_manifest_sha256 != inspection_sha:
        raise AnalysisViewPreparationError(
            "reference mapping does not reference the supplied inspection manifest"
        )
    if assembly.assembly_id != inspection.selected_assembly_id:
        raise AnalysisViewPreparationError(
            "assembly realization and inspection selected different assemblies"
        )
    if assembly.model_number != inspection.selected_model_number:
        raise AnalysisViewPreparationError(
            "assembly realization and inspection selected different models"
        )


def _validate_view_components(
    spec: AnalysisViewSpecification,
    *,
    assembly_components: dict[str, AssemblyComponentInstance],
    inspected_components: dict[str, InspectedComponent],
    mapping: ReferenceMappingBundle,
    assembly_has_errors: bool,
    issues: list[ViewPreparationIssue],
) -> None:
    if assembly_has_errors:
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="assembly_realization_has_errors",
                message=(
                    "the verified assembly realization contains errors and cannot "
                    "be promoted to an analysis view"
                ),
            )
        )
    unknown = set(spec.included_component_ids) - set(assembly_components)
    if unknown:
        raise AnalysisViewPreparationError(
            "view refers to unknown assembly components: "
            + ", ".join(sorted(unknown))
        )
    included = [assembly_components[item] for item in spec.included_component_ids]
    component_by_id = {item.assembly_component_id: item for item in included}
    if spec.target_component_id is not None:
        target = component_by_id[spec.target_component_id]
        if target.polymer_type is not PolymerType.PROTEIN:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="target_component_not_protein",
                    message="analysis-view target component must be protein",
                    assembly_component_id=target.assembly_component_id,
                )
            )
    for group in spec.partner_groups:
        nonproteins = [
            item
            for item in group.member_component_ids
            if component_by_id[item].polymer_type is not PolymerType.PROTEIN
        ]
        if nonproteins:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_partner_group_contains_nonprotein",
                    message=(
                        f"partner group {group.label!r} contains nonprotein "
                        "components: " + ", ".join(nonproteins)
                    ),
                )
            )
    invalid_nucleic_acids = [
        item
        for item in spec.nucleic_acid_component_ids
        if component_by_id[item].polymer_type
        not in {
            PolymerType.DNA,
            PolymerType.RNA,
            PolymerType.DNA_RNA_HYBRID,
        }
    ]
    if invalid_nucleic_acids:
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="declared_nucleic_acid_component_is_not_nucleic_acid",
                message=(
                    "nucleic_acid_component_ids contains non-nucleic-acid "
                    "components: " + ", ".join(invalid_nucleic_acids)
                ),
            )
        )
    if AnalysisAxis.PROTEIN_DNA_BINDING in spec.supported_axes:
        wrong = [
            item
            for item in spec.nucleic_acid_component_ids
            if component_by_id[item].polymer_type
            not in {PolymerType.DNA, PolymerType.DNA_RNA_HYBRID}
        ]
        if wrong:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_dna_axis_contains_non_dna_component",
                    message="protein-DNA analysis declares non-DNA components: "
                    + ", ".join(wrong),
                )
            )
        if len(spec.nucleic_acid_component_ids) == 1:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="single_dna_component_declared",
                    message=(
                        "protein-DNA view contains one DNA component; confirm that "
                        "the biological system is single-stranded rather than a "
                        "partially selected duplex"
                    ),
                )
            )
    if AnalysisAxis.PROTEIN_RNA_BINDING in spec.supported_axes:
        wrong = [
            item
            for item in spec.nucleic_acid_component_ids
            if component_by_id[item].polymer_type
            not in {PolymerType.RNA, PolymerType.DNA_RNA_HYBRID}
        ]
        if wrong:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_rna_axis_contains_non_rna_component",
                    message="protein-RNA analysis declares non-RNA components: "
                    + ", ".join(wrong),
                )
            )
    retained = set(spec.retained_nonpolymer_ids)
    wrongly_retained = [
        item
        for item in spec.retained_nonpolymer_ids
        if component_by_id[item].polymer_type is not PolymerType.NONPOLYMER
    ]
    if wrongly_retained:
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="retained_nonpolymer_id_is_polymer",
                message=(
                    "retained_nonpolymer_ids contains polymer components: "
                    + ", ".join(wrongly_retained)
                ),
            )
        )
    for component in included:
        if component.polymer_type is PolymerType.NONPOLYMER:
            if component.assembly_component_id not in retained:
                issues.append(
                    ViewPreparationIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="nonpolymer_not_explicitly_retained",
                        message=(
                            "included nonpolymer components must also be listed in "
                            "retained_nonpolymer_ids"
                        ),
                        assembly_component_id=component.assembly_component_id,
                    )
                )
                continue
            inspected = inspected_components.get(component.source_component_id)
            if inspected is None:
                continue
            if inspected.nonpolymer_class is NonpolymerClass.WATER:
                issues.append(
                    ViewPreparationIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="water_not_supported_in_foldx_view",
                        message=(
                            "explicit water retention is not supported in the first "
                            "FoldX-facing view specification"
                        ),
                        assembly_component_id=component.assembly_component_id,
                    )
                )
            else:
                issues.append(
                    ViewPreparationIssue(
                        severity=StructureIssueSeverity.WARNING,
                        code="retained_nonpolymer_requires_parameter_review",
                        message=(
                            "retained ion or ligand requires explicit confirmation "
                            "that the installed FoldX force field recognizes it"
                        ),
                        assembly_component_id=component.assembly_component_id,
                    )
                )

    mappings_by_source = {
        item.component_id: item for item in mapping.component_mappings
    }
    for component in included:
        if component.polymer_type is not PolymerType.PROTEIN:
            continue
        mapped = mappings_by_source.get(component.source_component_id)
        if mapped is None:
            severity = (
                StructureIssueSeverity.ERROR
                if spec.require_all_protein_mappings
                or component.assembly_component_id == spec.target_component_id
                else StructureIssueSeverity.WARNING
            )
            issues.append(
                ViewPreparationIssue(
                    severity=severity,
                    code="protein_component_has_no_reference_mapping",
                    message=(
                        "protein component has no verified reference-sequence mapping"
                    ),
                    assembly_component_id=component.assembly_component_id,
                )
            )
            continue
        if mapped.status in {
            SequenceMappingStatus.FAILED,
            SequenceMappingStatus.AMBIGUOUS,
        }:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_component_mapping_not_usable",
                    message=(
                        f"protein component mapping status is {mapped.status.value}"
                    ),
                    assembly_component_id=component.assembly_component_id,
                )
            )
        elif mapped.status is SequenceMappingStatus.REVIEW_REQUIRED:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="protein_component_mapping_requires_review",
                    message="protein component mapping is marked review_required",
                    assembly_component_id=component.assembly_component_id,
                )
            )


def _assign_foldx_chains(
    spec: AnalysisViewSpecification,
    assembly_components: dict[str, AssemblyComponentInstance],
    issues: list[ViewPreparationIssue],
) -> tuple[FoldXChainAssignment, ...]:
    if len(spec.included_component_ids) > len(_CHAIN_IDS):
        raise AnalysisViewPreparationError(
            f"analysis view contains {len(spec.included_component_ids)} components "
            "but deterministic legacy-PDB export supports at most "
            f"{len(_CHAIN_IDS)} one-character chains"
        )
    assignments: list[FoldXChainAssignment] = []
    for index, component_id in enumerate(spec.included_component_ids, start=1):
        component = assembly_components.get(component_id)
        if component is None:
            continue
        assignments.append(
            FoldXChainAssignment(
                assembly_component_id=component.assembly_component_id,
                source_component_id=component.source_component_id,
                source_asym_id=component.source_asym_id,
                operator_ids=component.operator_ids,
                polymer_type=component.polymer_type,
                foldx_chain_id=_CHAIN_IDS[index - 1],
                chain_order=index,
            )
        )
    return tuple(assignments)


def _load_source_atoms(
    raw: dict[str, Any],
    *,
    model_number: int,
    selected_asym_ids: set[str],
) -> tuple[_SourceAtom, ...]:
    ids = _values(raw, "_atom_site.id")
    if not ids:
        raise AnalysisViewPreparationError("mmCIF has no atom_site coordinates")
    length = len(ids)
    columns = {
        key: _column(raw, key, length)
        for key in (
            "_atom_site.group_PDB",
            "_atom_site.type_symbol",
            "_atom_site.label_atom_id",
            "_atom_site.auth_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.auth_comp_id",
            "_atom_site.label_asym_id",
            "_atom_site.label_entity_id",
            "_atom_site.label_seq_id",
            "_atom_site.auth_seq_id",
            "_atom_site.pdbx_PDB_ins_code",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "_atom_site.occupancy",
            "_atom_site.B_iso_or_equiv",
            "_atom_site.pdbx_PDB_model_num",
        )
    }
    atoms: list[_SourceAtom] = []
    for index in range(length):
        asym_id = _required_cell(columns["_atom_site.label_asym_id"][index])
        model = _parse_int(columns["_atom_site.pdbx_PDB_model_num"][index]) or 1
        if asym_id not in selected_asym_ids or model != model_number:
            continue
        group_pdb = (
            columns["_atom_site.group_PDB"][index] or "ATOM"
        ).upper()
        if group_pdb not in {"ATOM", "HETATM"}:
            raise AnalysisViewPreparationError(
                f"unsupported atom_site group_PDB value {group_pdb!r}"
            )
        occupancy = _parse_float(columns["_atom_site.occupancy"][index])
        b_factor = _parse_float(columns["_atom_site.B_iso_or_equiv"][index])
        atoms.append(
            _SourceAtom(
                row_index=index + 1,
                group_pdb=group_pdb,
                atom_id=ids[index],
                element=_required_cell(columns["_atom_site.type_symbol"][index]).upper(),
                label_atom_id=_required_cell(
                    columns["_atom_site.label_atom_id"][index]
                ),
                auth_atom_id=columns["_atom_site.auth_atom_id"][index],
                altloc_id=columns["_atom_site.label_alt_id"][index],
                label_comp_id=_required_cell(
                    columns["_atom_site.label_comp_id"][index]
                ),
                auth_comp_id=columns["_atom_site.auth_comp_id"][index],
                label_asym_id=asym_id,
                label_entity_id=columns["_atom_site.label_entity_id"][index],
                label_seq_id=_parse_int(columns["_atom_site.label_seq_id"][index]),
                author_seq_id=_parse_int(columns["_atom_site.auth_seq_id"][index]),
                insertion_code=columns["_atom_site.pdbx_PDB_ins_code"][index],
                x=_required_float(columns["_atom_site.Cartn_x"][index]),
                y=_required_float(columns["_atom_site.Cartn_y"][index]),
                z=_required_float(columns["_atom_site.Cartn_z"][index]),
                occupancy=1.0 if occupancy is None else occupancy,
                b_factor=0.0 if b_factor is None else b_factor,
                model_number=model,
            )
        )
    return tuple(atoms)


def _build_observed_lookup(
    inspection: StructureInspectionBundle,
) -> dict[
    tuple[str, int | None, int | None, str | None, str],
    ObservedResidue,
]:
    lookup: dict[
        tuple[str, int | None, int | None, str | None, str],
        ObservedResidue,
    ] = {}
    for residue in inspection.residues:
        key = (
            residue.component_id,
            residue.label_seq_id,
            residue.author_seq_id,
            residue.insertion_code,
            residue.residue_name,
        )
        lookup[key] = residue
    return lookup


def _prepare_residue_work(
    spec: AnalysisViewSpecification,
    *,
    assembly_components: dict[str, AssemblyComponentInstance],
    chain_by_component: dict[str, str],
    source_atoms: tuple[_SourceAtom, ...],
    observed_lookup: dict[
        tuple[str, int | None, int | None, str | None, str],
        ObservedResidue,
    ],
    issues: list[ViewPreparationIssue],
) -> list[_ResidueExportWork]:
    atoms_by_asym: dict[str, list[_SourceAtom]] = defaultdict(list)
    for atom in source_atoms:
        atoms_by_asym[atom.label_asym_id].append(atom)
    work: list[_ResidueExportWork] = []
    for component_id in spec.included_component_ids:
        instance = assembly_components[component_id]
        chain_id = chain_by_component[component_id]
        source_component_atoms = atoms_by_asym.get(instance.source_asym_id, [])
        if not source_component_atoms:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="included_component_has_no_atoms",
                    message="included component has no atoms in the selected model",
                    assembly_component_id=component_id,
                )
            )
            continue
        groups: dict[
            tuple[int | None, int | None, str | None, str],
            list[_SourceAtom],
        ] = defaultdict(list)
        for atom in source_component_atoms:
            groups[atom.residue_key].append(atom)
        ordered_groups = sorted(
            groups.items(), key=lambda item: min(atom.row_index for atom in item[1])
        )
        used_addresses: dict[tuple[int, str | None], str] = {}
        synthetic_number = 1
        for residue_key, atoms in ordered_groups:
            selected_atoms, altloc = _select_altloc(
                instance,
                atoms,
                policy=spec.altloc_policy,
            )
            residue_key_text = _residue_key_text(instance, residue_key)
            residue_number, insertion, numbering_source, synthetic_number = (
                _choose_pdb_residue_number(
                    atoms[0],
                    synthetic_number=synthetic_number,
                    used_addresses=used_addresses,
                    residue_key_text=residue_key_text,
                    issues=issues,
                    instance=instance,
                )
            )
            observed = observed_lookup.get(
                (
                    instance.source_component_id,
                    atoms[0].label_seq_id,
                    atoms[0].author_seq_id,
                    atoms[0].insertion_code,
                    atoms[0].label_comp_id.upper(),
                )
            )
            if observed is None and instance.polymer_type is PolymerType.PROTEIN:
                issues.append(
                    ViewPreparationIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="protein_residue_not_in_inspection",
                        message=(
                            "protein atom-site residue could not be reconciled with "
                            "the verified inspection inventory"
                        ),
                        assembly_component_id=component_id,
                    )
                )
            work.append(
                _ResidueExportWork(
                    instance=instance,
                    chain_id=chain_id,
                    residue_key_text=residue_key_text,
                    atoms=tuple(atoms),
                    selected_atoms=selected_atoms,
                    observed_residue=observed,
                    pdb_residue_number=residue_number,
                    insertion_code=insertion,
                    numbering_source=numbering_source,
                    altloc_selection=altloc,
                )
            )
    return work


def _select_altloc(
    instance: AssemblyComponentInstance,
    atoms: list[_SourceAtom],
    *,
    policy: AltlocPolicy,
) -> tuple[tuple[_SourceAtom, ...], AltlocSelection | None]:
    if policy is not AltlocPolicy.HIGHEST_RESIDUE_OCCUPANCY:
        raise AnalysisViewPreparationError(f"unsupported altloc policy: {policy}")
    candidate_ids = sorted({item.altloc_id for item in atoms if item.altloc_id})
    selected_altloc: str | None = None
    if candidate_ids:
        scores = {
            altloc: sum(
                item.occupancy for item in atoms if item.altloc_id == altloc
            )
            for altloc in candidate_ids
        }
        selected_altloc = sorted(candidate_ids, key=lambda item: (-scores[item], item))[0]
    eligible = [
        item
        for item in atoms
        if item.altloc_id is None or item.altloc_id == selected_altloc
    ]
    by_atom_name: dict[str, list[_SourceAtom]] = defaultdict(list)
    for atom in eligible:
        by_atom_name[atom.atom_name].append(atom)
    selected: list[_SourceAtom] = []
    for candidates in by_atom_name.values():
        selected.append(
            sorted(
                candidates,
                key=lambda item: (
                    -item.occupancy,
                    0 if item.altloc_id is None else 1,
                    item.altloc_id or "",
                    item.row_index,
                ),
            )[0]
        )
    selected.sort(key=lambda item: item.row_index)
    discarded = len(atoms) - len(selected)
    selection = None
    if candidate_ids or discarded:
        selection = AltlocSelection(
            assembly_component_id=instance.assembly_component_id,
            residue_key=_residue_key_text(instance, atoms[0].residue_key),
            candidate_altloc_ids=tuple(candidate_ids),
            selected_altloc_id=selected_altloc,
            retained_atom_count=len(selected),
            discarded_atom_count=discarded,
            policy=policy,
        )
    return tuple(selected), selection


def _choose_pdb_residue_number(
    atom: _SourceAtom,
    *,
    synthetic_number: int,
    used_addresses: dict[tuple[int, str | None], str],
    residue_key_text: str,
    issues: list[ViewPreparationIssue],
    instance: AssemblyComponentInstance,
) -> tuple[int, str | None, str, int]:
    insertion = atom.insertion_code
    if insertion is not None and len(insertion) != 1:
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="pdb_insertion_code_not_representable",
                message="insertion code cannot be represented in legacy PDB format",
                assembly_component_id=instance.assembly_component_id,
            )
        )
        insertion = None
    candidates = [
        (atom.author_seq_id, "author_seq_id"),
        (atom.label_seq_id, "label_seq_id"),
    ]
    selected_number: int | None = None
    source = "synthetic_sequential"
    for value, label in candidates:
        if value is not None and -999 <= value <= 9999:
            selected_number = value
            source = label
            break
    next_synthetic = synthetic_number
    if selected_number is None:
        while (next_synthetic, insertion) in used_addresses:
            next_synthetic += 1
        if next_synthetic > 9999:
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="pdb_residue_capacity_exceeded",
                    message="synthetic residue numbering exceeds legacy PDB capacity",
                    assembly_component_id=instance.assembly_component_id,
                )
            )
            selected_number = 9999
        else:
            selected_number = next_synthetic
            next_synthetic += 1
            issues.append(
                ViewPreparationIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="synthetic_pdb_residue_number",
                    message=(
                        "residue lacked a representable author or label sequence "
                        "number; a deterministic synthetic number was assigned"
                    ),
                    assembly_component_id=instance.assembly_component_id,
                )
            )
    address = (selected_number, insertion)
    prior = used_addresses.get(address)
    if prior is not None and prior != residue_key_text:
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="pdb_residue_address_collision",
                message=(
                    f"two source residues map to PDB address {selected_number}"
                    f"{insertion or ''} in one chain"
                ),
                assembly_component_id=instance.assembly_component_id,
            )
        )
    used_addresses[address] = residue_key_text
    return selected_number, insertion, source, next_synthetic


def _exported_residue_record(
    work: _ResidueExportWork,
    mapping: ResidueSequenceMapping | None,
) -> ExportedResidue:
    exact_mapping = (
        mapping
        if mapping is not None
        and mapping.status is MappingStatus.EXACT
        and mapping.reference_identity_confirmed
        else None
    )
    return ExportedResidue(
        assembly_component_id=work.instance.assembly_component_id,
        source_component_id=work.instance.source_component_id,
        observed_residue_id=(
            work.observed_residue.residue_id
            if work.observed_residue is not None
            else None
        ),
        residue_name=work.selected_atoms[0].residue_name,
        foldx_chain_id=work.chain_id,
        pdb_residue_number=work.pdb_residue_number,
        insertion_code=work.insertion_code,
        numbering_source=work.numbering_source,
        protein_accession=(
            exact_mapping.protein_accession if exact_mapping is not None else None
        ),
        reference_position=(
            exact_mapping.reference_position if exact_mapping is not None else None
        ),
        reference_amino_acid=(
            exact_mapping.reference_amino_acid if exact_mapping is not None else None
        ),
    )


def _check_required_residues(
    requirements: tuple[RequiredReferenceResidue, ...],
    *,
    assembly_components: dict[str, AssemblyComponentInstance],
    inspection: StructureInspectionBundle,
    mapping: ReferenceMappingBundle,
    exported_residues: tuple[ExportedResidue, ...],
) -> tuple[RequiredResidueCheck, ...]:
    exported_by_key: dict[tuple[str, str, int], list[ExportedResidue]] = defaultdict(list)
    for item in exported_residues:
        if item.protein_accession is not None and item.reference_position is not None:
            exported_by_key[
                (
                    item.assembly_component_id,
                    item.protein_accession.display,
                    item.reference_position,
                )
            ].append(item)
    observed_by_id = {item.residue_id: item for item in inspection.residues}
    mappings_by_source_key: dict[
        tuple[str, str, int], list[ResidueSequenceMapping]
    ] = defaultdict(list)
    for item in mapping.residue_mappings:
        if item.reference_position is not None:
            mappings_by_source_key[
                (
                    item.component_id,
                    item.protein_accession.display,
                    item.reference_position,
                )
            ].append(item)
    checks: list[RequiredResidueCheck] = []
    for requirement in requirements:
        instance = assembly_components.get(requirement.assembly_component_id)
        if instance is None:
            checks.append(
                RequiredResidueCheck(
                    requirement_id=requirement.requirement_id,
                    assembly_component_id=requirement.assembly_component_id,
                    status=QualityStatus.FAIL,
                    message="required assembly component does not exist",
                )
            )
            continue
        candidates = mappings_by_source_key.get(
            (
                instance.source_component_id,
                requirement.protein_accession.display,
                requirement.reference_position,
            ),
            [],
        )
        exact = [
            item
            for item in candidates
            if item.status is MappingStatus.EXACT
            and item.reference_identity_confirmed
            and item.reference_amino_acid == requirement.expected_amino_acid
        ]
        if len(exact) != 1:
            checks.append(
                RequiredResidueCheck(
                    requirement_id=requirement.requirement_id,
                    assembly_component_id=requirement.assembly_component_id,
                    status=QualityStatus.FAIL,
                    message=(
                        "required reference position does not have one exact, "
                        "identity-confirmed structure mapping"
                    ),
                )
            )
            continue
        mapped = exact[0]
        exported = exported_by_key.get(
            (
                requirement.assembly_component_id,
                requirement.protein_accession.display,
                requirement.reference_position,
            ),
            [],
        )
        if len(exported) != 1:
            checks.append(
                RequiredResidueCheck(
                    requirement_id=requirement.requirement_id,
                    assembly_component_id=requirement.assembly_component_id,
                    status=QualityStatus.FAIL,
                    message="required reference residue was not exported exactly once",
                    observed_residue_id=mapped.observed_residue_id,
                    reference_identity_confirmed=True,
                )
            )
            continue
        observed = observed_by_id.get(mapped.observed_residue_id)
        if observed is None or observed.backbone_complete is not True:
            checks.append(
                RequiredResidueCheck(
                    requirement_id=requirement.requirement_id,
                    assembly_component_id=requirement.assembly_component_id,
                    status=QualityStatus.FAIL,
                    message="required residue lacks a complete modeled backbone",
                    observed_residue_id=mapped.observed_residue_id,
                    exported_residue_id=exported[0].exported_residue_id,
                    reference_identity_confirmed=True,
                    backbone_complete=(
                        observed.backbone_complete if observed is not None else None
                    ),
                    sidechain_complete=(
                        observed.sidechain_complete if observed is not None else None
                    ),
                )
            )
            continue
        status = (
            QualityStatus.PASS
            if observed.sidechain_complete is True
            else QualityStatus.CAUTION
        )
        message = (
            "exact reference identity and complete coordinates confirmed"
            if status is QualityStatus.PASS
            else (
                "exact reference identity and backbone are confirmed, but the "
                "side chain is incomplete and requires RepairPDB review"
            )
        )
        checks.append(
            RequiredResidueCheck(
                requirement_id=requirement.requirement_id,
                assembly_component_id=requirement.assembly_component_id,
                status=status,
                message=message,
                observed_residue_id=mapped.observed_residue_id,
                exported_residue_id=exported[0].exported_residue_id,
                reference_identity_confirmed=True,
                backbone_complete=observed.backbone_complete,
                sidechain_complete=observed.sidechain_complete,
            )
        )
    return tuple(checks)


def _validate_pdb_coordinate(
    x: float,
    y: float,
    z: float,
    issues: list[ViewPreparationIssue],
    instance: AssemblyComponentInstance,
) -> None:
    if not all(math.isfinite(item) for item in (x, y, z)):
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="nonfinite_transformed_coordinate",
                message="transformed coordinate is not finite",
                assembly_component_id=instance.assembly_component_id,
            )
        )
        return
    if any(len(f"{item:8.3f}") > 8 for item in (x, y, z)):
        issues.append(
            ViewPreparationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="pdb_coordinate_not_representable",
                message="transformed coordinate exceeds legacy PDB field width",
                assembly_component_id=instance.assembly_component_id,
            )
        )


def _render_pdb(
    atoms: list[_PreparedAtom],
    chain_assignments: tuple[FoldXChainAssignment, ...],
) -> str:
    if not atoms:
        raise AnalysisViewPreparationError("analysis view contains no exportable atoms")
    if len(atoms) > 99999:
        raise AnalysisViewPreparationError(
            "analysis view exceeds legacy PDB atom serial capacity (99999)"
        )
    order = {item.foldx_chain_id: item.chain_order for item in chain_assignments}
    atoms_sorted = sorted(
        atoms,
        key=lambda item: (
            order[item.chain_id],
            item.residue_sort_index,
            item.source_row_index,
        ),
    )
    lines = [
        "REMARK 900 COMAVI V8 DETERMINISTIC ANALYSIS VIEW",
        "REMARK 900 SOURCE CHAIN AND RESIDUE MAPS ARE STORED IN THE MANIFEST BUNDLE",
    ]
    serial = 1
    current_chain: str | None = None
    last_atom: _PreparedAtom | None = None
    for atom in atoms_sorted:
        if current_chain is not None and atom.chain_id != current_chain:
            if last_atom is not None and last_atom.polymer_type is not PolymerType.NONPOLYMER:
                lines.append(_format_ter(serial, last_atom))
                serial += 1
        if serial > 99999:
            raise AnalysisViewPreparationError(
                "analysis view exceeds legacy PDB serial capacity after TER records"
            )
        lines.append(_format_pdb_atom(serial, atom))
        serial += 1
        current_chain = atom.chain_id
        last_atom = atom
    if last_atom is not None and last_atom.polymer_type is not PolymerType.NONPOLYMER:
        if serial > 99999:
            raise AnalysisViewPreparationError(
                "analysis view exceeds legacy PDB serial capacity after TER records"
            )
        lines.append(_format_ter(serial, last_atom))
    lines.append("END")
    return "\n".join(lines) + "\n"


def _format_pdb_atom(serial: int, atom: _PreparedAtom) -> str:
    if len(atom.atom_name) > 4:
        raise AnalysisViewPreparationError(
            f"atom name {atom.atom_name!r} cannot be represented in legacy PDB"
        )
    if len(atom.element) > 2:
        raise AnalysisViewPreparationError(
            f"element {atom.element!r} cannot be represented in legacy PDB"
        )
    atom_field = _format_atom_name(atom.atom_name, atom.element)
    record = "HETATM" if atom.group_pdb == "HETATM" else "ATOM  "
    insertion = atom.insertion_code or " "
    line = (
        f"{record}{serial:5d} {atom_field} "
        f"{atom.residue_name:>3s} {atom.chain_id}"
        f"{atom.residue_number:4d}{insertion:1s}   "
        f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
        f"{atom.occupancy:6.2f}{atom.b_factor:6.2f}          "
        f"{atom.element:>2s}  "
    )
    if len(line) != 80:
        raise AnalysisViewPreparationError(
            f"internal PDB formatting error produced {len(line)} columns"
        )
    return line


def _format_atom_name(atom_name: str, element: str) -> str:
    name = atom_name.strip()
    if len(name) == 4:
        return name
    if len(element.strip()) == 1 and name and name[0].isalpha():
        return f" {name:<3s}"
    return f"{name:>4s}"


def _format_ter(serial: int, atom: _PreparedAtom) -> str:
    insertion = atom.insertion_code or " "
    line = (
        f"TER   {serial:5d}      {atom.residue_name:>3s} "
        f"{atom.chain_id}{atom.residue_number:4d}{insertion:1s}"
    ).ljust(80)
    if len(line) != 80:
        raise AnalysisViewPreparationError(
            f"internal TER formatting error produced {len(line)} columns"
        )
    return line


def _partner_group(value: object) -> PartnerGroup:
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError("partner group must be an object")
    unknown = set(value) - {"label", "member_component_ids"}
    if unknown:
        raise AnalysisViewPreparationError(
            "partner group contains unknown keys: " + ", ".join(sorted(unknown))
        )
    return PartnerGroup(
        label=_required_string(value, "label"),
        member_component_ids=_string_tuple(
            value.get("member_component_ids"), "member_component_ids"
        ),
    )


def _required_reference_residue(value: object) -> RequiredReferenceResidue:
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError(
            "required reference residue must be an object"
        )
    allowed = {
        "assembly_component_id",
        "protein_accession",
        "reference_position",
        "expected_amino_acid",
        "label",
    }
    unknown = set(value) - allowed
    if unknown:
        raise AnalysisViewPreparationError(
            "required reference residue contains unknown keys: "
            + ", ".join(sorted(unknown))
        )
    accession_value = value.get("protein_accession")
    if not isinstance(accession_value, str) or not accession_value.strip():
        raise AnalysisViewPreparationError(
            "protein_accession must be a nonblank string"
        )
    position = value.get("reference_position")
    if isinstance(position, bool) or not isinstance(position, int):
        raise AnalysisViewPreparationError(
            "reference_position must be an integer"
        )
    return RequiredReferenceResidue(
        assembly_component_id=_required_string(value, "assembly_component_id"),
        protein_accession=SequenceAccession(accession_value.strip()),
        reference_position=position,
        expected_amino_acid=_required_string(value, "expected_amino_acid"),
        label=_optional_string(value.get("label")),
    )


def _required_list(
    record: dict[str, Any], key: str, *, default: list[object]
) -> list[object]:
    value = record.get(key, default)
    if not isinstance(value, list):
        raise AnalysisViewPreparationError(f"field {key!r} must be a list")
    return value


def _required_string(record: dict[str, Any], key: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise AnalysisViewPreparationError(
            f"field {key!r} must be a nonblank string"
        )
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise AnalysisViewPreparationError(
            "optional string field must be nonblank"
        )
    return value.strip()


def _optional_bool(value: object, *, default: bool) -> bool:
    if value is None:
        return default
    if not isinstance(value, bool):
        raise AnalysisViewPreparationError("boolean field must be true or false")
    return value


def _string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise AnalysisViewPreparationError(f"{field_name} must be a list")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise AnalysisViewPreparationError(
                f"{field_name} must contain nonblank strings"
            )
        result.append(item.strip())
    return tuple(result)


def _residue_key_text(
    instance: AssemblyComponentInstance,
    residue_key: tuple[int | None, int | None, str | None, str],
) -> str:
    label_seq, author_seq, insertion, residue_name = residue_key
    return (
        f"{instance.source_asym_id}:label={label_seq}:author={author_seq}:"
        f"ins={insertion or ''}:res={residue_name}"
    )


def _read_mmcif(path: Path) -> dict[str, Any]:
    try:
        with _open_text(path) as handle:
            return dict(MMCIF2Dict(handle))
    except (OSError, ValueError, IndexError) as exc:
        raise AnalysisViewPreparationError(
            f"could not parse mmCIF source {path.name}: {exc}"
        ) from exc


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _values(raw: dict[str, Any], key: str) -> list[str]:
    value = raw.get(key)
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def _column(
    raw: dict[str, Any], key: str, length: int
) -> list[str | None]:
    values = [_clean(item) for item in _values(raw, key)]
    if not values:
        return [None] * length
    if len(values) == 1 and length > 1:
        return values * length
    if len(values) != length:
        raise AnalysisViewPreparationError(
            f"mmCIF column {key} has {len(values)} rows; expected {length}"
        )
    return values


def _clean(value: object | None) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return None if text in {"", ".", "?"} else text


def _required_cell(value: str | None) -> str:
    if value is None:
        raise AnalysisViewPreparationError("required atom_site value is missing")
    return value


def _parse_int(value: str | None) -> int | None:
    if value is None:
        return None
    try:
        return int(value)
    except ValueError as exc:
        raise AnalysisViewPreparationError(
            f"atom_site integer value is invalid: {value!r}"
        ) from exc


def _parse_float(value: str | None) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except ValueError as exc:
        raise AnalysisViewPreparationError(
            f"atom_site floating-point value is invalid: {value!r}"
        ) from exc
    if not math.isfinite(result):
        raise AnalysisViewPreparationError(
            f"atom_site floating-point value is non-finite: {value!r}"
        )
    return result


def _required_float(value: str | None) -> float:
    result = _parse_float(value)
    if result is None:
        raise AnalysisViewPreparationError("required coordinate value is missing")
    return result
