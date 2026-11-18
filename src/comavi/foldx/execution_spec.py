"""Load and resolve a reviewed protein-only FoldX run specification."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..domain import AnalysisAxis, PolymerType, QualityStatus
from ..structures import PreparedViewArtifacts, load_prepared_analysis_view
from .errors import FoldXExecutionError
from .execution_models import (
    FoldXProteinRunSpecification,
    ResolvedFoldXMutation,
    ResolvedPartnerPair,
)


@dataclass(frozen=True, slots=True)
class ResolvedProteinExecutionInputs:
    """Verified structural and mutation inputs for one FoldX execution."""

    view: PreparedViewArtifacts
    specification: FoldXProteinRunSpecification
    mutation: ResolvedFoldXMutation
    partner_pairs: tuple[ResolvedPartnerPair, ...]


def load_protein_run_specification(path: str | Path) -> FoldXProteinRunSpecification:
    """Load a JSON run specification into the validated v8 schema."""

    source = Path(path)
    if not source.is_file() or source.is_symlink():
        raise FoldXExecutionError(
            f"protein FoldX specification is missing or unsafe: {source}"
        )
    try:
        record = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXExecutionError(
            f"could not read protein FoldX specification: {source}"
        ) from exc
    if not isinstance(record, dict):
        raise FoldXExecutionError("protein FoldX specification must be a JSON object")
    allowed = {
        "name",
        "variant_id",
        "system_id",
        "requirement_id",
        "alternate_amino_acid",
        "folding_axis",
        "partner_group_ids",
        "number_of_runs",
        "run_stability_crosscheck",
        "temperature_kelvin",
        "ph",
        "ionic_strength",
        "move_neighbours",
    }
    extra = sorted(set(record) - allowed)
    if extra:
        raise FoldXExecutionError(
            "protein FoldX specification contains unknown fields: "
            + ", ".join(extra)
        )
    try:
        return FoldXProteinRunSpecification(
            name=_required_string(record, "name"),
            variant_id=_required_string(record, "variant_id"),
            system_id=_required_string(record, "system_id"),
            requirement_id=_required_string(record, "requirement_id"),
            alternate_amino_acid=_required_string(
                record,
                "alternate_amino_acid",
            ),
            folding_axis=_optional_axis(record.get("folding_axis")),
            partner_group_ids=_string_tuple(
                record.get("partner_group_ids", []),
                "partner_group_ids",
            ),
            number_of_runs=_integer(record.get("number_of_runs", 5), "number_of_runs"),
            run_stability_crosscheck=_boolean(
                record.get("run_stability_crosscheck", True),
                "run_stability_crosscheck",
            ),
            temperature_kelvin=_number(
                record.get("temperature_kelvin", 298.0),
                "temperature_kelvin",
            ),
            ph=_number(record.get("ph", 7.0), "ph"),
            ionic_strength=_number(
                record.get("ionic_strength", 0.05),
                "ionic_strength",
            ),
            move_neighbours=_boolean(
                record.get("move_neighbours", True),
                "move_neighbours",
            ),
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise FoldXExecutionError(
            f"protein FoldX specification violates the v8 schema: {exc}"
        ) from exc


def resolve_protein_execution_inputs(
    prepared_view_directory: str | Path,
    specification_path: str | Path,
) -> ResolvedProteinExecutionInputs:
    """Resolve a reviewed reference residue to its exported FoldX address."""

    view = load_prepared_analysis_view(prepared_view_directory)
    spec = load_protein_run_specification(specification_path)
    prepared = view.prepared_view
    if prepared.has_errors or view.pdb_text is None:
        raise FoldXExecutionError(
            "protein-only execution requires an unblocked prepared view with a PDB"
        )
    requirements = {
        item.requirement_id: item
        for item in view.specification.required_reference_residues
    }
    requirement = requirements.get(spec.requirement_id)
    if requirement is None:
        raise FoldXExecutionError(
            "run specification requirement_id is not declared in the prepared view"
        )
    checks = {
        item.requirement_id: item for item in prepared.required_residue_checks
    }
    check = checks.get(spec.requirement_id)
    if check is None:
        raise FoldXExecutionError(
            "prepared view has no residue check for the requested requirement_id"
        )
    if check.status is not QualityStatus.PASS:
        raise FoldXExecutionError(
            "protein-only execution requires a PASS residue gate; observed "
            f"{check.status.value}: {check.message}"
        )
    if not check.reference_identity_confirmed or check.exported_residue_id is None:
        raise FoldXExecutionError(
            "prepared residue gate did not confirm reference identity and export"
        )
    exported_by_id = {
        item.exported_residue_id: item for item in prepared.exported_residues
    }
    exported = exported_by_id.get(check.exported_residue_id)
    if exported is None:
        raise FoldXExecutionError(
            "required residue check refers to a missing exported residue"
        )
    if exported.assembly_component_id != requirement.assembly_component_id:
        raise FoldXExecutionError(
            "required residue component disagrees with exported residue component"
        )
    if exported.protein_accession != requirement.protein_accession:
        raise FoldXExecutionError(
            "required residue accession disagrees with exported residue accession"
        )
    if exported.reference_position != requirement.reference_position:
        raise FoldXExecutionError(
            "required residue position disagrees with exported reference position"
        )
    if exported.reference_amino_acid != requirement.expected_amino_acid:
        raise FoldXExecutionError(
            "required amino-acid identity disagrees with exported residue"
        )
    chain_by_component = {
        item.assembly_component_id: item for item in prepared.chain_assignments
    }
    target_chain = chain_by_component.get(requirement.assembly_component_id)
    if target_chain is None or target_chain.polymer_type is not PolymerType.PROTEIN:
        raise FoldXExecutionError(
            "requested mutation does not resolve to a protein component"
        )
    if (
        prepared.analysis_view.target_component_id is not None
        and prepared.analysis_view.target_component_id
        != requirement.assembly_component_id
    ):
        raise FoldXExecutionError(
            "requested mutation component is not the declared target component"
        )
    _validate_requested_axes(prepared.analysis_view.supported_axes, spec)
    mutation = ResolvedFoldXMutation(
        requirement_id=requirement.requirement_id,
        assembly_component_id=requirement.assembly_component_id,
        protein_accession=requirement.protein_accession.display,
        reference_position=requirement.reference_position,
        reference_amino_acid=requirement.expected_amino_acid,
        alternate_amino_acid=spec.alternate_amino_acid,
        foldx_chain_id=exported.foldx_chain_id,
        pdb_residue_number=exported.pdb_residue_number,
        insertion_code=exported.insertion_code,
    )
    partner_pairs = _resolve_partner_pairs(prepared, spec, chain_by_component)
    return ResolvedProteinExecutionInputs(
        view=view,
        specification=spec,
        mutation=mutation,
        partner_pairs=partner_pairs,
    )


def _validate_requested_axes(
    supported_axes: frozenset[AnalysisAxis],
    spec: FoldXProteinRunSpecification,
) -> None:
    if spec.folding_axis is not None and spec.folding_axis not in supported_axes:
        raise FoldXExecutionError(
            f"prepared view does not declare support for {spec.folding_axis.value}"
        )
    if spec.partner_group_ids and AnalysisAxis.PROTEIN_PROTEIN_BINDING not in supported_axes:
        raise FoldXExecutionError(
            "partner_group_ids require a view supporting protein_protein_binding"
        )


def _resolve_partner_pairs(
    prepared,
    spec: FoldXProteinRunSpecification,
    chain_by_component,
) -> tuple[ResolvedPartnerPair, ...]:
    groups = {
        item.partner_group_id: item for item in prepared.analysis_view.partner_groups
    }
    pairs: list[ResolvedPartnerPair] = []
    target = prepared.analysis_view.target_component_id
    for group_id in spec.partner_group_ids:
        group = groups.get(group_id)
        if group is None:
            raise FoldXExecutionError(
                f"requested partner_group_id is absent from the view: {group_id}"
            )
        if target is None or target not in group.member_component_ids:
            raise FoldXExecutionError(
                f"partner group {group_id} does not include the declared target"
            )
        if len(group.member_component_ids) != 2:
            raise FoldXExecutionError(
                "The current adapter supports only explicit pairwise protein partner groups; "
                f"{group_id} contains {len(group.member_component_ids)} components"
            )
        partner = next(item for item in group.member_component_ids if item != target)
        target_chain = chain_by_component.get(target)
        partner_chain = chain_by_component.get(partner)
        if target_chain is None or partner_chain is None:
            raise FoldXExecutionError(
                f"partner group {group_id} has no complete chain assignment"
            )
        if (
            target_chain.polymer_type is not PolymerType.PROTEIN
            or partner_chain.polymer_type is not PolymerType.PROTEIN
        ):
            raise FoldXExecutionError(
                f"partner group {group_id} contains a nonprotein component"
            )
        pairs.append(
            ResolvedPartnerPair(
                partner_group_id=group.partner_group_id,
                label=group.label,
                target_component_id=target,
                partner_component_id=partner,
                target_chain_id=target_chain.foldx_chain_id,
                partner_chain_id=partner_chain.foldx_chain_id,
            )
        )
    return tuple(pairs)


def _required_string(record: dict[str, Any], field: str) -> str:
    value = record.get(field)
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a nonempty string")
    return value


def _string_tuple(value: Any, field: str) -> tuple[str, ...]:
    if not isinstance(value, list) or not all(
        isinstance(item, str) and item.strip() for item in value
    ):
        raise ValueError(f"{field} must be a list of nonempty strings")
    return tuple(value)


def _optional_axis(value: Any) -> AnalysisAxis | None:
    if value is None:
        return None
    if not isinstance(value, str):
        raise ValueError("folding_axis must be a string or null")
    return AnalysisAxis(value)


def _integer(value: Any, field: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{field} must be an integer")
    return value


def _number(value: Any, field: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{field} must be numeric")
    return float(value)


def _boolean(value: Any, field: str) -> bool:
    if not isinstance(value, bool):
        raise ValueError(f"{field} must be boolean")
    return value
