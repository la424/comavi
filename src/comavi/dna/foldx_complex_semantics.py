"""Derived semantics for FoldX protein-DNA AnalyseComplex verification.

The functions in this module are shared by capture ingestion and bundle
revalidation so persisted derived values are always recomputed from the four
normalized FoldX runs.
"""

from __future__ import annotations

import math

from ..structures.models import StructureIssueSeverity
from .errors import FoldXDNAContactError
from .foldx_complex_models import (
    FoldXComplexCoordinateSensitivity,
    FoldXComplexCoordinateState,
    FoldXComplexEnergyTerm,
    FoldXComplexGroupingComparison,
    FoldXComplexGroupingMode,
    FoldXComplexIssue,
    FoldXProteinDNAComplexRun,
)

GROUP_TOLERANCE = 1e-6
INTERFACE_JACCARD_REVIEW = 0.90


def compare_grouping_modes(
    runs: tuple[FoldXProteinDNAComplexRun, ...]
    | list[FoldXProteinDNAComplexRun],
    state: FoldXComplexCoordinateState,
) -> FoldXComplexGroupingComparison:
    """Compare automatic DNA grouping with reviewed explicit groups."""

    automatic = select_run(
        runs,
        state,
        FoldXComplexGroupingMode.AUTOMATIC_DNA,
    )
    explicit = select_run(
        runs,
        state,
        FoldXComplexGroupingMode.EXPLICIT,
    )
    automatic_terms = automatic.energy_term_map()
    explicit_terms = explicit.energy_term_map()
    if set(automatic_terms) != set(explicit_terms):
        raise FoldXDNAContactError(
            f"automatic and explicit energy-term names differ for {state.value}"
        )
    energy_difference = abs(
        automatic.interaction_energy - explicit.interaction_energy
    )
    term_difference = max(
        (
            abs(automatic_terms[name] - explicit_terms[name])
            for name in automatic_terms
        ),
        default=0.0,
    )
    stability_difference = max(
        abs(automatic.stability_protein - explicit.stability_protein),
        abs(automatic.stability_dna - explicit.stability_dna),
    )
    intraclashes_difference = max(
        abs(automatic.intraclashes_protein - explicit.intraclashes_protein),
        abs(automatic.intraclashes_dna - explicit.intraclashes_dna),
    )
    interface_equal = set(automatic.interface_residue_tokens) == set(
        explicit.interface_residue_tokens
    )
    within_tolerance = all(
        value <= GROUP_TOLERANCE
        for value in (
            energy_difference,
            term_difference,
            stability_difference,
            intraclashes_difference,
        )
    ) and interface_equal
    return FoldXComplexGroupingComparison(
        coordinate_state=state,
        automatic_run_id=automatic.run_id,
        explicit_run_id=explicit.run_id,
        interaction_energy_absolute_difference=energy_difference,
        maximum_energy_term_absolute_difference=term_difference,
        maximum_group_stability_absolute_difference=stability_difference,
        maximum_intraclashes_absolute_difference=intraclashes_difference,
        interface_sets_equal=interface_equal,
        within_tolerance=within_tolerance,
    )


def coordinate_sensitivity(
    runs: tuple[FoldXProteinDNAComplexRun, ...]
    | list[FoldXProteinDNAComplexRun],
    *,
    target_chain: str,
) -> FoldXComplexCoordinateSensitivity:
    """Derive prepared-versus-repaired sensitivity from explicit-group runs."""

    prepared = select_run(
        runs,
        FoldXComplexCoordinateState.PREPARED,
        FoldXComplexGroupingMode.EXPLICIT,
    )
    repaired = select_run(
        runs,
        FoldXComplexCoordinateState.REPAIRED,
        FoldXComplexGroupingMode.EXPLICIT,
    )
    prepared_set = set(prepared.interface_residue_tokens)
    repaired_set = set(repaired.interface_residue_tokens)
    protein_prepared = set(prepared.protein_interface_tokens)
    protein_repaired = set(repaired.protein_interface_tokens)
    dna_prepared = set(prepared.dna_interface_tokens)
    dna_repaired = set(repaired.dna_interface_tokens)
    target_prepared = {
        item for item in protein_prepared if item[1] == target_chain
    }
    target_repaired = {
        item for item in protein_repaired if item[1] == target_chain
    }

    prepared_terms = prepared.energy_term_map()
    repaired_terms = repaired.energy_term_map()
    if set(prepared_terms) != set(repaired_terms):
        raise FoldXDNAContactError(
            "prepared and repaired outputs contain different energy-term names"
        )
    changes = tuple(
        FoldXComplexEnergyTerm(
            name=name,
            value=repaired_terms[name] - prepared_terms[name],
        )
        for name in sorted(prepared_terms)
    )
    interaction_change = (
        repaired.interaction_energy - prepared.interaction_energy
    )
    return FoldXComplexCoordinateSensitivity(
        prepared_run_id=prepared.run_id,
        repaired_run_id=repaired.run_id,
        prepared_interaction_energy=prepared.interaction_energy,
        repaired_interaction_energy=repaired.interaction_energy,
        interaction_energy_change=interaction_change,
        interaction_energy_sign_changed=(
            prepared.interaction_energy != 0
            and repaired.interaction_energy != 0
            and math.copysign(1.0, prepared.interaction_energy)
            != math.copysign(1.0, repaired.interaction_energy)
        ),
        prepared_interface_residue_count=len(prepared_set),
        repaired_interface_residue_count=len(repaired_set),
        interface_intersection_count=len(prepared_set & repaired_set),
        interface_prepared_only_count=len(prepared_set - repaired_set),
        interface_repaired_only_count=len(repaired_set - prepared_set),
        interface_jaccard=jaccard(prepared_set, repaired_set),
        protein_interface_jaccard=jaccard(
            protein_prepared,
            protein_repaired,
        ),
        dna_interface_jaccard=jaccard(dna_prepared, dna_repaired),
        target_interface_jaccard=jaccard(target_prepared, target_repaired),
        prepared_target_interface_tokens=tuple(sorted(target_prepared)),
        repaired_target_interface_tokens=tuple(sorted(target_repaired)),
        energy_term_changes=changes,
    )


def derive_issues(
    comparisons: tuple[FoldXComplexGroupingComparison, ...],
    sensitivity: FoldXComplexCoordinateSensitivity,
    *,
    protein_chain_group: str,
    target_chain: str,
) -> tuple[FoldXComplexIssue, ...]:
    """Derive machine-readable findings from verified FoldX semantics."""

    issues: list[FoldXComplexIssue] = []
    for comparison in comparisons:
        if comparison.within_tolerance:
            issues.append(
                FoldXComplexIssue(
                    severity=StructureIssueSeverity.INFO,
                    code="automatic_grouping_matches_explicit",
                    message=(
                        "FoldX complexWithDNA automatic grouping reproduced the "
                        "explicit reviewed protein/DNA grouping within the declared "
                        f"tolerance for {comparison.coordinate_state.value} "
                        "coordinates."
                    ),
                    coordinate_state=comparison.coordinate_state,
                )
            )
        else:
            issues.append(
                FoldXComplexIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="automatic_grouping_disagrees_with_explicit",
                    message=(
                        "FoldX automatic DNA grouping does not reproduce the "
                        "explicit reviewed groups for "
                        f"{comparison.coordinate_state.value} coordinates."
                    ),
                    coordinate_state=comparison.coordinate_state,
                )
            )
    if sensitivity.interaction_energy_sign_changed:
        issues.append(
            FoldXComplexIssue(
                severity=StructureIssueSeverity.WARNING,
                code="repair_changes_interaction_energy_sign",
                message=(
                    "RepairPDB changed the wild-type protein-DNA interaction "
                    f"energy from {sensitivity.prepared_interaction_energy:.6g} "
                    f"to {sensitivity.repaired_interaction_energy:.6g} kcal/mol."
                ),
            )
        )
    elif abs(sensitivity.interaction_energy_change) > 5.0:
        issues.append(
            FoldXComplexIssue(
                severity=StructureIssueSeverity.WARNING,
                code="large_repair_interaction_energy_shift",
                message=(
                    "RepairPDB changed the wild-type protein-DNA interaction "
                    f"energy by {sensitivity.interaction_energy_change:.6g} "
                    "kcal/mol."
                ),
            )
        )
    if sensitivity.interface_jaccard < INTERFACE_JACCARD_REVIEW:
        issues.append(
            FoldXComplexIssue(
                severity=StructureIssueSeverity.WARNING,
                code="repair_changes_interface_membership",
                message=(
                    "Prepared and repaired interface-residue sets have Jaccard "
                    f"similarity {sensitivity.interface_jaccard:.4f}, below the "
                    f"review threshold {INTERFACE_JACCARD_REVIEW:.2f}."
                ),
            )
        )
    if (
        sensitivity.target_interface_jaccard is not None
        and sensitivity.target_interface_jaccard < INTERFACE_JACCARD_REVIEW
    ):
        issues.append(
            FoldXComplexIssue(
                severity=StructureIssueSeverity.WARNING,
                code="repair_changes_target_interface_membership",
                message=(
                    "Prepared and repaired target-component interface sets have "
                    "Jaccard similarity "
                    f"{sensitivity.target_interface_jaccard:.4f}."
                ),
            )
        )
    if len(protein_chain_group) > 1:
        issues.append(
            FoldXComplexIssue(
                severity=StructureIssueSeverity.WARNING,
                code="assembly_level_energy_not_target_specific",
                message=(
                    "The evaluated protein group contains "
                    f"{len(protein_chain_group)} chains; the wild-type interaction "
                    "energy describes the complete retained protein ensemble "
                    f"versus DNA, not isolated target chain {target_chain}."
                ),
            )
        )
    issues.extend(
        (
            FoldXComplexIssue(
                severity=StructureIssueSeverity.INFO,
                code="repaired_coordinates_primary",
                message=(
                    "Repaired coordinates are retained as the primary FoldX state; "
                    "prepared coordinates remain a required sensitivity analysis."
                ),
            ),
            FoldXComplexIssue(
                severity=StructureIssueSeverity.INFO,
                code="wildtype_contract_only",
                message=(
                    "This verification establishes a wild-type AnalyseComplex "
                    "output contract only; no mutation-induced DNA-binding change "
                    "was estimated."
                ),
            ),
            FoldXComplexIssue(
                severity=StructureIssueSeverity.INFO,
                code="dna_axis_not_validated",
                message=(
                    "The protein-DNA energetic axis remains beta and scientifically "
                    "unvalidated; ISDS-v1 is unchanged."
                ),
            ),
        )
    )
    return tuple(issues)


def select_run(
    runs: tuple[FoldXProteinDNAComplexRun, ...]
    | list[FoldXProteinDNAComplexRun],
    state: FoldXComplexCoordinateState,
    mode: FoldXComplexGroupingMode,
) -> FoldXProteinDNAComplexRun:
    """Return the unique run for a coordinate-state/grouping-mode pair."""

    matches = [
        item
        for item in runs
        if item.coordinate_state is state and item.grouping_mode is mode
    ]
    if len(matches) != 1:
        raise FoldXDNAContactError(
            "captured run matrix is incomplete or duplicated"
        )
    return matches[0]


def jaccard(left: set[str], right: set[str]) -> float:
    """Return set Jaccard similarity, treating two empty sets as identical."""

    union = left | right
    return len(left & right) / len(union) if union else 1.0
