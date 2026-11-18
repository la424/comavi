"""Domain records for FoldX protein-DNA AnalyseComplex verification.

These records describe a wild-type FoldX ``AnalyseComplex`` output contract.
They do not represent a mutation effect, a validated protein-DNA binding
energy model, or an ISDS-v1 axis.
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

_CHAIN_GROUP_RE = re.compile(r"^[A-Za-z0-9]+$")
_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_INTERFACE_TOKEN_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]-?\d+[A-Za-z0-9]?$")


class FoldXComplexCoordinateState(str, Enum):
    """Coordinate state supplied to AnalyseComplex."""

    PREPARED = "prepared"
    REPAIRED = "repaired"


class FoldXComplexGroupingMode(str, Enum):
    """How the protein and DNA groups were selected."""

    AUTOMATIC_DNA = "automatic_dna"
    EXPLICIT = "explicit"


class FoldXComplexVerificationStatus(str, Enum):
    """Outcome of a captured wild-type contract verification."""

    COMPLETE = "complete"
    REVIEW_REQUIRED = "review_required"
    FAILED = "failed"


@dataclass(frozen=True, slots=True)
class FoldXComplexEnergyTerm(JsonRecordMixin):
    """One named FoldX interaction-energy component."""

    name: str
    value: float
    term_id: str = field(init=False)

    def __post_init__(self) -> None:
        name = require_nonempty(self.name, "name")
        value = _finite(self.value, "value")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "value", value)
        object.__setattr__(self, "term_id", stable_identifier("fxterm", name, value))


@dataclass(frozen=True, slots=True)
class FoldXProteinDNAComplexRun(JsonRecordMixin):
    """Normalized FoldX AnalyseComplex result for one coordinate/grouping run."""

    coordinate_state: FoldXComplexCoordinateState
    grouping_mode: FoldXComplexGroupingMode
    source_pdb_name: str
    source_pdb_sha256: str
    summary_sha256: str
    interaction_sha256: str
    individual_energies_sha256: str
    interface_residues_sha256: str
    protein_chain_group: str
    dna_chain_group: str
    reported_group1: str
    reported_group2: str
    intraclashes_protein: float
    intraclashes_dna: float
    stability_protein: float
    stability_dna: float
    interaction_energy: float
    energy_terms: tuple[FoldXComplexEnergyTerm, ...]
    number_of_residues: int
    interface_residue_count: int
    interface_residue_tokens: tuple[str, ...]
    interface_residues_clashing: int
    interface_residues_vdw_clashing: int
    interface_residues_bb_clashing: int
    run_id: str = field(init=False)

    def __post_init__(self) -> None:
        state = coerce_enum(
            self.coordinate_state,
            FoldXComplexCoordinateState,
            "coordinate_state",
        )
        mode = coerce_enum(
            self.grouping_mode,
            FoldXComplexGroupingMode,
            "grouping_mode",
        )
        pdb_name = require_nonempty(self.source_pdb_name, "source_pdb_name")
        if "/" in pdb_name or "\\" in pdb_name:
            raise DomainValidationError("source_pdb_name must be a base name")
        protein = _chain_group(self.protein_chain_group, "protein_chain_group")
        dna = _chain_group(self.dna_chain_group, "dna_chain_group")
        if set(protein) & set(dna):
            raise DomainValidationError("protein and DNA chain groups must not overlap")
        group1 = _chain_group(self.reported_group1, "reported_group1")
        group2 = _chain_group(self.reported_group2, "reported_group2")
        if {group1, group2} != {protein, dna}:
            raise DomainValidationError(
                "reported groups must equal the normalized protein and DNA groups"
            )
        hashes = {
            "source_pdb_sha256": self.source_pdb_sha256,
            "summary_sha256": self.summary_sha256,
            "interaction_sha256": self.interaction_sha256,
            "individual_energies_sha256": self.individual_energies_sha256,
            "interface_residues_sha256": self.interface_residues_sha256,
        }
        normalized_hashes = {
            name: validate_sha256(value, name) for name, value in hashes.items()
        }
        numeric = {
            "intraclashes_protein": self.intraclashes_protein,
            "intraclashes_dna": self.intraclashes_dna,
            "stability_protein": self.stability_protein,
            "stability_dna": self.stability_dna,
            "interaction_energy": self.interaction_energy,
        }
        for name, value in numeric.items():
            _finite(value, name)
        if not all(isinstance(item, FoldXComplexEnergyTerm) for item in self.energy_terms):
            raise DomainValidationError(
                "energy_terms must contain FoldXComplexEnergyTerm records"
            )
        term_names = [item.name for item in self.energy_terms]
        if len(term_names) != len(set(term_names)):
            raise DomainValidationError("energy_terms must have unique names")
        if term_names != sorted(term_names):
            raise DomainValidationError("energy_terms must be sorted by name")
        for name in (
            "number_of_residues",
            "interface_residue_count",
            "interface_residues_clashing",
            "interface_residues_vdw_clashing",
            "interface_residues_bb_clashing",
        ):
            _nonnegative_integer(getattr(self, name), name)
        tokens = tuple(
            require_nonempty(item, "interface_residue_token")
            for item in self.interface_residue_tokens
        )
        if len(tokens) != len(set(tokens)):
            raise DomainValidationError("interface_residue_tokens must be unique")
        if any(not _INTERFACE_TOKEN_RE.fullmatch(item) for item in tokens):
            raise DomainValidationError("interface_residue_tokens contain an invalid token")
        if len(tokens) != self.interface_residue_count:
            raise DomainValidationError(
                "interface_residue_count must equal the number of unique tokens"
            )
        if any(item[1] not in protein + dna for item in tokens):
            raise DomainValidationError(
                "interface residue lies outside the declared protein/DNA groups"
            )
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "grouping_mode", mode)
        object.__setattr__(self, "source_pdb_name", pdb_name)
        object.__setattr__(self, "protein_chain_group", protein)
        object.__setattr__(self, "dna_chain_group", dna)
        object.__setattr__(self, "reported_group1", group1)
        object.__setattr__(self, "reported_group2", group2)
        for name, value in normalized_hashes.items():
            object.__setattr__(self, name, value)
        object.__setattr__(self, "interface_residue_tokens", tokens)
        object.__setattr__(
            self,
            "run_id",
            stable_identifier(
                "fxpdna",
                state.value,
                mode.value,
                normalized_hashes["source_pdb_sha256"],
                normalized_hashes["interaction_sha256"],
                protein,
                dna,
                self.interaction_energy,
            ),
        )

    @property
    def protein_interface_tokens(self) -> tuple[str, ...]:
        return tuple(
            item
            for item in self.interface_residue_tokens
            if item[1] in self.protein_chain_group
        )

    @property
    def dna_interface_tokens(self) -> tuple[str, ...]:
        return tuple(
            item
            for item in self.interface_residue_tokens
            if item[1] in self.dna_chain_group
        )

    def energy_term_map(self) -> dict[str, float]:
        return {item.name: item.value for item in self.energy_terms}


@dataclass(frozen=True, slots=True)
class FoldXComplexGroupingComparison(JsonRecordMixin):
    """Automatic DNA grouping compared with explicit reviewed chain groups."""

    coordinate_state: FoldXComplexCoordinateState
    automatic_run_id: str
    explicit_run_id: str
    interaction_energy_absolute_difference: float
    maximum_energy_term_absolute_difference: float
    maximum_group_stability_absolute_difference: float
    maximum_intraclashes_absolute_difference: float
    interface_sets_equal: bool
    within_tolerance: bool
    comparison_id: str = field(init=False)

    def __post_init__(self) -> None:
        state = coerce_enum(self.coordinate_state, FoldXComplexCoordinateState, "coordinate_state")
        automatic = require_nonempty(self.automatic_run_id, "automatic_run_id")
        explicit = require_nonempty(self.explicit_run_id, "explicit_run_id")
        for name in (
            "interaction_energy_absolute_difference",
            "maximum_energy_term_absolute_difference",
            "maximum_group_stability_absolute_difference",
            "maximum_intraclashes_absolute_difference",
        ):
            value = _finite(getattr(self, name), name)
            if value < 0:
                raise DomainValidationError(f"{name} must be nonnegative")
        if not isinstance(self.interface_sets_equal, bool):
            raise DomainValidationError("interface_sets_equal must be boolean")
        if not isinstance(self.within_tolerance, bool):
            raise DomainValidationError("within_tolerance must be boolean")
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "automatic_run_id", automatic)
        object.__setattr__(self, "explicit_run_id", explicit)
        object.__setattr__(
            self,
            "comparison_id",
            stable_identifier("fxgrp", state.value, automatic, explicit),
        )


@dataclass(frozen=True, slots=True)
class FoldXComplexCoordinateSensitivity(JsonRecordMixin):
    """Prepared-versus-repaired wild-type protein-DNA sensitivity."""

    prepared_run_id: str
    repaired_run_id: str
    prepared_interaction_energy: float
    repaired_interaction_energy: float
    interaction_energy_change: float
    interaction_energy_sign_changed: bool
    prepared_interface_residue_count: int
    repaired_interface_residue_count: int
    interface_intersection_count: int
    interface_prepared_only_count: int
    interface_repaired_only_count: int
    interface_jaccard: float
    protein_interface_jaccard: float
    dna_interface_jaccard: float
    target_interface_jaccard: float | None
    prepared_target_interface_tokens: tuple[str, ...]
    repaired_target_interface_tokens: tuple[str, ...]
    energy_term_changes: tuple[FoldXComplexEnergyTerm, ...]
    sensitivity_id: str = field(init=False)

    def __post_init__(self) -> None:
        prepared = require_nonempty(self.prepared_run_id, "prepared_run_id")
        repaired = require_nonempty(self.repaired_run_id, "repaired_run_id")
        for name in (
            "prepared_interaction_energy",
            "repaired_interaction_energy",
            "interaction_energy_change",
            "interface_jaccard",
            "protein_interface_jaccard",
            "dna_interface_jaccard",
        ):
            _finite(getattr(self, name), name)
        if self.target_interface_jaccard is not None:
            _finite(self.target_interface_jaccard, "target_interface_jaccard")
        for name in (
            "interface_jaccard",
            "protein_interface_jaccard",
            "dna_interface_jaccard",
            "target_interface_jaccard",
        ):
            value = getattr(self, name)
            if value is not None and not 0 <= value <= 1:
                raise DomainValidationError(f"{name} must be between zero and one")
        for name in (
            "prepared_interface_residue_count",
            "repaired_interface_residue_count",
            "interface_intersection_count",
            "interface_prepared_only_count",
            "interface_repaired_only_count",
        ):
            _nonnegative_integer(getattr(self, name), name)
        if not isinstance(self.interaction_energy_sign_changed, bool):
            raise DomainValidationError("interaction_energy_sign_changed must be boolean")
        if not all(isinstance(item, FoldXComplexEnergyTerm) for item in self.energy_term_changes):
            raise DomainValidationError(
                "energy_term_changes must contain FoldXComplexEnergyTerm records"
            )
        if [item.name for item in self.energy_term_changes] != sorted(
            item.name for item in self.energy_term_changes
        ):
            raise DomainValidationError("energy_term_changes must be sorted by name")
        object.__setattr__(self, "prepared_run_id", prepared)
        object.__setattr__(self, "repaired_run_id", repaired)
        object.__setattr__(
            self,
            "prepared_target_interface_tokens",
            tuple(self.prepared_target_interface_tokens),
        )
        object.__setattr__(
            self,
            "repaired_target_interface_tokens",
            tuple(self.repaired_target_interface_tokens),
        )
        object.__setattr__(
            self,
            "sensitivity_id",
            stable_identifier("fxsens", prepared, repaired),
        )


@dataclass(frozen=True, slots=True)
class FoldXComplexIssue(JsonRecordMixin):
    """One machine-readable verification finding."""

    severity: StructureIssueSeverity
    code: str
    message: str
    coordinate_state: FoldXComplexCoordinateState | None = None
    run_id: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError("invalid issue code")
        message = require_nonempty(self.message, "message")
        state = (
            coerce_enum(self.coordinate_state, FoldXComplexCoordinateState, "coordinate_state")
            if self.coordinate_state is not None
            else None
        )
        run_id = require_nonempty(self.run_id, "run_id") if self.run_id is not None else None
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "coordinate_state", state)
        object.__setattr__(self, "run_id", run_id)


@dataclass(frozen=True, slots=True)
class FoldXComplexCaptureResult(JsonRecordMixin):
    """Verified wild-type protein-DNA AnalyseComplex capture."""

    capture_id: str
    analysis_view_manifest_sha256: str
    view_id: str
    target_component_id: str
    target_foldx_chain_id: str
    foldx_binary_name: str
    foldx_binary_sha256: str
    protein_chain_group: str
    dna_chain_group: str
    runs: tuple[FoldXProteinDNAComplexRun, ...]
    grouping_comparisons: tuple[FoldXComplexGroupingComparison, ...]
    coordinate_sensitivity: FoldXComplexCoordinateSensitivity
    issues: tuple[FoldXComplexIssue, ...]
    status: FoldXComplexVerificationStatus
    specification: str
    engine_version: str
    schema_version: int
    result_id: str = field(init=False)

    def __post_init__(self) -> None:
        capture_id = require_nonempty(self.capture_id, "capture_id")
        view_sha = validate_sha256(
            self.analysis_view_manifest_sha256,
            "analysis_view_manifest_sha256",
        )
        view_id = require_nonempty(self.view_id, "view_id")
        target = require_nonempty(self.target_component_id, "target_component_id")
        target_chain = _chain_group(self.target_foldx_chain_id, "target_foldx_chain_id")
        if len(target_chain) != 1:
            raise DomainValidationError("target_foldx_chain_id must be one chain")
        binary_name = require_nonempty(self.foldx_binary_name, "foldx_binary_name")
        binary_sha = validate_sha256(self.foldx_binary_sha256, "foldx_binary_sha256")
        protein = _chain_group(self.protein_chain_group, "protein_chain_group")
        dna = _chain_group(self.dna_chain_group, "dna_chain_group")
        if target_chain not in protein:
            raise DomainValidationError("target FoldX chain must be in protein group")
        if len(self.runs) != 4:
            raise DomainValidationError("runs must contain four captured runs")
        expected = {
            (state, mode)
            for state in FoldXComplexCoordinateState
            for mode in FoldXComplexGroupingMode
        }
        observed = {(item.coordinate_state, item.grouping_mode) for item in self.runs}
        if observed != expected:
            raise DomainValidationError("runs must cover both states and both grouping modes")
        if len(self.grouping_comparisons) != 2:
            raise DomainValidationError("grouping_comparisons must contain two records")
        if not isinstance(self.coordinate_sensitivity, FoldXComplexCoordinateSensitivity):
            raise DomainValidationError("coordinate_sensitivity has the wrong type")
        if not all(isinstance(item, FoldXComplexIssue) for item in self.issues):
            raise DomainValidationError("issues must contain FoldXComplexIssue records")
        status = coerce_enum(self.status, FoldXComplexVerificationStatus, "status")
        specification = require_nonempty(self.specification, "specification")
        engine_version = require_nonempty(self.engine_version, "engine_version")
        if self.schema_version <= 0:
            raise DomainValidationError("schema_version must be positive")
        errors = sum(item.severity is StructureIssueSeverity.ERROR for item in self.issues)
        warnings = sum(item.severity is StructureIssueSeverity.WARNING for item in self.issues)
        expected_status = (
            FoldXComplexVerificationStatus.FAILED
            if errors
            else (
                FoldXComplexVerificationStatus.REVIEW_REQUIRED
                if warnings
                else FoldXComplexVerificationStatus.COMPLETE
            )
        )
        if status is not expected_status:
            raise DomainValidationError("status disagrees with issue severities")
        object.__setattr__(self, "capture_id", capture_id)
        object.__setattr__(self, "analysis_view_manifest_sha256", view_sha)
        object.__setattr__(self, "view_id", view_id)
        object.__setattr__(self, "target_component_id", target)
        object.__setattr__(self, "target_foldx_chain_id", target_chain)
        object.__setattr__(self, "foldx_binary_name", binary_name)
        object.__setattr__(self, "foldx_binary_sha256", binary_sha)
        object.__setattr__(self, "protein_chain_group", protein)
        object.__setattr__(self, "dna_chain_group", dna)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "specification", specification)
        object.__setattr__(self, "engine_version", engine_version)
        object.__setattr__(
            self,
            "result_id",
            stable_identifier(
                "fxpdnaresult",
                capture_id,
                view_sha,
                binary_sha,
                tuple(item.run_id for item in self.runs),
                self.coordinate_sensitivity.sensitivity_id,
                specification,
                engine_version,
                self.schema_version,
            ),
        )

    @property
    def has_errors(self) -> bool:
        return any(item.severity is StructureIssueSeverity.ERROR for item in self.issues)

    def summary(self) -> dict[str, object]:
        counts = {severity.value: 0 for severity in StructureIssueSeverity}
        for item in self.issues:
            counts[item.severity.value] += 1
        repaired = next(
            item
            for item in self.runs
            if item.coordinate_state is FoldXComplexCoordinateState.REPAIRED
            and item.grouping_mode is FoldXComplexGroupingMode.EXPLICIT
        )
        prepared = next(
            item
            for item in self.runs
            if item.coordinate_state is FoldXComplexCoordinateState.PREPARED
            and item.grouping_mode is FoldXComplexGroupingMode.EXPLICIT
        )
        return {
            "result_id": self.result_id,
            "capture_id": self.capture_id,
            "status": self.status.value,
            "specification": self.specification,
            "view_id": self.view_id,
            "target_component_id": self.target_component_id,
            "target_foldx_chain_id": self.target_foldx_chain_id,
            "foldx_binary_sha256": self.foldx_binary_sha256,
            "protein_chain_group": self.protein_chain_group,
            "dna_chain_group": self.dna_chain_group,
            "automatic_explicit_equivalent": all(
                item.within_tolerance for item in self.grouping_comparisons
            ),
            "prepared_interaction_energy": prepared.interaction_energy,
            "repaired_interaction_energy": repaired.interaction_energy,
            "interaction_energy_change": self.coordinate_sensitivity.interaction_energy_change,
            "interaction_energy_sign_changed": (
                self.coordinate_sensitivity.interaction_energy_sign_changed
            ),
            "prepared_interface_residue_count": prepared.interface_residue_count,
            "repaired_interface_residue_count": repaired.interface_residue_count,
            "interface_jaccard": self.coordinate_sensitivity.interface_jaccard,
            "target_interface_jaccard": self.coordinate_sensitivity.target_interface_jaccard,
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
        }


@dataclass(frozen=True, slots=True)
class FoldXComplexCaptureBundle:
    result: FoldXComplexCaptureResult
    capture_context: dict[str, object]
    retained_files: tuple[tuple[str, bytes], ...]


@dataclass(frozen=True, slots=True)
class FoldXComplexVerificationOutcome(JsonRecordMixin):
    output_directory: str
    summary: dict[str, object]


def _chain_group(value: str, field_name: str) -> str:
    cleaned = require_nonempty(value, field_name)
    if not _CHAIN_GROUP_RE.fullmatch(cleaned):
        raise DomainValidationError(f"{field_name} must contain alphanumeric chain IDs")
    if len(set(cleaned)) != len(cleaned):
        raise DomainValidationError(f"{field_name} must not repeat chain IDs")
    return cleaned


def _finite(value: float, field_name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise DomainValidationError(f"{field_name} must be numeric")
    converted = float(value)
    if not math.isfinite(converted):
        raise DomainValidationError(f"{field_name} must be finite")
    return converted


def _nonnegative_integer(value: int, field_name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise DomainValidationError(f"{field_name} must be a nonnegative integer")
    return value
