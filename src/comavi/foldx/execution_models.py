"""Validated records for bounded protein-only FoldX execution."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from enum import Enum

from ..domain import AnalysisAxis, StructuralAxisResult
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from ..domain.provenance import BinaryProvenance, FileProvenance
from .models import FoldXDataFileProvenance, FoldXRotabaseStrategy

_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_SAFE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_SAFE_ARTIFACT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


class FoldXRunStatus(str, Enum):
    """Overall status of one completed FoldX execution bundle."""

    SUCCESS = "success"
    PARTIAL_SUCCESS = "partial_success"
    ENGINE_ERROR = "engine_error"


class FoldXCommandStatus(str, Enum):
    """Outcome of one bounded FoldX subprocess invocation."""

    SUCCESS = "success"
    FAILED = "failed"
    TIMED_OUT = "timed_out"
    OUTPUT_INVALID = "output_invalid"


class FoldXExecutionSeverity(str, Enum):
    """Severity for one execution or parsing observation."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


@dataclass(frozen=True, slots=True)
class FoldXProteinRunSpecification(JsonRecordMixin):
    """Reviewed declaration of one protein-only FoldX mutation run."""

    name: str
    variant_id: str
    system_id: str
    requirement_id: str
    alternate_amino_acid: str
    folding_axis: AnalysisAxis | None = None
    partner_group_ids: tuple[str, ...] = ()
    number_of_runs: int = 5
    run_stability_crosscheck: bool = True
    temperature_kelvin: float = 298.0
    ph: float = 7.0
    ionic_strength: float = 0.05
    move_neighbours: bool = True
    specification_id: str = field(init=False)

    def __post_init__(self) -> None:
        name = require_nonempty(self.name, "name")
        variant_id = require_nonempty(self.variant_id, "variant_id")
        system_id = require_nonempty(self.system_id, "system_id")
        requirement_id = require_nonempty(self.requirement_id, "requirement_id")
        alt = require_nonempty(
            self.alternate_amino_acid,
            "alternate_amino_acid",
        ).upper()
        if alt not in _CANONICAL_AA:
            raise DomainValidationError(
                "alternate_amino_acid must be a canonical one-letter code"
            )
        axis = (
            coerce_enum(self.folding_axis, AnalysisAxis, "folding_axis")
            if self.folding_axis is not None
            else None
        )
        if axis not in {
            None,
            AnalysisAxis.MONOMER_STABILITY,
            AnalysisAxis.COMPLEX_FOLDING,
        }:
            raise DomainValidationError(
                "folding_axis must be monomer_stability, complex_folding, or null"
            )
        partner_groups = tuple(
            require_nonempty(item, "partner_group_id")
            for item in self.partner_group_ids
        )
        if len(set(partner_groups)) != len(partner_groups):
            raise DomainValidationError("partner_group_ids must not contain duplicates")
        if self.run_stability_crosscheck and axis is None:
            raise DomainValidationError(
                "run_stability_crosscheck requires a declared folding_axis"
            )
        if axis is None and not partner_groups:
            raise DomainValidationError(
                "a FoldX run must request a folding axis or a partner group"
            )
        if not 1 <= self.number_of_runs <= 100:
            raise DomainValidationError("number_of_runs must be between 1 and 100")
        for value, field_name, low, high in (
            (self.temperature_kelvin, "temperature_kelvin", 250.0, 400.0),
            (self.ph, "ph", 0.0, 14.0),
            (self.ionic_strength, "ionic_strength", 0.0, 5.0),
        ):
            if not math.isfinite(value) or not low <= value <= high:
                raise DomainValidationError(
                    f"{field_name} must be finite and between {low} and {high}"
                )
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "variant_id", variant_id)
        object.__setattr__(self, "system_id", system_id)
        object.__setattr__(self, "requirement_id", requirement_id)
        object.__setattr__(self, "alternate_amino_acid", alt)
        object.__setattr__(self, "folding_axis", axis)
        object.__setattr__(self, "partner_group_ids", partner_groups)
        object.__setattr__(
            self,
            "specification_id",
            stable_identifier(
                "fxspec",
                name,
                variant_id,
                system_id,
                requirement_id,
                alt,
                axis.value if axis else None,
                *sorted(partner_groups),
                self.number_of_runs,
                self.run_stability_crosscheck,
                self.temperature_kelvin,
                self.ph,
                self.ionic_strength,
                self.move_neighbours,
            ),
        )


@dataclass(frozen=True, slots=True)
class ResolvedFoldXMutation(JsonRecordMixin):
    """One reviewed reference mutation resolved to a FoldX PDB address."""

    requirement_id: str
    assembly_component_id: str
    protein_accession: str
    reference_position: int
    reference_amino_acid: str
    alternate_amino_acid: str
    foldx_chain_id: str
    pdb_residue_number: int
    insertion_code: str | None
    mutation_code: str = field(init=False)
    mutation_id: str = field(init=False)

    def __post_init__(self) -> None:
        requirement_id = require_nonempty(self.requirement_id, "requirement_id")
        component_id = require_nonempty(
            self.assembly_component_id,
            "assembly_component_id",
        )
        accession = require_nonempty(self.protein_accession, "protein_accession")
        if self.reference_position <= 0:
            raise DomainValidationError("reference_position must be positive")
        ref = require_nonempty(
            self.reference_amino_acid,
            "reference_amino_acid",
        ).upper()
        alt = require_nonempty(
            self.alternate_amino_acid,
            "alternate_amino_acid",
        ).upper()
        if ref not in _CANONICAL_AA or alt not in _CANONICAL_AA:
            raise DomainValidationError(
                "reference and alternate amino acids must be canonical"
            )
        if ref == alt:
            raise DomainValidationError(
                "alternate_amino_acid must differ from reference_amino_acid"
            )
        chain = require_nonempty(self.foldx_chain_id, "foldx_chain_id")
        if len(chain) != 1 or not chain.isalnum():
            raise DomainValidationError(
                "foldx_chain_id must be one alphanumeric character"
            )
        if self.pdb_residue_number <= 0 or self.pdb_residue_number > 9999:
            raise DomainValidationError(
                "protein-only FoldX execution currently requires a positive "
                "legacy-PDB residue number no greater than 9999"
            )
        insertion = self.insertion_code.strip() if self.insertion_code else None
        if insertion is not None:
            raise DomainValidationError(
                "protein-only FoldX execution does not yet support insertion codes"
            )
        mutation_code = f"{ref}{chain}{self.pdb_residue_number}{alt}"
        object.__setattr__(self, "requirement_id", requirement_id)
        object.__setattr__(self, "assembly_component_id", component_id)
        object.__setattr__(self, "protein_accession", accession)
        object.__setattr__(self, "reference_amino_acid", ref)
        object.__setattr__(self, "alternate_amino_acid", alt)
        object.__setattr__(self, "foldx_chain_id", chain)
        object.__setattr__(self, "insertion_code", insertion)
        object.__setattr__(self, "mutation_code", mutation_code)
        object.__setattr__(
            self,
            "mutation_id",
            stable_identifier(
                "fxmut",
                requirement_id,
                component_id,
                accession,
                self.reference_position,
                ref,
                alt,
                chain,
                self.pdb_residue_number,
            ),
        )


@dataclass(frozen=True, slots=True)
class ResolvedPartnerPair(JsonRecordMixin):
    """One explicit target-versus-partner pair for AnalyseComplex."""

    partner_group_id: str
    label: str
    target_component_id: str
    partner_component_id: str
    target_chain_id: str
    partner_chain_id: str
    analyse_complex_chains: str = field(init=False)

    def __post_init__(self) -> None:
        partner_group_id = require_nonempty(
            self.partner_group_id,
            "partner_group_id",
        )
        label = require_nonempty(self.label, "label")
        target = require_nonempty(self.target_component_id, "target_component_id")
        partner = require_nonempty(
            self.partner_component_id,
            "partner_component_id",
        )
        if target == partner:
            raise DomainValidationError(
                "target_component_id and partner_component_id must differ"
            )
        target_chain = require_nonempty(self.target_chain_id, "target_chain_id")
        partner_chain = require_nonempty(self.partner_chain_id, "partner_chain_id")
        for chain in (target_chain, partner_chain):
            if len(chain) != 1 or not chain.isalnum():
                raise DomainValidationError(
                    "AnalyseComplex chain IDs must be one alphanumeric character"
                )
        if target_chain == partner_chain:
            raise DomainValidationError(
                "target and partner chains must have distinct FoldX chain IDs"
            )
        object.__setattr__(self, "partner_group_id", partner_group_id)
        object.__setattr__(self, "label", label)
        object.__setattr__(self, "target_component_id", target)
        object.__setattr__(self, "partner_component_id", partner)
        object.__setattr__(self, "target_chain_id", target_chain)
        object.__setattr__(self, "partner_chain_id", partner_chain)
        object.__setattr__(
            self,
            "analyse_complex_chains",
            f"{target_chain},{partner_chain}",
        )


@dataclass(frozen=True, slots=True)
class FoldXCommandRecord(JsonRecordMixin):
    """Sanitized provenance for one FoldX subprocess invocation."""

    step_id: str
    command_name: str
    arguments: tuple[str, ...]
    status: FoldXCommandStatus
    return_code: int | None
    timed_out: bool
    duration_seconds: float
    stdout_sha256: str
    stderr_sha256: str
    stdout_bytes: int
    stderr_bytes: int
    stdout_truncated: bool
    stderr_truncated: bool
    expected_outputs: tuple[str, ...]
    observed_outputs: tuple[str, ...]

    def __post_init__(self) -> None:
        step_id = require_nonempty(self.step_id, "step_id")
        command_name = require_nonempty(self.command_name, "command_name")
        arguments = tuple(require_nonempty(item, "argument") for item in self.arguments)
        status = coerce_enum(self.status, FoldXCommandStatus, "status")
        if self.return_code is None and not self.timed_out:
            raise DomainValidationError(
                "a command without a return code must be marked timed_out"
            )
        if self.duration_seconds < 0 or not math.isfinite(self.duration_seconds):
            raise DomainValidationError(
                "duration_seconds must be finite and nonnegative"
            )
        if self.stdout_bytes < 0 or self.stderr_bytes < 0:
            raise DomainValidationError("command byte counts cannot be negative")
        expected = tuple(
            require_nonempty(item, "expected_output") for item in self.expected_outputs
        )
        observed = tuple(
            require_nonempty(item, "observed_output") for item in self.observed_outputs
        )
        for item in (*expected, *observed):
            if not _SAFE_ARTIFACT_RE.fullmatch(item):
                raise DomainValidationError(
                    "FoldX output names must be safe basenames without paths"
                )
        if status is FoldXCommandStatus.SUCCESS:
            if self.timed_out or self.return_code != 0:
                raise DomainValidationError(
                    "successful command records require return_code 0 and no timeout"
                )
        object.__setattr__(self, "step_id", step_id)
        object.__setattr__(self, "command_name", command_name)
        object.__setattr__(self, "arguments", arguments)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "stdout_sha256", validate_sha256(self.stdout_sha256))
        object.__setattr__(self, "stderr_sha256", validate_sha256(self.stderr_sha256))
        object.__setattr__(self, "expected_outputs", expected)
        object.__setattr__(self, "observed_outputs", observed)


@dataclass(frozen=True, slots=True)
class FoldXExecutionIssue(JsonRecordMixin):
    """One machine-readable execution, parsing, or validation observation."""

    severity: FoldXExecutionSeverity
    code: str
    message: str
    step_id: str | None = None
    artifact_name: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, FoldXExecutionSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _SAFE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "execution issue code must begin with a lowercase letter and "
                "contain lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        step_id = (
            require_nonempty(self.step_id, "step_id")
            if self.step_id is not None
            else None
        )
        artifact = (
            require_nonempty(self.artifact_name, "artifact_name")
            if self.artifact_name is not None
            else None
        )
        if artifact is not None and not _SAFE_ARTIFACT_RE.fullmatch(artifact):
            raise DomainValidationError("artifact_name must be a safe basename")
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "step_id", step_id)
        object.__setattr__(self, "artifact_name", artifact)


@dataclass(frozen=True, slots=True)
class FoldXEnergyObservation(JsonRecordMixin):
    """One raw or derived FoldX energy value retained in tidy form."""

    metric_name: str
    structure_role: str
    value: float
    units: str
    source_artifact: str
    replicate_index: int | None = None
    partner_group_id: str | None = None

    def __post_init__(self) -> None:
        metric = require_nonempty(self.metric_name, "metric_name")
        role = require_nonempty(self.structure_role, "structure_role")
        units = require_nonempty(self.units, "units")
        artifact = require_nonempty(self.source_artifact, "source_artifact")
        if not _SAFE_ARTIFACT_RE.fullmatch(artifact):
            raise DomainValidationError("source_artifact must be a safe basename")
        if not math.isfinite(self.value):
            raise DomainValidationError("energy observation value must be finite")
        if self.replicate_index is not None and self.replicate_index <= 0:
            raise DomainValidationError("replicate_index must be positive")
        partner_group = (
            require_nonempty(self.partner_group_id, "partner_group_id")
            if self.partner_group_id is not None
            else None
        )
        object.__setattr__(self, "metric_name", metric)
        object.__setattr__(self, "structure_role", role)
        object.__setattr__(self, "units", units)
        object.__setattr__(self, "source_artifact", artifact)
        object.__setattr__(self, "partner_group_id", partner_group)


@dataclass(frozen=True, slots=True)
class FoldXProteinExecution(JsonRecordMixin):
    """Canonical record for one completed protein-only FoldX run."""

    run_id: str
    run_fingerprint: str
    status: FoldXRunStatus
    specification: FoldXProteinRunSpecification
    resolved_mutation: ResolvedFoldXMutation
    view_id: str
    view_manifest_sha256: str
    runtime_manifest_sha256: str
    binary: BinaryProvenance
    rotabase: FoldXDataFileProvenance | None
    rotabase_strategy: FoldXRotabaseStrategy
    commands: tuple[FoldXCommandRecord, ...]
    observations: tuple[FoldXEnergyObservation, ...]
    results: tuple[StructuralAxisResult, ...]
    artifacts: tuple[FileProvenance, ...]
    issues: tuple[FoldXExecutionIssue, ...]
    runtime_scoring_smoke_tested_before_run: bool
    runtime_execution_ready_before_run: bool
    scientifically_validated: bool = False

    def __post_init__(self) -> None:
        run_id = require_nonempty(self.run_id, "run_id")
        fingerprint = validate_sha256(
            self.run_fingerprint,
            "run_fingerprint",
        )
        status = coerce_enum(self.status, FoldXRunStatus, "status")
        view_id = require_nonempty(self.view_id, "view_id")
        view_manifest_sha = validate_sha256(
            self.view_manifest_sha256,
            "view_manifest_sha256",
        )
        runtime_manifest_sha = validate_sha256(
            self.runtime_manifest_sha256,
            "runtime_manifest_sha256",
        )
        rotabase_strategy = coerce_enum(
            self.rotabase_strategy,
            FoldXRotabaseStrategy,
            "rotabase_strategy",
        )
        if (
            rotabase_strategy is FoldXRotabaseStrategy.EXTERNAL_VERIFIED
            and self.rotabase is None
        ):
            raise DomainValidationError(
                "external_verified rotabase strategy requires rotabase provenance"
            )
        if rotabase_strategy is FoldXRotabaseStrategy.UNRESOLVED:
            raise DomainValidationError(
                "protein-only FoldX execution cannot use an unresolved rotabase strategy"
            )
        step_ids = [item.step_id for item in self.commands]
        if len(step_ids) != len(set(step_ids)):
            raise DomainValidationError("FoldX command step IDs must be unique")
        artifact_paths = [item.relative_path for item in self.artifacts]
        if len(artifact_paths) != len(set(artifact_paths)):
            raise DomainValidationError("FoldX artifact relative paths must be unique")
        has_errors = any(
            item.severity is FoldXExecutionSeverity.ERROR for item in self.issues
        )
        successful_results = sum(
            item.status.value == "success" for item in self.results
        )
        if (
            self.runtime_execution_ready_before_run
            and not self.runtime_scoring_smoke_tested_before_run
        ):
            raise DomainValidationError(
                "runtime_execution_ready_before_run requires a prior scoring "
                "smoke test"
            )
        if self.scientifically_validated and not self.runtime_execution_ready_before_run:
            raise DomainValidationError(
                "scientifically_validated requires a previously execution-ready runtime"
            )
        if status is FoldXRunStatus.SUCCESS:
            if has_errors or not self.results or successful_results != len(self.results):
                raise DomainValidationError(
                    "successful FoldX runs require only successful results and no errors"
                )
        elif status is FoldXRunStatus.PARTIAL_SUCCESS:
            if not has_errors or successful_results == 0:
                raise DomainValidationError(
                    "partial_success requires at least one successful result and an error"
                )
        elif status is FoldXRunStatus.ENGINE_ERROR:
            if not has_errors or successful_results:
                raise DomainValidationError(
                    "engine_error requires an error and no successful results"
                )
        object.__setattr__(self, "run_id", run_id)
        object.__setattr__(self, "run_fingerprint", fingerprint)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "view_id", view_id)
        object.__setattr__(self, "view_manifest_sha256", view_manifest_sha)
        object.__setattr__(self, "runtime_manifest_sha256", runtime_manifest_sha)
        object.__setattr__(self, "rotabase_strategy", rotabase_strategy)

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is FoldXExecutionSeverity.ERROR for item in self.issues
        )

    def summary(self) -> dict[str, object]:
        issue_counts = {item.value: 0 for item in FoldXExecutionSeverity}
        for issue in self.issues:
            issue_counts[issue.severity.value] += 1
        return {
            "run_id": self.run_id,
            "run_fingerprint": self.run_fingerprint,
            "status": self.status.value,
            "specification_id": self.specification.specification_id,
            "variant_id": self.specification.variant_id,
            "system_id": self.specification.system_id,
            "view_id": self.view_id,
            "mutation_code": self.resolved_mutation.mutation_code,
            "command_count": len(self.commands),
            "observation_count": len(self.observations),
            "result_count": len(self.results),
            "artifact_count": len(self.artifacts),
            "runtime_scoring_smoke_tested_before_run": (
                self.runtime_scoring_smoke_tested_before_run
            ),
            "runtime_execution_ready_before_run": (
                self.runtime_execution_ready_before_run
            ),
            "rotabase_strategy": self.rotabase_strategy.value,
            "rotabase_materialized": self.rotabase is not None,
            "successful_execution_observed": self.status is FoldXRunStatus.SUCCESS,
            "scientifically_validated": self.scientifically_validated,
            "error_count": issue_counts[FoldXExecutionSeverity.ERROR.value],
            "warning_count": issue_counts[FoldXExecutionSeverity.WARNING.value],
            "info_count": issue_counts[FoldXExecutionSeverity.INFO.value],
        }
