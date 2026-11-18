"""Validated records for FoldX runtime compatibility and provenance."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from enum import Enum

from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    validate_sha256,
)
from ..domain.provenance import BinaryProvenance

_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")
_ARTIFACT_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


class FoldXIssueSeverity(str, Enum):
    """Severity of a FoldX runtime-inspection observation."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


class FoldXCompatibilityStatus(str, Enum):
    """Compatibility of an inspected binary with the tested COMAVI contract."""

    COMPATIBLE = "compatible"
    REVIEW_REQUIRED = "review_required"
    INCOMPATIBLE = "incompatible"


class FoldXRotabaseStrategy(str, Enum):
    """How FoldX parameter data will be supplied for a future scoring run."""

    EXTERNAL_VERIFIED = "external_verified"
    FOLDX5_AUTO_GENERATED = "foldx5_auto_generated"
    UNRESOLVED = "unresolved"


@dataclass(frozen=True, slots=True)
class FoldXRuntimeIssue(JsonRecordMixin):
    """One machine-readable runtime compatibility observation."""

    severity: FoldXIssueSeverity
    code: str
    message: str
    probe_name: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, FoldXIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "FoldX issue code must contain lowercase letters, digits, and "
                "underscores and begin with a letter"
            )
        message = require_nonempty(self.message, "message")
        probe_name = (
            require_nonempty(self.probe_name, "probe_name")
            if self.probe_name is not None
            else None
        )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "probe_name", probe_name)


@dataclass(frozen=True, slots=True)
class FoldXDataFileProvenance(JsonRecordMixin):
    """Identity of a required FoldX data file without retaining its full path."""

    file_name: str
    sha256: str
    size_bytes: int
    discovery_method: str

    def __post_init__(self) -> None:
        name = require_nonempty(self.file_name, "file_name")
        if not _ARTIFACT_NAME_RE.fullmatch(name):
            raise DomainValidationError("file_name must be a basename without a path")
        if self.size_bytes <= 0:
            raise DomainValidationError("size_bytes must be positive")
        object.__setattr__(self, "file_name", name)
        object.__setattr__(self, "sha256", validate_sha256(self.sha256))
        object.__setattr__(
            self,
            "discovery_method",
            require_nonempty(self.discovery_method, "discovery_method"),
        )


@dataclass(frozen=True, slots=True)
class FoldXProbeSummary(JsonRecordMixin):
    """Outcome of one bounded, non-scoring FoldX metadata probe."""

    probe_name: str
    arguments: tuple[str, ...]
    return_code: int | None
    timed_out: bool
    duration_seconds: float
    stdout_bytes: int
    stderr_bytes: int
    stdout_truncated: bool = False
    stderr_truncated: bool = False

    def __post_init__(self) -> None:
        name = require_nonempty(self.probe_name, "probe_name")
        arguments = tuple(require_nonempty(item, "argument") for item in self.arguments)
        if self.return_code is None and not self.timed_out:
            raise DomainValidationError(
                "a probe without a return code must be marked timed_out"
            )
        if self.duration_seconds < 0 or not math.isfinite(self.duration_seconds):
            raise DomainValidationError(
                "duration_seconds must be finite and nonnegative"
            )
        if self.stdout_bytes < 0 or self.stderr_bytes < 0:
            raise DomainValidationError("probe byte counts cannot be negative")
        object.__setattr__(self, "probe_name", name)
        object.__setattr__(self, "arguments", arguments)


@dataclass(frozen=True, slots=True)
class FoldXRuntimeInspection(JsonRecordMixin):
    """Sanitized identity and capability contract for one FoldX executable."""

    binary: BinaryProvenance
    binary_format: str
    binary_architectures: tuple[str, ...]
    detected_version: str | None
    tested_version: str
    compatibility_status: FoldXCompatibilityStatus
    available_commands: tuple[str, ...]
    capabilities: tuple[str, ...]
    probes: tuple[FoldXProbeSummary, ...]
    issues: tuple[FoldXRuntimeIssue, ...]
    rotabase: FoldXDataFileProvenance | None
    rotabase_strategy: FoldXRotabaseStrategy
    host_system: str
    host_release: str
    host_machine: str
    python_version: str
    timeout_seconds: float
    output_limit_bytes: int
    scoring_smoke_tested: bool = False
    dna_scoring_smoke_tested: bool = False

    def __post_init__(self) -> None:
        status = coerce_enum(
            self.compatibility_status,
            FoldXCompatibilityStatus,
            "compatibility_status",
        )
        rotabase_strategy = coerce_enum(
            self.rotabase_strategy,
            FoldXRotabaseStrategy,
            "rotabase_strategy",
        )
        binary_format = require_nonempty(self.binary_format, "binary_format")
        architectures = tuple(
            sorted(
                {
                    require_nonempty(item, "binary_architecture")
                    for item in self.binary_architectures
                }
            )
        )
        tested = require_nonempty(self.tested_version, "tested_version")
        detected = (
            require_nonempty(self.detected_version, "detected_version")
            if self.detected_version is not None
            else None
        )
        commands = tuple(
            sorted(
                {
                    require_nonempty(item, "command")
                    for item in self.available_commands
                }
            )
        )
        capabilities = tuple(
            sorted({require_nonempty(item, "capability") for item in self.capabilities})
        )
        if len({item.probe_name for item in self.probes}) != len(self.probes):
            raise DomainValidationError("FoldX probe names must be unique")
        if self.timeout_seconds <= 0 or not math.isfinite(self.timeout_seconds):
            raise DomainValidationError("timeout_seconds must be finite and positive")
        if self.output_limit_bytes <= 0:
            raise DomainValidationError("output_limit_bytes must be positive")
        if self.dna_scoring_smoke_tested and not self.scoring_smoke_tested:
            raise DomainValidationError(
                "dna_scoring_smoke_tested requires the base scoring smoke test"
            )
        if (
            rotabase_strategy is FoldXRotabaseStrategy.EXTERNAL_VERIFIED
            and self.rotabase is None
        ):
            raise DomainValidationError(
                "external_verified rotabase strategy requires rotabase provenance"
            )
        if (
            rotabase_strategy is not FoldXRotabaseStrategy.EXTERNAL_VERIFIED
            and self.rotabase is not None
        ):
            raise DomainValidationError(
                "rotabase provenance is only valid for external_verified strategy"
            )
        object.__setattr__(self, "compatibility_status", status)
        object.__setattr__(self, "rotabase_strategy", rotabase_strategy)
        object.__setattr__(self, "binary_format", binary_format)
        object.__setattr__(self, "binary_architectures", architectures)
        object.__setattr__(self, "tested_version", tested)
        object.__setattr__(self, "detected_version", detected)
        object.__setattr__(self, "available_commands", commands)
        object.__setattr__(self, "capabilities", capabilities)
        for field_name in (
            "host_system",
            "host_release",
            "host_machine",
            "python_version",
        ):
            object.__setattr__(
                self,
                field_name,
                require_nonempty(getattr(self, field_name), field_name),
            )

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is FoldXIssueSeverity.ERROR for item in self.issues
        )

    @property
    def base_commands_ready(self) -> bool:
        required = {"RepairPDB", "BuildModel", "Stability", "AnalyseComplex"}
        return required.issubset(self.available_commands)

    @property
    def dna_capable(self) -> bool:
        return (
            "DNAContact" in self.available_commands
            and "complexWithDNA" in self.capabilities
        )

    @property
    def runtime_prerequisites_ready(self) -> bool:
        """Whether metadata prerequisites permit a controlled scoring smoke test."""

        return (
            not self.has_errors
            and self.base_commands_ready
            and self.rotabase_strategy is not FoldXRotabaseStrategy.UNRESOLVED
        )

    @property
    def execution_ready(self) -> bool:
        """Whether the runtime passed prerequisites and a controlled smoke test."""

        return self.runtime_prerequisites_ready and self.scoring_smoke_tested

    @property
    def dna_execution_ready(self) -> bool:
        """Whether DNA execution passed metadata and dedicated smoke-test gates."""

        return (
            self.execution_ready
            and self.dna_capable
            and self.dna_scoring_smoke_tested
        )

    def summary(self) -> dict[str, object]:
        return {
            "binary_name": self.binary.binary_name,
            "binary_sha256": self.binary.sha256,
            "binary_size_bytes": self.binary.size_bytes,
            "binary_format": self.binary_format,
            "binary_architectures": list(self.binary_architectures),
            "reported_version": self.binary.reported_version,
            "detected_version": self.detected_version,
            "tested_version": self.tested_version,
            "compatibility_status": self.compatibility_status.value,
            "base_commands_ready": self.base_commands_ready,
            "dna_capable": self.dna_capable,
            "rotabase_available": self.rotabase is not None,
            "rotabase_strategy": self.rotabase_strategy.value,
            "runtime_prerequisites_ready": self.runtime_prerequisites_ready,
            "scoring_smoke_tested": self.scoring_smoke_tested,
            "execution_ready": self.execution_ready,
            "scientifically_validated": False,
            "dna_scoring_smoke_tested": self.dna_scoring_smoke_tested,
            "dna_execution_ready": self.dna_execution_ready,
            "available_commands": list(self.available_commands),
            "capabilities": list(self.capabilities),
            "probe_count": len(self.probes),
            "error_count": sum(
                item.severity is FoldXIssueSeverity.ERROR for item in self.issues
            ),
            "warning_count": sum(
                item.severity is FoldXIssueSeverity.WARNING for item in self.issues
            ),
            "info_count": sum(
                item.severity is FoldXIssueSeverity.INFO for item in self.issues
            ),
        }
