"""Domain records for fresh FoldX protein-runtime attestation."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path

from ..domain.common import JsonRecordMixin


class FoldXParityStatus(str, Enum):
    """Overall state of one fresh runtime attestation."""

    PASS = "pass"
    REVIEW_REQUIRED = "review_required"
    FAIL = "fail"


class FoldXParitySeverity(str, Enum):
    """Severity of one runtime-attestation finding."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


@dataclass(frozen=True, slots=True)
class FoldXParityIssue(JsonRecordMixin):
    """One structured finding from fresh runtime parity testing."""

    severity: FoldXParitySeverity
    code: str
    message: str
    view_name: str | None = None
    repeat_index: int | None = None


@dataclass(frozen=True, slots=True)
class FoldXParityRun(JsonRecordMixin):
    """One verified COMAVI v8 execution used by the attestation."""

    view_name: str
    repeat_index: int
    relative_directory: str
    status: str
    run_id: str | None
    run_fingerprint: str | None
    result_count: int
    error_count: int
    warning_count: int


@dataclass(frozen=True, slots=True)
class FoldXParityMetric(JsonRecordMixin):
    """One historical-value and repeatability comparison."""

    metric_name: str
    view_name: str
    axis: str
    partner_group_id: str | None
    units: str
    expected_value: float
    observed_values: tuple[float, ...]
    observed_mean: float | None
    maximum_repeat_difference: float | None
    absolute_historical_difference: float | None
    repeatable: bool
    historical_parity: bool


@dataclass(frozen=True, slots=True)
class FoldXRuntimeAttestation(JsonRecordMixin):
    """Canonical record for one fresh FoldX protein-runtime attestation."""

    attestation_id: str
    status: FoldXParityStatus
    engine_version: str
    schema_version: int
    fixture_scope: str
    fixture_manifest_sha256: str
    binary_name: str
    binary_sha256: str
    reported_version: str | None
    compatibility_status: str
    rotabase_strategy: str
    repeats: int
    expected_tolerance: float
    repeat_tolerance: float
    runs: tuple[FoldXParityRun, ...]
    metrics: tuple[FoldXParityMetric, ...]
    issues: tuple[FoldXParityIssue, ...]
    fresh_execution_observed: bool
    runtime_execution_attested: bool
    historical_parity_established: bool
    scientifically_validated: bool = False

    def summary(self) -> dict[str, object]:
        counts = {
            severity.value: sum(
                issue.severity is severity for issue in self.issues
            )
            for severity in FoldXParitySeverity
        }
        return {
            "attestation_id": self.attestation_id,
            "status": self.status.value,
            "binary_name": self.binary_name,
            "binary_sha256": self.binary_sha256,
            "reported_version": self.reported_version,
            "compatibility_status": self.compatibility_status,
            "rotabase_strategy": self.rotabase_strategy,
            "repeats": self.repeats,
            "run_count": len(self.runs),
            "metric_count": len(self.metrics),
            "issue_counts": counts,
            "fresh_execution_observed": self.fresh_execution_observed,
            "runtime_execution_attested": self.runtime_execution_attested,
            "historical_parity_established": (
                self.historical_parity_established
            ),
            "scientifically_validated": self.scientifically_validated,
            "metrics": {
                item.metric_name: {
                    "expected": item.expected_value,
                    "observed_mean": item.observed_mean,
                    "maximum_repeat_difference": (
                        item.maximum_repeat_difference
                    ),
                    "absolute_historical_difference": (
                        item.absolute_historical_difference
                    ),
                    "repeatable": item.repeatable,
                    "historical_parity": item.historical_parity,
                }
                for item in self.metrics
            },
        }


@dataclass(frozen=True, slots=True)
class FoldXRuntimeAttestationOutcome:
    """Output location and summary of one completed attestation."""

    output_directory: Path
    summary: dict[str, object]


@dataclass(frozen=True, slots=True)
class ParityFixtureView:
    """One prepared view and run specification in a parity fixture."""

    name: str
    view_directory: Path
    specification_path: Path


@dataclass(frozen=True, slots=True)
class ParityMetricExpectation:
    """One expected structural-axis value in a parity fixture."""

    metric_name: str
    view_name: str
    axis: str
    partner_group_id: str | None
    expected_value: float
    units: str


@dataclass(frozen=True, slots=True)
class FoldXParityFixture:
    """Validated parity-fixture identity and inputs."""

    root: Path
    scope: str
    manifest_sha256: str
    views: tuple[ParityFixtureView, ...]
    expectations: tuple[ParityMetricExpectation, ...]
