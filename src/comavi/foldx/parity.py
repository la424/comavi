"""Fresh FoldX protein-runtime parity attestation.

This module orchestrates repeated, verified COMAVI v8 protein executions.  It
keeps execution compatibility distinct from scientific validation.
"""

from __future__ import annotations

import math
import os
import shutil
import tempfile
from pathlib import Path

from ..domain.common import stable_identifier
from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXExecutionError, FoldXExecutionOutputExistsError
from .execution import run_foldx_protein
from .execution_output import load_foldx_execution_manifest
from .inspection import inspect_foldx_runtime
from .output import write_foldx_inspection
from .parity_fixture import (
    finite_number,
    load_parity_fixture,
    nonnegative_int,
    optional_string,
    read_jsonl,
)
from .parity_models import (
    FoldXParityFixture,
    FoldXParityIssue,
    FoldXParityMetric,
    FoldXParityRun,
    FoldXParitySeverity,
    FoldXParityStatus,
    FoldXRuntimeAttestation,
    FoldXRuntimeAttestationOutcome,
    ParityMetricExpectation,
)
from .parity_output import (
    load_foldx_runtime_attestation,
    write_runtime_attestation,
)


def attest_foldx_protein_runtime(
    *,
    fixture_directory: str | Path,
    binary: str | Path,
    output_directory: str | Path,
    rotabase: str | Path | None = None,
    repeats: int = 2,
    expected_tolerance: float = 0.001,
    repeat_tolerance: float = 0.001,
    timeout_seconds: float = 1800.0,
    output_limit_bytes: int = 5_000_000,
    overwrite: bool = False,
) -> FoldXRuntimeAttestationOutcome:
    """Run and compare a pinned protein-only parity fixture atomically."""

    _validate_options(
        repeats=repeats,
        expected_tolerance=expected_tolerance,
        repeat_tolerance=repeat_tolerance,
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    fixture = load_parity_fixture(fixture_directory)
    target = Path(output_directory).expanduser().resolve()
    if target.exists():
        if not overwrite:
            raise FoldXExecutionOutputExistsError(
                f"attestation output already exists: {target}; use --force"
            )
        load_foldx_runtime_attestation(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        attestation = _execute_attestation(
            fixture=fixture,
            binary=binary,
            rotabase=rotabase,
            repeats=repeats,
            expected_tolerance=expected_tolerance,
            repeat_tolerance=repeat_tolerance,
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
            staging=staging,
        )
        write_runtime_attestation(staging, attestation)
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return FoldXRuntimeAttestationOutcome(
        output_directory=target,
        summary=attestation.summary(),
    )


def _execute_attestation(
    *,
    fixture: FoldXParityFixture,
    binary: str | Path,
    rotabase: str | Path | None,
    repeats: int,
    expected_tolerance: float,
    repeat_tolerance: float,
    timeout_seconds: float,
    output_limit_bytes: int,
    staging: Path,
) -> FoldXRuntimeAttestation:
    inspection = inspect_foldx_runtime(
        binary,
        rotabase=rotabase,
        timeout_seconds=min(timeout_seconds, 60.0),
        output_limit_bytes=min(output_limit_bytes, 2_000_000),
    )
    runtime_directory = staging / "runtime_inspection"
    write_foldx_inspection(inspection, runtime_directory)
    runtime = inspection.runtime
    issues: list[FoldXParityIssue] = []
    runs: list[FoldXParityRun] = []

    if not runtime.runtime_prerequisites_ready:
        issues.append(
            FoldXParityIssue(
                severity=FoldXParitySeverity.ERROR,
                code="runtime_prerequisites_not_ready",
                message=(
                    "The inspected FoldX runtime did not satisfy the base "
                    "metadata prerequisites for controlled execution."
                ),
            )
        )
    elif runtime.compatibility_status.value != "compatible":
        issues.append(
            FoldXParityIssue(
                severity=FoldXParitySeverity.WARNING,
                code="runtime_compatibility_review_required",
                message=(
                    "The runtime inspection completed, but its compatibility "
                    f"status is {runtime.compatibility_status.value}."
                ),
            )
        )

    if runtime.runtime_prerequisites_ready:
        runs.extend(
            _run_fixture_views(
                fixture=fixture,
                runtime_directory=runtime_directory,
                binary=binary,
                rotabase=rotabase,
                repeats=repeats,
                timeout_seconds=timeout_seconds,
                output_limit_bytes=output_limit_bytes,
                staging=staging,
                issues=issues,
            )
        )

    metrics = _compare_metrics(
        fixture,
        staging,
        repeats=repeats,
        expected_tolerance=expected_tolerance,
        repeat_tolerance=repeat_tolerance,
        issues=issues,
    )
    fresh_execution_observed = bool(runs) and all(
        item.status == "success" for item in runs
    )
    all_repeatable = bool(metrics) and all(item.repeatable for item in metrics)
    all_historical = bool(metrics) and all(
        item.historical_parity for item in metrics
    )
    has_error = any(
        item.severity is FoldXParitySeverity.ERROR for item in issues
    )
    has_warning = any(
        item.severity is FoldXParitySeverity.WARNING for item in issues
    )
    if has_error or not fresh_execution_observed or not all_repeatable:
        status = FoldXParityStatus.FAIL
    elif has_warning or not all_historical:
        status = FoldXParityStatus.REVIEW_REQUIRED
    else:
        status = FoldXParityStatus.PASS
    attestation_id = stable_identifier(
        "fxatt",
        fixture.manifest_sha256,
        runtime.binary.sha256,
        repeats,
        expected_tolerance,
        repeat_tolerance,
        tuple(item.to_record() for item in metrics),
    )
    return FoldXRuntimeAttestation(
        attestation_id=attestation_id,
        status=status,
        engine_version=ENGINE_VERSION,
        schema_version=SCHEMA_VERSION,
        fixture_scope=fixture.scope,
        fixture_manifest_sha256=fixture.manifest_sha256,
        binary_name=runtime.binary.binary_name,
        binary_sha256=runtime.binary.sha256,
        reported_version=runtime.binary.reported_version,
        compatibility_status=runtime.compatibility_status.value,
        rotabase_strategy=runtime.rotabase_strategy.value,
        repeats=repeats,
        expected_tolerance=expected_tolerance,
        repeat_tolerance=repeat_tolerance,
        runs=tuple(runs),
        metrics=tuple(metrics),
        issues=tuple(issues),
        fresh_execution_observed=fresh_execution_observed,
        runtime_execution_attested=status is FoldXParityStatus.PASS,
        historical_parity_established=all_historical,
        scientifically_validated=False,
    )


def _run_fixture_views(
    *,
    fixture: FoldXParityFixture,
    runtime_directory: Path,
    binary: str | Path,
    rotabase: str | Path | None,
    repeats: int,
    timeout_seconds: float,
    output_limit_bytes: int,
    staging: Path,
    issues: list[FoldXParityIssue],
) -> list[FoldXParityRun]:
    runs: list[FoldXParityRun] = []
    for view in fixture.views:
        for repeat_index in range(1, repeats + 1):
            relative = Path("runs") / view.name / f"repeat_{repeat_index:02d}"
            destination = staging / relative
            try:
                outcome = run_foldx_protein(
                    prepared_view_directory=view.view_directory,
                    runtime_directory=runtime_directory,
                    binary=binary,
                    specification_path=view.specification_path,
                    output_directory=destination,
                    rotabase=rotabase,
                    timeout_seconds=timeout_seconds,
                    output_limit_bytes=output_limit_bytes,
                )
                load_foldx_execution_manifest(destination)
            except (
                FoldXExecutionError,
                FoldXExecutionOutputExistsError,
                OSError,
                ValueError,
            ) as exc:
                runs.append(
                    _exception_run(view.name, repeat_index, relative)
                )
                issues.append(
                    FoldXParityIssue(
                        severity=FoldXParitySeverity.ERROR,
                        code="fresh_execution_exception",
                        message=(
                            "A fresh COMAVI v8 FoldX parity execution raised "
                            f"a controlled exception: {exc}"
                        ),
                        view_name=view.name,
                        repeat_index=repeat_index,
                    )
                )
                continue
            run = _run_record(view.name, repeat_index, relative, outcome.summary)
            runs.append(run)
            if run.status != "success":
                issues.append(
                    FoldXParityIssue(
                        severity=FoldXParitySeverity.ERROR,
                        code="fresh_execution_failed",
                        message=(
                            "A fresh COMAVI v8 FoldX parity execution finished "
                            f"with status {run.status}."
                        ),
                        view_name=view.name,
                        repeat_index=repeat_index,
                    )
                )
            _append_execution_warnings(
                destination,
                view_name=view.name,
                repeat_index=repeat_index,
                issues=issues,
            )
    return runs


def _run_record(
    view_name: str,
    repeat_index: int,
    relative: Path,
    summary: dict[str, object],
) -> FoldXParityRun:
    return FoldXParityRun(
        view_name=view_name,
        repeat_index=repeat_index,
        relative_directory=relative.as_posix(),
        status=str(summary.get("status", "unknown")),
        run_id=optional_string(summary.get("run_id")),
        run_fingerprint=optional_string(summary.get("run_fingerprint")),
        result_count=nonnegative_int(summary.get("result_count"), "result_count"),
        error_count=nonnegative_int(summary.get("error_count"), "error_count"),
        warning_count=nonnegative_int(
            summary.get("warning_count"),
            "warning_count",
        ),
    )


def _exception_run(
    view_name: str,
    repeat_index: int,
    relative: Path,
) -> FoldXParityRun:
    return FoldXParityRun(
        view_name=view_name,
        repeat_index=repeat_index,
        relative_directory=relative.as_posix(),
        status="exception",
        run_id=None,
        run_fingerprint=None,
        result_count=0,
        error_count=1,
        warning_count=0,
    )


def _append_execution_warnings(
    run_directory: Path,
    *,
    view_name: str,
    repeat_index: int,
    issues: list[FoldXParityIssue],
) -> None:
    for item in read_jsonl(run_directory / "execution_issues.jsonl"):
        source_severity = str(item.get("severity") or "").strip().lower()
        if source_severity not in {"info", "warning"}:
            continue
        code = str(item.get("code") or "unknown_execution_issue")
        message = str(item.get("message") or "FoldX execution issue")
        if code == "auto_rotabase_not_materialized":
            severity = FoldXParitySeverity.INFO
            attestation_code = "foldx5_auto_rotabase_not_materialized"
        elif source_severity == "info":
            severity = FoldXParitySeverity.INFO
            attestation_code = "fresh_execution_information"
        else:
            severity = FoldXParitySeverity.WARNING
            attestation_code = "fresh_execution_warning"
        issues.append(
            FoldXParityIssue(
                severity=severity,
                code=attestation_code,
                message=f"{code}: {message}",
                view_name=view_name,
                repeat_index=repeat_index,
            )
        )


def _compare_metrics(
    fixture: FoldXParityFixture,
    staging: Path,
    *,
    repeats: int,
    expected_tolerance: float,
    repeat_tolerance: float,
    issues: list[FoldXParityIssue],
) -> list[FoldXParityMetric]:
    metrics: list[FoldXParityMetric] = []
    for expectation in fixture.expectations:
        values = _collect_metric_values(
            expectation,
            staging,
            repeats=repeats,
            issues=issues,
        )
        mean = sum(values) / len(values) if values else None
        spread = max(values) - min(values) if len(values) >= 2 else None
        historical_difference = (
            abs(mean - expectation.expected_value) if mean is not None else None
        )
        repeatable = (
            len(values) == repeats
            and spread is not None
            and spread <= repeat_tolerance
        )
        historical_parity = (
            len(values) == repeats
            and historical_difference is not None
            and historical_difference <= expected_tolerance
        )
        _append_metric_issues(
            expectation,
            values=values,
            repeats=repeats,
            spread=spread,
            historical_difference=historical_difference,
            repeatable=repeatable,
            historical_parity=historical_parity,
            expected_tolerance=expected_tolerance,
            repeat_tolerance=repeat_tolerance,
            issues=issues,
        )
        metrics.append(
            FoldXParityMetric(
                metric_name=expectation.metric_name,
                view_name=expectation.view_name,
                axis=expectation.axis,
                partner_group_id=expectation.partner_group_id,
                units=expectation.units,
                expected_value=expectation.expected_value,
                observed_values=tuple(values),
                observed_mean=mean,
                maximum_repeat_difference=spread,
                absolute_historical_difference=historical_difference,
                repeatable=repeatable,
                historical_parity=historical_parity,
            )
        )
    return metrics


def _collect_metric_values(
    expectation: ParityMetricExpectation,
    staging: Path,
    *,
    repeats: int,
    issues: list[FoldXParityIssue],
) -> list[float]:
    values: list[float] = []
    for repeat_index in range(1, repeats + 1):
        run_directory = (
            staging
            / "runs"
            / expectation.view_name
            / f"repeat_{repeat_index:02d}"
        )
        if not run_directory.is_dir():
            continue
        try:
            value = _extract_result_value(run_directory, expectation)
        except FoldXExecutionError as exc:
            issues.append(
                FoldXParityIssue(
                    severity=FoldXParitySeverity.ERROR,
                    code="parity_metric_missing_or_ambiguous",
                    message=str(exc),
                    view_name=expectation.view_name,
                    repeat_index=repeat_index,
                )
            )
        else:
            values.append(value)
    return values


def _append_metric_issues(
    expectation: ParityMetricExpectation,
    *,
    values: list[float],
    repeats: int,
    spread: float | None,
    historical_difference: float | None,
    repeatable: bool,
    historical_parity: bool,
    expected_tolerance: float,
    repeat_tolerance: float,
    issues: list[FoldXParityIssue],
) -> None:
    if len(values) != repeats:
        issues.append(
            FoldXParityIssue(
                severity=FoldXParitySeverity.ERROR,
                code="parity_metric_repeat_count_mismatch",
                message=(
                    f"Metric {expectation.metric_name} was recovered from "
                    f"{len(values)} of {repeats} repeats."
                ),
                view_name=expectation.view_name,
            )
        )
    elif not repeatable:
        issues.append(
            FoldXParityIssue(
                severity=FoldXParitySeverity.ERROR,
                code="parity_metric_not_repeatable",
                message=(
                    f"Metric {expectation.metric_name} varied by {spread:.12g}, "
                    f"exceeding repeat tolerance {repeat_tolerance:.12g}."
                ),
                view_name=expectation.view_name,
            )
        )
    if len(values) == repeats and not historical_parity:
        issues.append(
            FoldXParityIssue(
                severity=FoldXParitySeverity.WARNING,
                code="historical_metric_mismatch",
                message=(
                    f"Metric {expectation.metric_name} differs from the "
                    f"historical value by {historical_difference:.12g}, "
                    f"exceeding tolerance {expected_tolerance:.12g}."
                ),
                view_name=expectation.view_name,
            )
        )


def _extract_result_value(
    run_directory: Path,
    expectation: ParityMetricExpectation,
) -> float:
    load_foldx_execution_manifest(run_directory)
    rows = read_jsonl(run_directory / "structural_results.jsonl")
    matching = [
        row
        for row in rows
        if row.get("axis") == expectation.axis
        and row.get("partner_group_id") == expectation.partner_group_id
    ]
    if len(matching) != 1:
        raise FoldXExecutionError(
            f"Expected exactly one {expectation.axis} result for "
            f"{expectation.metric_name}; found {len(matching)}."
        )
    row = matching[0]
    if row.get("status") != "success":
        raise FoldXExecutionError(
            f"Result for {expectation.metric_name} is not successful: "
            f"{row.get('status')!r}."
        )
    if row.get("units") != expectation.units:
        raise FoldXExecutionError(
            f"Result units for {expectation.metric_name} are "
            f"{row.get('units')!r}, expected {expectation.units!r}."
        )
    return finite_number(row.get("value"), "result value")


def _validate_options(
    *,
    repeats: int,
    expected_tolerance: float,
    repeat_tolerance: float,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> None:
    if repeats < 2:
        raise FoldXExecutionError(
            "runtime attestation requires at least two repeats"
        )
    for value, name in (
        (expected_tolerance, "expected_tolerance"),
        (repeat_tolerance, "repeat_tolerance"),
    ):
        if value < 0 or not math.isfinite(value):
            raise FoldXExecutionError(
                f"{name} must be finite and nonnegative"
            )
    if timeout_seconds <= 0 or output_limit_bytes <= 0:
        raise FoldXExecutionError(
            "timeout_seconds and output_limit_bytes must be positive"
        )
