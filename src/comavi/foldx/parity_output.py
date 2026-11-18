"""Atomic, integrity-checked output for FoldX runtime attestation."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXExecutionOutputExistsError
from .parity_fixture import read_json, sha256_file
from .parity_models import FoldXRuntimeAttestation

ATTESTATION_SCOPE = "foldx_protein_runtime_attestation_v1"
MANIFEST_NAME = "foldx_runtime_attestation_manifest.json"


def write_runtime_attestation(
    staging: Path,
    attestation: FoldXRuntimeAttestation,
) -> None:
    """Write canonical attestation records and a recursive hash manifest."""

    _write_json(staging / "foldx_runtime_attestation.json", attestation.to_record())
    _write_json(
        staging / "foldx_runtime_attestation_summary.json",
        attestation.summary(),
    )
    _write_runs_csv(staging / "foldx_runtime_attestation_runs.csv", attestation)
    _write_metrics_csv(staging / "foldx_runtime_attestation_metrics.csv", attestation)
    _write_issues_csv(staging / "foldx_runtime_attestation_issues.csv", attestation)
    (staging / "foldx_runtime_attestation.md").write_text(
        render_runtime_attestation_markdown(attestation),
        encoding="utf-8",
    )
    hashes = hash_tree(staging)
    _write_json(
        staging / MANIFEST_NAME,
        {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "attestation_scope": ATTESTATION_SCOPE,
            "attestation_id": attestation.attestation_id,
            "summary": attestation.summary(),
            "scientific_status": {
                "fresh_v8_execution_observed": (
                    attestation.fresh_execution_observed
                ),
                "runtime_execution_attested": (
                    attestation.runtime_execution_attested
                ),
                "historical_parity_established": (
                    attestation.historical_parity_established
                ),
                "scientifically_validated": False,
                "dna_execution_attested": False,
                "isds_v1_modified": False,
            },
            "privacy": {
                "absolute_binary_path_retained": False,
                "binary_copied": False,
                "rotabase_copied": False,
            },
            "output_sha256": hashes,
        },
    )


def load_foldx_runtime_attestation(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> dict[str, Any]:
    """Load and optionally verify a completed runtime-attestation bundle."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXExecutionOutputExistsError(
            f"runtime attestation is not a regular directory: {root}"
        )
    manifest = read_json(
        root / MANIFEST_NAME,
        error_type=FoldXExecutionOutputExistsError,
    )
    if manifest.get("attestation_scope") != ATTESTATION_SCOPE:
        raise FoldXExecutionOutputExistsError(
            f"unrecognized runtime-attestation scope in {root / MANIFEST_NAME}"
        )
    if verify_hashes:
        verify_manifest_hashes(root, manifest)
    summary = read_json(
        root / "foldx_runtime_attestation_summary.json",
        error_type=FoldXExecutionOutputExistsError,
    )
    report = read_json(
        root / "foldx_runtime_attestation.json",
        error_type=FoldXExecutionOutputExistsError,
    )
    if manifest.get("summary") != summary:
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation manifest disagrees with summary"
        )
    if report.get("attestation_id") != manifest.get("attestation_id"):
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation identity is inconsistent"
        )
    if report.get("status") != summary.get("status"):
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation status is inconsistent"
        )
    return manifest


def render_runtime_attestation_markdown(
    attestation: FoldXRuntimeAttestation,
) -> str:
    """Render a compact human-readable attestation summary."""

    lines = [
        "# FoldX protein-runtime attestation",
        "",
        f"- Status: **{attestation.status.value}**",
        f"- Attestation ID: `{attestation.attestation_id}`",
        f"- Binary: `{attestation.binary_name}`",
        f"- Binary SHA-256: `{attestation.binary_sha256}`",
        f"- Reported version: `{attestation.reported_version or 'unknown'}`",
        f"- Repeats per view: {attestation.repeats}",
        "- Scientifically validated: **False**",
        "",
        "## Metric comparisons",
        "",
        "| Metric | Expected | Observed values | Repeat spread | Historical difference | Result |",
        "|---|---:|---|---:|---:|---|",
    ]
    for item in attestation.metrics:
        values = ", ".join(f"{value:.8g}" for value in item.observed_values) or "—"
        spread = (
            "—"
            if item.maximum_repeat_difference is None
            else f"{item.maximum_repeat_difference:.8g}"
        )
        historical = (
            "—"
            if item.absolute_historical_difference is None
            else f"{item.absolute_historical_difference:.8g}"
        )
        result = (
            "pass"
            if item.repeatable and item.historical_parity
            else "review"
            if item.repeatable
            else "fail"
        )
        lines.append(
            f"| {item.metric_name} | {item.expected_value:.8g} | {values} | "
            f"{spread} | {historical} | {result} |"
        )
    lines.extend(["", "## Findings", ""])
    if attestation.issues:
        for issue in attestation.issues:
            location = ""
            if issue.view_name:
                location = f" ({issue.view_name}"
                if issue.repeat_index is not None:
                    location += f", repeat {issue.repeat_index}"
                location += ")"
            lines.append(
                f"- **{issue.severity.value} / {issue.code}**{location}: "
                f"{issue.message}"
            )
    else:
        lines.append("- No findings.")
    lines.extend(
        [
            "",
            "## Interpretation boundary",
            "",
            (
                "- Passing establishes a fresh, repeatable COMAVI v8 protein-only "
                "execution contract for this exact FoldX binary and fixture."
            ),
            (
                "- Passing does not independently validate FoldX energetics, "
                "establish clinical validity, validate DNA scoring, or modify "
                "ISDS-v1."
            ),
            "",
        ]
    )
    return "\n".join(lines)


def verify_manifest_hashes(root: Path, manifest: dict[str, Any]) -> None:
    """Verify every recursively registered attestation file."""

    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation manifest has no hash registry"
        )
    actual_files = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and not path.is_symlink()
    }
    unsafe = [
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_symlink() or (not path.is_file() and not path.is_dir())
    ]
    if unsafe:
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation bundle contains unsafe entries: "
            + ", ".join(sorted(unsafe))
        )
    expected = set(hashes) | {MANIFEST_NAME}
    if actual_files != expected:
        raise FoldXExecutionOutputExistsError(
            "runtime-attestation contents differ from the manifest; "
            f"extra={sorted(actual_files - expected)}, "
            f"missing={sorted(expected - actual_files)}"
        )
    for relative, expected_hash in hashes.items():
        if not isinstance(relative, str) or not isinstance(expected_hash, str):
            raise FoldXExecutionOutputExistsError(
                "invalid runtime-attestation hash registry entry"
            )
        if sha256_file(root / relative) != expected_hash:
            raise FoldXExecutionOutputExistsError(
                f"runtime-attestation file failed SHA-256 verification: {relative}"
            )


def hash_tree(root: Path) -> dict[str, str]:
    """Hash every regular non-symlink file recursively."""

    return {
        path.relative_to(root).as_posix(): sha256_file(path)
        for path in sorted(root.rglob("*"))
        if path.is_file() and not path.is_symlink()
    }


def _write_runs_csv(
    path: Path,
    attestation: FoldXRuntimeAttestation,
) -> None:
    fields = [
        "view_name",
        "repeat_index",
        "relative_directory",
        "status",
        "run_id",
        "run_fingerprint",
        "result_count",
        "error_count",
        "warning_count",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in attestation.runs:
            writer.writerow(item.to_record())


def _write_metrics_csv(
    path: Path,
    attestation: FoldXRuntimeAttestation,
) -> None:
    fields = [
        "metric_name",
        "view_name",
        "axis",
        "partner_group_id",
        "units",
        "expected_value",
        "observed_values",
        "observed_mean",
        "maximum_repeat_difference",
        "absolute_historical_difference",
        "repeatable",
        "historical_parity",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in attestation.metrics:
            record = item.to_record()
            record["observed_values"] = json.dumps(record["observed_values"])
            writer.writerow(record)


def _write_issues_csv(
    path: Path,
    attestation: FoldXRuntimeAttestation,
) -> None:
    fields = ["severity", "code", "message", "view_name", "repeat_index"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in attestation.issues:
            writer.writerow(item.to_record())


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
