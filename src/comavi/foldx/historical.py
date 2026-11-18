"""Verification of captured historical FoldX smoke contexts.

This module does not reinterpret or rerun a published analysis.  It verifies
that a captured v7 smoke directory is internally coherent and records exactly
which parts of the historical runtime identity are, or are not, recoverable.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import tempfile
import zipfile
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path, PurePosixPath
from typing import Iterable

from ..domain.common import JsonRecordMixin, stable_identifier
from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXExecutionError, FoldXExecutionOutputExistsError
from .parsers import (
    ParsedBuildModelContract,
    parse_buildmodel_contract,
    parse_interaction_record,
)

_SHA256_LINE = re.compile(r"^([0-9a-fA-F]{64})\s+\*?(.+?)\s*$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_FOLDX_HASH_LINE = re.compile(r"^([0-9a-f]{64})\s+(.+)$", re.MULTILINE)
_FOLDX_PATH_LINE = re.compile(r"^(/.*?):\s+Mach-O", re.MULTILINE)
_FOLDX_VERSION = re.compile(r"FoldX\s+([0-9]+(?:\.[0-9]+)+)", re.IGNORECASE)
_SCOPE = "historical_foldx_context_verification_v1"
_MANIFEST = "historical_context_manifest.json"


class HistoricalContextStatus(str, Enum):
    """Overall verification state for one captured historical context."""

    PASS = "pass"
    REVIEW_REQUIRED = "review_required"
    FAIL = "fail"


class HistoricalIssueSeverity(str, Enum):
    """Severity of one historical-context finding."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


@dataclass(frozen=True, slots=True)
class HistoricalContextIssue(JsonRecordMixin):
    """One structured finding from historical-context verification."""

    severity: HistoricalIssueSeverity
    code: str
    message: str
    relative_path: str | None = None


@dataclass(frozen=True, slots=True)
class HistoricalMetric(JsonRecordMixin):
    """One verified scalar recovered from the historical run."""

    metric_name: str
    value: float
    units: str
    source_relative_path: str
    comparison_value: float | None = None
    absolute_difference: float | None = None


@dataclass(frozen=True, slots=True)
class HistoricalRuntimeIdentity(JsonRecordMixin):
    """Runtime identity recoverable from run logs and captured metadata."""

    executed_binary_path: str | None
    metadata_binary_path: str | None
    metadata_binary_sha256: str | None
    detected_version: str | None
    paths_match: bool | None
    executed_binary_sha256_known: bool


@dataclass(frozen=True, slots=True)
class HistoricalBuildModelEvidence(JsonRecordMixin):
    """Cross-validated BuildModel evidence for one structural context."""

    context_name: str
    expected_runs: int
    mutation_code: str
    differences: tuple[float, ...]
    mutant_labels: tuple[str, ...]
    maximum_raw_difference_error: float
    relative_directory: str


@dataclass(frozen=True, slots=True)
class HistoricalContextReport(JsonRecordMixin):
    """Complete verification report for one captured v7 FoldX smoke context."""

    status: HistoricalContextStatus
    context_id: str
    engine_version: str
    schema_version: int
    repository_commit: str | None
    variant_id: str | None
    gene: str | None
    system_id: str | None
    expected_runs: int
    runtime_identity: HistoricalRuntimeIdentity
    monomer: HistoricalBuildModelEvidence | None
    complex: HistoricalBuildModelEvidence | None
    binding_groups: tuple[str, str] | None
    binding_differences: tuple[float, ...]
    metrics: tuple[HistoricalMetric, ...]
    issues: tuple[HistoricalContextIssue, ...]
    checksums_verified: int
    checksum_failures: int
    unregistered_files: tuple[str, ...]
    scientific_interpretation: tuple[str, ...] = field(default_factory=tuple)

    def summary(self) -> dict[str, object]:
        return {
            "status": self.status.value,
            "context_id": self.context_id,
            "repository_commit": self.repository_commit,
            "variant_id": self.variant_id,
            "system_id": self.system_id,
            "expected_runs": self.expected_runs,
            "checksums_verified": self.checksums_verified,
            "checksum_failures": self.checksum_failures,
            "executed_binary_sha256_known": (
                self.runtime_identity.executed_binary_sha256_known
            ),
            "issue_counts": {
                severity.value: sum(
                    issue.severity is severity for issue in self.issues
                )
                for severity in HistoricalIssueSeverity
            },
            "metrics": {
                item.metric_name: item.value for item in self.metrics
            },
        }


@dataclass(frozen=True, slots=True)
class HistoricalVerificationOutcome:
    """Location and summary of a written historical verification bundle."""

    output_directory: Path
    summary: dict[str, object]


def verify_historical_context(
    context: str | Path,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> HistoricalVerificationOutcome:
    """Verify a captured historical smoke context and write an atomic report."""

    source = Path(context).expanduser().resolve()
    if not source.exists() or source.is_symlink():
        raise FoldXExecutionError(f"historical context is missing or unsafe: {source}")
    with tempfile.TemporaryDirectory(prefix="comavi-historical-context-") as tmp:
        temporary = Path(tmp)
        root = _materialize_context(source, temporary)
        report = _build_report(root)
        output = _write_report(report, output_directory, overwrite=overwrite)
    return HistoricalVerificationOutcome(
        output_directory=output,
        summary=report.summary(),
    )


def _materialize_context(source: Path, temporary: Path) -> Path:
    if source.is_dir():
        return _locate_context_root(source)
    if source.suffix.lower() != ".zip":
        raise FoldXExecutionError(
            "historical context must be a directory or .zip archive"
        )
    extraction = temporary / "extracted"
    extraction.mkdir()
    try:
        with zipfile.ZipFile(source) as archive:
            _validate_zip_members(archive)
            archive.extractall(extraction)
    except (OSError, zipfile.BadZipFile) as exc:
        raise FoldXExecutionError(
            f"could not read historical context archive: {source.name}"
        ) from exc
    return _locate_context_root(extraction)


def _validate_zip_members(archive: zipfile.ZipFile) -> None:
    for item in archive.infolist():
        path = PurePosixPath(item.filename)
        if path.is_absolute() or ".." in path.parts:
            raise FoldXExecutionError(
                f"unsafe path in historical context archive: {item.filename}"
            )
        mode = (item.external_attr >> 16) & 0o170000
        if mode == 0o120000:
            raise FoldXExecutionError(
                f"symbolic links are not allowed in historical archives: {item.filename}"
            )


def _locate_context_root(root: Path) -> Path:
    candidates = [root]
    candidates.extend(path for path in root.iterdir() if path.is_dir())
    valid = [
        path
        for path in candidates
        if (path / "smoke" / "run.log").is_file()
        and (path / "smoke" / "output" / "foldx_runs").is_dir()
    ]
    if len(valid) != 1:
        raise FoldXExecutionError(
            "historical context must contain exactly one smoke/run.log and "
            "smoke/output/foldx_runs tree"
        )
    return valid[0]


def _build_report(root: Path) -> HistoricalContextReport:
    issues: list[HistoricalContextIssue] = []
    verified, failures, unregistered = _verify_checksum_registry(root, issues)
    run_log = _read_text(root / "smoke" / "run.log")
    command = _parse_top_level_command(run_log, issues)
    expected_runs = _parse_positive_int(command.get("--n-runs"), default=1)
    executed_binary = command.get("--foldx")
    metadata = _parse_foldx_metadata(root / "foldx" / "FOLDX_METADATA.txt")
    paths_match: bool | None = None
    if executed_binary and metadata["path"]:
        paths_match = executed_binary == metadata["path"]
        if not paths_match:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.WARNING,
                    code="runtime_metadata_path_mismatch",
                    message=(
                        "The captured run log used a different FoldX executable "
                        "path from the executable described in FOLDX_METADATA.txt. "
                        "The historical run's binary SHA-256 is therefore unresolved."
                    ),
                    relative_path="smoke/run.log",
                )
            )
    runtime = HistoricalRuntimeIdentity(
        executed_binary_path=executed_binary,
        metadata_binary_path=metadata["path"],
        metadata_binary_sha256=metadata["sha256"],
        detected_version=metadata["version"],
        paths_match=paths_match,
        executed_binary_sha256_known=bool(paths_match and metadata["sha256"]),
    )
    repository_commit = _parse_repository_commit(
        root / "repository" / "REPO_STATE.txt"
    )
    variant_record = _safe_single_csv_record(
        root / "smoke" / "zic3_mdfi_C297F.csv",
        issues,
        root=root,
        code="variant_csv_invalid",
    )
    variant_id = _variant_label(variant_record)
    gene = _clean_optional(variant_record.get("gene"))
    system_id = _clean_optional(variant_record.get("system"))

    foldx_root = root / "smoke" / "output" / "foldx_runs"
    monomer = _verify_build_context(
        foldx_root / "monomer",
        context_name="monomer",
        expected_runs=expected_runs,
        root=root,
        issues=issues,
    )
    complex_evidence = _verify_build_context(
        foldx_root / "multimer",
        context_name="complex",
        expected_runs=expected_runs,
        root=root,
        issues=issues,
    )
    if monomer and complex_evidence and monomer.mutation_code != complex_evidence.mutation_code:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="mutation_code_disagreement",
                message=(
                    "Monomer and complex BuildModel directories contain different "
                    "mutation declarations."
                ),
            )
        )

    binding_groups, binding_values, binding_paths = _verify_binding_context(
        foldx_root / "multimer",
        expected_runs=expected_runs,
        root=root,
        issues=issues,
    )
    structural = _safe_single_csv_record(
        root / "smoke" / "output" / "structural_results.csv",
        issues,
        root=root,
        code="structural_results_csv_invalid",
    )
    metrics = _compare_structural_results(
        structural,
        monomer,
        complex_evidence,
        binding_values,
        binding_paths,
        issues,
    )
    status = _status_from_issues(issues)
    interpretation = [
        "The captured FoldX 5.1 output formats and numerical relationships are internally coherent."
    ]
    if runtime.executed_binary_sha256_known:
        interpretation.append(
            (
                "The captured executable metadata applies to the binary path "
                "used by the historical run."
            )
        )
    else:
        interpretation.append(
            (
                "The captured outputs are verified, but the exact historical "
                "executable hash is not established."
            )
        )
    interpretation.append(
        (
            "This verification does not replace a fresh COMAVI v8 execution "
            "on the installed FoldX binary."
        )
    )
    context_id = stable_identifier(
        "fxhist",
        repository_commit,
        variant_id,
        system_id,
        expected_runs,
        monomer.differences if monomer else None,
        complex_evidence.differences if complex_evidence else None,
        binding_values,
    )
    return HistoricalContextReport(
        status=status,
        context_id=context_id,
        engine_version=ENGINE_VERSION,
        schema_version=SCHEMA_VERSION,
        repository_commit=repository_commit,
        variant_id=variant_id,
        gene=gene,
        system_id=system_id,
        expected_runs=expected_runs,
        runtime_identity=runtime,
        monomer=monomer,
        complex=complex_evidence,
        binding_groups=binding_groups,
        binding_differences=binding_values,
        metrics=tuple(metrics),
        issues=tuple(issues),
        checksums_verified=verified,
        checksum_failures=failures,
        unregistered_files=tuple(unregistered),
        scientific_interpretation=tuple(interpretation),
    )


def _verify_checksum_registry(
    root: Path,
    issues: list[HistoricalContextIssue],
) -> tuple[int, int, list[str]]:
    registry = root / "SHA256SUMS.txt"
    if not registry.is_file() or registry.is_symlink():
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="checksum_registry_missing",
                message="SHA256SUMS.txt is missing or unsafe.",
            )
        )
        return 0, 1, []
    listed: set[str] = set()
    verified = 0
    failures = 0
    for line in _read_text(registry).splitlines():
        if not line.strip():
            continue
        match = _SHA256_LINE.match(line)
        if not match:
            failures += 1
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="checksum_registry_malformed",
                    message=f"Malformed SHA-256 registry line: {line!r}",
                    relative_path="SHA256SUMS.txt",
                )
            )
            continue
        expected = match.group(1).lower()
        relative = match.group(2).strip()
        if relative.startswith("./"):
            relative = relative[2:]
        if relative == "SHA256SUMS.txt":
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.WARNING,
                    code="checksum_registry_self_entry",
                    message=(
                        "The legacy collector hashed SHA256SUMS.txt while writing it; "
                        "that self-entry is non-verifiable and was ignored."
                    ),
                    relative_path="SHA256SUMS.txt",
                )
            )
            continue
        if relative in listed:
            failures += 1
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="checksum_registry_duplicate",
                    message=f"Duplicate checksum entry: {relative}",
                    relative_path=relative,
                )
            )
            continue
        listed.add(relative)
        path = root / relative
        if not path.is_file() or path.is_symlink():
            failures += 1
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="checksum_target_missing",
                    message=f"Checksum target is missing or unsafe: {relative}",
                    relative_path=relative,
                )
            )
            continue
        if _sha256_file(path) != expected:
            failures += 1
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="checksum_mismatch",
                    message=f"SHA-256 mismatch: {relative}",
                    relative_path=relative,
                )
            )
            continue
        verified += 1
    actual = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and not path.is_symlink()
    }
    unregistered = sorted(actual - listed - {"SHA256SUMS.txt"})
    if unregistered:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.WARNING,
                code="unregistered_context_files",
                message=(
                    "Files were present but absent from the legacy checksum registry: "
                    + ", ".join(unregistered)
                ),
            )
        )
    return verified, failures, unregistered


def _parse_top_level_command(
    run_log: str,
    issues: list[HistoricalContextIssue],
) -> dict[str, str]:
    lines = [line[2:] for line in run_log.splitlines() if line.startswith("+ ")]
    parsed_lines: list[tuple[str, list[str]]] = []
    for line in lines:
        try:
            tokens = shlex.split(line)
        except ValueError:
            continue
        if any(Path(token).name == "run.py" for token in tokens):
            parsed_lines.append((line, tokens))
    if len(parsed_lines) != 1:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="top_level_command_ambiguous",
                message="Could not identify exactly one top-level run.py command.",
                relative_path="smoke/run.log",
            )
        )
        return {}
    try:
        tokens = parsed_lines[0][1]
    except (IndexError, ValueError):
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="top_level_command_unparseable",
                message="The top-level run.py command could not be shell-parsed.",
                relative_path="smoke/run.log",
            )
        )
        return {}
    parsed: dict[str, str] = {"executable": tokens[0] if tokens else ""}
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token.startswith("--"):
            if "=" in token:
                key, value = token.split("=", 1)
                parsed[key] = value
            elif index + 1 < len(tokens) and not tokens[index + 1].startswith("--"):
                parsed[token] = tokens[index + 1]
                index += 1
            else:
                parsed[token] = "true"
        index += 1
    return parsed


def _parse_foldx_metadata(path: Path) -> dict[str, str | None]:
    if not path.is_file() or path.is_symlink():
        return {"path": None, "sha256": None, "version": None}
    text = _read_text(path)
    path_match = _FOLDX_PATH_LINE.search(text)
    hash_match = _FOLDX_HASH_LINE.search(text)
    version_match = _FOLDX_VERSION.search(text)
    sha = hash_match.group(1).lower() if hash_match else None
    if sha is not None and not _SHA256_RE.fullmatch(sha):
        sha = None
    return {
        "path": path_match.group(1) if path_match else None,
        "sha256": sha,
        "version": version_match.group(1) if version_match else None,
    }


def _parse_repository_commit(path: Path) -> str | None:
    if not path.is_file() or path.is_symlink():
        return None
    for line in _read_text(path).splitlines():
        value = line.strip()
        if re.fullmatch(r"[0-9a-f]{40}", value):
            return value
    return None


def _verify_build_context(
    parent: Path,
    *,
    context_name: str,
    expected_runs: int,
    root: Path,
    issues: list[HistoricalContextIssue],
) -> HistoricalBuildModelEvidence | None:
    directories = (
        sorted(path for path in parent.iterdir() if path.is_dir())
        if parent.is_dir()
        else []
    )
    if len(directories) != 1:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code=f"{context_name}_build_directory_ambiguous",
                message=(
                    f"Expected exactly one {context_name} BuildModel directory; "
                    f"found {len(directories)}."
                ),
                relative_path=_relative(parent, root),
            )
        )
        return None
    directory = directories[0]
    dif = _unique(directory, "Dif_*.fxout")
    raw = _unique(directory, "Raw_*.fxout")
    pdb_list = _unique(directory, "PdbList_*.fxout")
    mutation_file = directory / "individual_list.txt"
    if dif is None or raw is None or pdb_list is None or not mutation_file.is_file():
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code=f"{context_name}_build_outputs_missing",
                message=(
                    f"The {context_name} BuildModel directory lacks a unique Dif, "
                    "Raw, PdbList, or individual_list output."
                ),
                relative_path=_relative(directory, root),
            )
        )
        return None
    try:
        contract = parse_buildmodel_contract(
            dif,
            raw,
            pdb_list,
            expected_runs=expected_runs,
        )
        mutation = _parse_mutation_code(mutation_file)
    except FoldXExecutionError as exc:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code=f"{context_name}_build_contract_failed",
                message=str(exc),
                relative_path=_relative(directory, root),
            )
        )
        return None
    for label in contract.mutant_labels:
        mutant = directory / label
        if not mutant.is_file() or mutant.is_symlink():
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code=f"{context_name}_mutant_pdb_missing",
                    message=f"BuildModel lists a missing mutant PDB: {label}",
                    relative_path=_relative(directory, root),
                )
            )
    return HistoricalBuildModelEvidence(
        context_name=context_name,
        expected_runs=expected_runs,
        mutation_code=mutation,
        differences=contract.differences,
        mutant_labels=contract.mutant_labels,
        maximum_raw_difference_error=contract.maximum_raw_difference_error,
        relative_directory=_relative(directory, root),
    )


def _verify_binding_context(
    multimer_parent: Path,
    *,
    expected_runs: int,
    root: Path,
    issues: list[HistoricalContextIssue],
) -> tuple[tuple[str, str] | None, tuple[float, ...], tuple[str, ...]]:
    directories = (
        sorted(path for path in multimer_parent.iterdir() if path.is_dir())
        if multimer_parent.is_dir()
        else []
    )
    if len(directories) != 1:
        return None, (), ()
    directory = directories[0]
    wt_dirs = sorted(path for path in directory.glob("wt_*") if path.is_dir())
    mutant_dirs = sorted(path for path in directory.glob("mut_*") if path.is_dir())
    if len(wt_dirs) != 1 or len(mutant_dirs) != expected_runs:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="binding_directory_count_mismatch",
                message=(
                    "Expected one WT AnalyseComplex directory and "
                    f"{expected_runs} mutant directories; found "
                    f"{len(wt_dirs)} and {len(mutant_dirs)}."
                ),
                relative_path=_relative(directory, root),
            )
        )
        return None, (), ()
    wt_file = _unique(wt_dirs[0], "Interaction_*_AC.fxout")
    if wt_file is None:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="binding_wildtype_output_missing",
                message="WT AnalyseComplex Interaction output is missing or ambiguous.",
                relative_path=_relative(wt_dirs[0], root),
            )
        )
        return None, (), ()
    try:
        wt = parse_interaction_record(wt_file)
    except FoldXExecutionError as exc:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="binding_wildtype_parse_failed",
                message=str(exc),
                relative_path=_relative(wt_file, root),
            )
        )
        return None, (), ()
    groups = (wt.group1, wt.group2)
    values: list[float] = []
    paths: list[str] = []
    for directory_path in mutant_dirs:
        interaction = _unique(directory_path, "Interaction_*_AC.fxout")
        if interaction is None:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="binding_mutant_output_missing",
                    message="Mutant AnalyseComplex output is missing or ambiguous.",
                    relative_path=_relative(directory_path, root),
                )
            )
            continue
        try:
            mutant = parse_interaction_record(interaction, expected_groups=groups)
        except FoldXExecutionError as exc:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="binding_mutant_parse_failed",
                    message=str(exc),
                    relative_path=_relative(interaction, root),
                )
            )
            continue
        values.append(mutant.interaction_energy - wt.interaction_energy)
        paths.append(_relative(interaction, root))
    return groups, tuple(values), tuple(paths)


def _compare_structural_results(
    record: dict[str, str],
    monomer: HistoricalBuildModelEvidence | None,
    complex_evidence: HistoricalBuildModelEvidence | None,
    binding_values: tuple[float, ...],
    binding_paths: tuple[str, ...],
    issues: list[HistoricalContextIssue],
) -> list[HistoricalMetric]:
    metrics: list[HistoricalMetric] = []
    if monomer is not None:
        metrics.append(
            _compare_metric(
                "ddg_monomer",
                _mean(monomer.differences),
                record.get("ddg_monomer"),
                monomer.relative_directory,
                issues,
            )
        )
    fold_fields = _nonempty_numeric_fields(record, "ddg_fold_", exclude_suffix="_sd")
    if complex_evidence is not None:
        if len(fold_fields) != 1:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="complex_fold_field_ambiguous",
                    message=(
                        "Expected exactly one non-empty ddg_fold_<partner> field in "
                        f"structural_results.csv; found {sorted(fold_fields)}."
                    ),
                    relative_path="smoke/output/structural_results.csv",
                )
            )
        else:
            name, value = next(iter(fold_fields.items()))
            metrics.append(
                _compare_metric(
                    name,
                    _mean(complex_evidence.differences),
                    str(value),
                    complex_evidence.relative_directory,
                    issues,
                )
            )
    binding_fields = _nonempty_numeric_fields(record, "ddg_binding_", exclude_suffix="_sd")
    if binding_values:
        if len(binding_fields) != 1:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="binding_field_ambiguous",
                    message=(
                        "Expected exactly one non-empty ddg_binding_<partner> field "
                        f"in structural_results.csv; found {sorted(binding_fields)}."
                    ),
                    relative_path="smoke/output/structural_results.csv",
                )
            )
        else:
            name, value = next(iter(binding_fields.items()))
            source = binding_paths[0] if binding_paths else "smoke/output/foldx_runs"
            metrics.append(
                _compare_metric(
                    name,
                    _mean(binding_values),
                    str(value),
                    source,
                    issues,
                )
            )
    return metrics


def _compare_metric(
    metric_name: str,
    observed: float,
    comparison_text: str | None,
    source_relative_path: str,
    issues: list[HistoricalContextIssue],
    *,
    tolerance: float = 5e-4,
) -> HistoricalMetric:
    comparison: float | None = None
    difference: float | None = None
    try:
        comparison = float(comparison_text) if comparison_text not in (None, "") else None
    except ValueError:
        comparison = None
    if comparison is None or not math.isfinite(comparison):
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code="structural_result_missing_metric",
                message=f"structural_results.csv lacks a finite {metric_name} value.",
                relative_path="smoke/output/structural_results.csv",
            )
        )
    else:
        difference = abs(observed - comparison)
        if difference > tolerance:
            issues.append(
                HistoricalContextIssue(
                    severity=HistoricalIssueSeverity.ERROR,
                    code="structural_result_metric_mismatch",
                    message=(
                        f"Recomputed {metric_name}={observed:.10g} disagrees with "
                        f"structural_results.csv value {comparison:.10g}; "
                        f"absolute difference={difference:.6g}."
                    ),
                    relative_path="smoke/output/structural_results.csv",
                )
            )
    return HistoricalMetric(
        metric_name=metric_name,
        value=observed,
        units="kcal/mol",
        source_relative_path=source_relative_path,
        comparison_value=comparison,
        absolute_difference=difference,
    )


def _write_report(
    report: HistoricalContextReport,
    output_directory: str | Path,
    *,
    overwrite: bool,
) -> Path:
    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise FoldXExecutionOutputExistsError(
                f"output directory already exists: {target}; use --force"
            )
        _verify_existing_report(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent))
    try:
        _write_json(staging / "historical_context_report.json", report.to_record())
        _write_json(staging / "historical_context_summary.json", report.summary())
        _write_issues_csv(staging / "historical_context_issues.csv", report.issues)
        _write_metrics_csv(staging / "historical_context_metrics.csv", report.metrics)
        (staging / "historical_context_report.md").write_text(
            _render_markdown(report),
            encoding="utf-8",
        )
        hashes = {
            path.name: _sha256_file(path)
            for path in sorted(staging.iterdir())
            if path.is_file()
        }
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "verification_scope": _SCOPE,
                "context_id": report.context_id,
                "summary": report.summary(),
                "scientific_status": {
                    "historical_output_contract_verified": (
                        report.status is not HistoricalContextStatus.FAIL
                    ),
                    "historical_binary_identity_resolved": (
                        report.runtime_identity.executed_binary_sha256_known
                    ),
                    "fresh_v8_execution_observed": False,
                    "scientifically_validated": False,
                    "isds_v1_modified": False,
                },
                "output_sha256": hashes,
            },
        )
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def _verify_existing_report(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise FoldXExecutionOutputExistsError(
            f"existing historical report is not a safe directory: {target}"
        )
    manifest = target / _MANIFEST
    if not manifest.is_file() or manifest.is_symlink():
        raise FoldXExecutionOutputExistsError(
            "--force only replaces a recognized historical-context report bundle"
        )
    try:
        record = json.loads(_read_text(manifest))
    except json.JSONDecodeError as exc:
        raise FoldXExecutionOutputExistsError(
            "existing historical-context manifest is invalid"
        ) from exc
    if record.get("verification_scope") != _SCOPE:
        raise FoldXExecutionOutputExistsError(
            "--force only replaces a recognized historical-context report bundle"
        )
    hashes = record.get("output_sha256")
    if not isinstance(hashes, dict):
        raise FoldXExecutionOutputExistsError(
            "existing historical-context manifest has no hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    actual = {path.name for path in target.iterdir() if path.is_file() and not path.is_symlink()}
    if expected != actual:
        raise FoldXExecutionOutputExistsError(
            "existing historical-context report differs from its manifest"
        )
    for name, digest in hashes.items():
        if not isinstance(name, str) or not isinstance(digest, str):
            raise FoldXExecutionOutputExistsError(
                "existing historical-context hash registry is invalid"
            )
        if _sha256_file(target / name) != digest:
            raise FoldXExecutionOutputExistsError(
                f"existing historical-context file failed verification: {name}"
            )


def _render_markdown(report: HistoricalContextReport) -> str:
    lines = [
        "# Historical FoldX context verification",
        "",
        f"- Status: **{report.status.value}**",
        f"- Context ID: `{report.context_id}`",
        f"- Repository commit: `{report.repository_commit or 'not recovered'}`",
        f"- Variant: `{report.variant_id or 'not recovered'}`",
        f"- System: `{report.system_id or 'not recovered'}`",
        f"- Expected FoldX runs: {report.expected_runs}",
        f"- Checksums verified: {report.checksums_verified}",
        f"- Checksum failures: {report.checksum_failures}",
        "",
        "## Runtime identity",
        "",
        f"- Executed path: `{report.runtime_identity.executed_binary_path or 'not recovered'}`",
        f"- Metadata path: `{report.runtime_identity.metadata_binary_path or 'not recovered'}`",
        (
            "- Metadata SHA-256: `"
            f"{report.runtime_identity.metadata_binary_sha256 or 'not recovered'}`"
        ),
        f"- Executed binary SHA-256 known: {report.runtime_identity.executed_binary_sha256_known}",
        "",
        "## Recovered metrics",
        "",
        "| Metric | Recomputed | Recorded | Absolute difference |",
        "|---|---:|---:|---:|",
    ]
    for item in report.metrics:
        recorded = "" if item.comparison_value is None else f"{item.comparison_value:.6g}"
        difference = "" if item.absolute_difference is None else f"{item.absolute_difference:.3g}"
        lines.append(
            f"| {item.metric_name} | {item.value:.6g} | {recorded} | {difference} |"
        )
    lines.extend(["", "## Findings", ""])
    if report.issues:
        for issue in report.issues:
            lines.append(f"- **{issue.severity.value} / {issue.code}:** {issue.message}")
    else:
        lines.append("- No findings.")
    lines.extend(["", "## Interpretation boundary", ""])
    lines.extend(f"- {item}" for item in report.scientific_interpretation)
    lines.append("")
    return "\n".join(lines)


def _write_issues_csv(path: Path, issues: Iterable[HistoricalContextIssue]) -> None:
    fields = ["severity", "code", "message", "relative_path"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for issue in issues:
            writer.writerow(issue.to_record())


def _write_metrics_csv(path: Path, metrics: Iterable[HistoricalMetric]) -> None:
    fields = [
        "metric_name",
        "value",
        "units",
        "source_relative_path",
        "comparison_value",
        "absolute_difference",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for metric in metrics:
            writer.writerow(metric.to_record())


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _safe_single_csv_record(
    path: Path,
    issues: list[HistoricalContextIssue],
    *,
    root: Path,
    code: str,
) -> dict[str, str]:
    """Read one historical CSV row while preserving an auditable failure bundle."""

    try:
        return _read_single_csv_record(path)
    except (FoldXExecutionError, OSError, UnicodeError, csv.Error) as exc:
        issues.append(
            HistoricalContextIssue(
                severity=HistoricalIssueSeverity.ERROR,
                code=code,
                message=str(exc),
                relative_path=_relative(path, root),
            )
        )
        return {}


def _read_single_csv_record(path: Path) -> dict[str, str]:
    if not path.is_file() or path.is_symlink():
        raise FoldXExecutionError(f"missing or unsafe CSV file: {path}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise FoldXExecutionError(
            f"expected exactly one data row in historical smoke CSV: {path.name}"
        )
    return {str(key): "" if value is None else str(value) for key, value in rows[0].items()}


def _variant_label(record: dict[str, str]) -> str | None:
    gene = _clean_optional(record.get("gene"))
    ref = _clean_optional(record.get("ref_aa"))
    position = _clean_optional(record.get("position"))
    alt = _clean_optional(record.get("alt_aa"))
    if all((gene, ref, position, alt)):
        return f"{gene}:{ref}{position}{alt}"
    return None


def _parse_mutation_code(path: Path) -> str:
    lines = [line.strip() for line in _read_text(path).splitlines() if line.strip()]
    if len(lines) != 1 or not lines[0].endswith(";"):
        raise FoldXExecutionError(
            f"individual_list.txt must contain one semicolon-terminated mutation: {path}"
        )
    code = lines[0][:-1]
    if not re.fullmatch(r"[A-Z][A-Za-z0-9][1-9][0-9]{0,3}[A-Z]", code):
        raise FoldXExecutionError(f"unrecognized FoldX mutation code: {code!r}")
    return code


def _nonempty_numeric_fields(
    record: dict[str, str],
    prefix: str,
    *,
    exclude_suffix: str,
) -> dict[str, float]:
    values: dict[str, float] = {}
    for key, raw in record.items():
        if not key.startswith(prefix) or key.endswith(exclude_suffix) or raw.strip() == "":
            continue
        try:
            value = float(raw)
        except ValueError:
            continue
        if math.isfinite(value):
            values[key] = value
    return values


def _parse_positive_int(value: str | None, *, default: int) -> int:
    if value is None:
        return default
    try:
        parsed = int(value)
    except ValueError:
        return default
    return parsed if parsed > 0 else default


def _status_from_issues(issues: list[HistoricalContextIssue]) -> HistoricalContextStatus:
    if any(issue.severity is HistoricalIssueSeverity.ERROR for issue in issues):
        return HistoricalContextStatus.FAIL
    if issues:
        return HistoricalContextStatus.REVIEW_REQUIRED
    return HistoricalContextStatus.PASS


def _unique(directory: Path, pattern: str) -> Path | None:
    candidates = sorted(
        path
        for path in directory.glob(pattern)
        if path.is_file() and not path.is_symlink()
    )
    return candidates[0] if len(candidates) == 1 else None


def _mean(values: tuple[float, ...]) -> float:
    if not values:
        raise FoldXExecutionError("cannot calculate a mean from no values")
    return sum(values) / len(values)


def _read_text(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8", errors="strict")
    except (OSError, UnicodeError) as exc:
        raise FoldXExecutionError(f"could not read text file: {path}") from exc


def _relative(path: Path, root: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.name


def _clean_optional(value: str | None) -> str | None:
    if value is None:
        return None
    cleaned = value.strip()
    return cleaned or None


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
