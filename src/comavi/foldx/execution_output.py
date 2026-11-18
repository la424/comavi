"""Atomic output bundles for protein-only FoldX execution."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Mapping

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXExecutionOutputExistsError
from .execution_models import FoldXProteinExecution

_SCOPE = "foldx_protein_execution_v1"
_MANIFEST = "foldx_protein_run_manifest.json"


def write_foldx_protein_execution(
    execution: FoldXProteinExecution,
    output_directory: str | Path,
    *,
    file_artifacts: Mapping[str, Path] | None = None,
    text_artifacts: Mapping[str, str] | None = None,
    overwrite: bool = False,
) -> Path:
    """Write a complete FoldX run bundle atomically."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise FoldXExecutionOutputExistsError(
                f"output directory already exists: {target}; use --force or --resume"
            )
        _validate_existing_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_json(staging / "foldx_protein_execution.json", execution.to_record())
        _write_json(staging / "run_summary.json", execution.summary())
        _write_json(
            staging / "run_specification.json",
            execution.specification.to_record(),
        )
        _write_json(
            staging / "resolved_mutation.json",
            execution.resolved_mutation.to_record(),
        )
        _write_jsonl(
            staging / "command_records.jsonl",
            [item.to_record() for item in execution.commands],
        )
        _write_command_csv(staging / "command_records.csv", execution)
        _write_jsonl(
            staging / "energy_observations.jsonl",
            [item.to_record() for item in execution.observations],
        )
        _write_observation_csv(staging / "energy_observations.csv", execution)
        _write_jsonl(
            staging / "structural_results.jsonl",
            [item.to_record() for item in execution.results],
        )
        _write_result_csv(staging / "structural_results.csv", execution)
        _write_jsonl(
            staging / "execution_issues.jsonl",
            [item.to_record() for item in execution.issues],
        )
        _write_issue_csv(staging / "execution_issues.csv", execution)
        _write_jsonl(
            staging / "artifacts.jsonl",
            [item.to_record() for item in execution.artifacts],
        )
        _write_artifact_csv(staging / "artifacts.csv", execution)

        file_artifacts = dict(file_artifacts or {})
        text_artifacts = dict(text_artifacts or {})
        if set(file_artifacts) & set(text_artifacts):
            raise FoldXExecutionOutputExistsError(
                "an artifact name cannot be supplied as both file and text"
            )
        for name, source in sorted(file_artifacts.items()):
            _validate_artifact_name(name)
            source_path = Path(source)
            if not source_path.is_file() or source_path.is_symlink():
                raise FoldXExecutionOutputExistsError(
                    f"artifact source is missing or unsafe: {source_path}"
                )
            shutil.copyfile(source_path, staging / name)
        for name, text in sorted(text_artifacts.items()):
            _validate_artifact_name(name)
            (staging / name).write_text(text, encoding="utf-8")
        _verify_declared_artifacts(staging, execution)

        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "execution_scope": _SCOPE,
                "run_fingerprint": execution.run_fingerprint,
                "summary": execution.summary(),
                "privacy": {
                    "absolute_binary_path_retained": False,
                    "absolute_working_directory_retained": False,
                    "binary_copied": False,
                    "rotabase_copied": False,
                },
                "scientific_status": {
                    "protein_only_execution_implemented": True,
                    "runtime_scoring_smoke_tested_before_run": (
                        execution.runtime_scoring_smoke_tested_before_run
                    ),
                    "runtime_execution_ready_before_run": (
                        execution.runtime_execution_ready_before_run
                    ),
                    "successful_execution_observed": (
                        execution.status.value == "success"
                    ),
                    "scientifically_validated": execution.scientifically_validated,
                    "dna_execution_implemented": False,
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


def load_foldx_execution_manifest(
    output_directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> dict[str, object]:
    """Load and optionally verify one completed execution manifest."""

    root = Path(output_directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXExecutionOutputExistsError(
            f"FoldX execution bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("execution_scope") != _SCOPE:
        raise FoldXExecutionOutputExistsError(
            f"unrecognized FoldX execution scope in {root / _MANIFEST}"
        )
    if verify_hashes:
        _verify_bundle_files(root, manifest)
    summary = _read_json(root / "run_summary.json")
    execution = _read_json(root / "foldx_protein_execution.json")
    if manifest.get("summary") != summary:
        raise FoldXExecutionOutputExistsError(
            "FoldX execution manifest summary disagrees with run_summary.json"
        )
    fingerprint = manifest.get("run_fingerprint")
    if (
        not isinstance(fingerprint, str)
        or execution.get("run_fingerprint") != fingerprint
        or summary.get("run_fingerprint") != fingerprint
    ):
        raise FoldXExecutionOutputExistsError(
            "FoldX execution fingerprint is inconsistent across canonical records"
        )
    for field in (
        "run_id",
        "status",
        "variant_id",
        "system_id",
        "view_id",
        "mutation_code",
    ):
        execution_value = _execution_summary_value(execution, field)
        if summary.get(field) != execution_value:
            raise FoldXExecutionOutputExistsError(
                f"FoldX execution summary field disagrees with canonical record: {field}"
            )
    return manifest


def _execution_summary_value(
    execution: dict[str, object],
    field: str,
) -> object:
    if field in {"run_id", "status", "view_id"}:
        return execution.get(field)
    specification = execution.get("specification")
    mutation = execution.get("resolved_mutation")
    if not isinstance(specification, dict) or not isinstance(mutation, dict):
        raise FoldXExecutionOutputExistsError(
            "canonical FoldX execution record is missing nested identity records"
        )
    if field in {"variant_id", "system_id"}:
        return specification.get(field)
    if field == "mutation_code":
        return mutation.get(field)
    raise FoldXExecutionOutputExistsError(
        f"unsupported FoldX summary relationship field: {field}"
    )


def _verify_declared_artifacts(
    staging: Path,
    execution: FoldXProteinExecution,
) -> None:
    declared = {item.relative_path: item for item in execution.artifacts}
    for name, provenance in declared.items():
        path = staging / name
        if not path.is_file() or path.is_symlink():
            raise FoldXExecutionOutputExistsError(
                f"declared execution artifact was not written: {name}"
            )
        observed_size = path.stat().st_size
        observed_sha = _sha256_file(path)
        if observed_size != provenance.size_bytes or observed_sha != provenance.sha256:
            raise FoldXExecutionOutputExistsError(
                f"execution artifact differs from declared provenance: {name}"
            )


def _write_command_csv(path: Path, execution: FoldXProteinExecution) -> None:
    fields = [
        "step_id",
        "command_name",
        "status",
        "return_code",
        "timed_out",
        "duration_seconds",
        "stdout_bytes",
        "stderr_bytes",
        "stdout_truncated",
        "stderr_truncated",
        "arguments",
        "expected_outputs",
        "observed_outputs",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in execution.commands:
            writer.writerow(
                {
                    "step_id": item.step_id,
                    "command_name": item.command_name,
                    "status": item.status.value,
                    "return_code": "" if item.return_code is None else item.return_code,
                    "timed_out": item.timed_out,
                    "duration_seconds": f"{item.duration_seconds:.6f}",
                    "stdout_bytes": item.stdout_bytes,
                    "stderr_bytes": item.stderr_bytes,
                    "stdout_truncated": item.stdout_truncated,
                    "stderr_truncated": item.stderr_truncated,
                    "arguments": json.dumps(list(item.arguments)),
                    "expected_outputs": json.dumps(list(item.expected_outputs)),
                    "observed_outputs": json.dumps(list(item.observed_outputs)),
                }
            )


def _write_observation_csv(path: Path, execution: FoldXProteinExecution) -> None:
    fields = [
        "metric_name",
        "structure_role",
        "replicate_index",
        "partner_group_id",
        "value",
        "units",
        "source_artifact",
    ]
    _write_records_csv(
        path,
        fields,
        [item.to_record() for item in execution.observations],
    )


def _write_result_csv(path: Path, execution: FoldXProteinExecution) -> None:
    fields = [
        "variant_id",
        "system_id",
        "view_id",
        "component_id",
        "axis",
        "metric_name",
        "status",
        "quality_status",
        "value",
        "units",
        "failure_reason",
        "partner_group_id",
        "replicate_count",
        "dispersion",
    ]
    _write_records_csv(
        path,
        fields,
        [item.to_record() for item in execution.results],
    )


def _write_issue_csv(path: Path, execution: FoldXProteinExecution) -> None:
    fields = ["severity", "code", "message", "step_id", "artifact_name"]
    _write_records_csv(
        path,
        fields,
        [item.to_record() for item in execution.issues],
    )


def _write_artifact_csv(path: Path, execution: FoldXProteinExecution) -> None:
    fields = ["role", "relative_path", "sha256", "size_bytes"]
    _write_records_csv(
        path,
        fields,
        [item.to_record() for item in execution.artifacts],
    )


def _write_records_csv(
    path: Path,
    fields: list[str],
    records: list[dict[str, object]],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    field: "" if record.get(field) is None else record.get(field)
                    for field in fields
                }
            )


def _write_jsonl(path: Path, records: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _hash_outputs(root: Path) -> dict[str, str]:
    return {
        path.name: _sha256_file(path)
        for path in sorted(root.iterdir())
        if path.is_file()
    }


def _validate_existing_for_overwrite(target: Path) -> None:
    load_foldx_execution_manifest(target, verify_hashes=True)


def _verify_bundle_files(root: Path, manifest: dict[str, object]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise FoldXExecutionOutputExistsError(
            "FoldX execution manifest has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise FoldXExecutionOutputExistsError(
            "FoldX execution bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise FoldXExecutionOutputExistsError(
            "FoldX execution bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise FoldXExecutionOutputExistsError(
                "invalid FoldX execution hash registry entry"
            )
        if _sha256_file(root / name) != expected_hash:
            raise FoldXExecutionOutputExistsError(
                f"FoldX execution file failed SHA-256 verification: {name}"
            )


def _read_json(path: Path) -> dict[str, object]:
    if not path.is_file() or path.is_symlink():
        raise FoldXExecutionOutputExistsError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXExecutionOutputExistsError(
            f"could not read JSON file: {path}"
        ) from exc
    if not isinstance(value, dict):
        raise FoldXExecutionOutputExistsError(
            f"JSON file must contain an object: {path}"
        )
    return value


def _validate_artifact_name(name: str) -> None:
    if not name or Path(name).name != name or name in {".", ".."}:
        raise FoldXExecutionOutputExistsError(
            f"execution artifact must be a safe basename: {name!r}"
        )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
