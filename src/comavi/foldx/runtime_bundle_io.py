"""Integrity-checked loading of FoldX runtime-inspection bundles."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from ..domain.provenance import BinaryProvenance
from .errors import FoldXInspectionError
from .models import (
    FoldXCompatibilityStatus,
    FoldXDataFileProvenance,
    FoldXIssueSeverity,
    FoldXProbeSummary,
    FoldXRotabaseStrategy,
    FoldXRuntimeInspection,
    FoldXRuntimeIssue,
)

_SCOPE = "foldx_runtime_inspection_v1"
_MANIFEST = "foldx_runtime_manifest.json"


def load_foldx_inspection(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> FoldXRuntimeInspection:
    """Load a sanitized runtime inspection and verify its hash registry."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXInspectionError(
            f"FoldX runtime bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("inspection_scope") != _SCOPE:
        raise FoldXInspectionError(
            f"unrecognized FoldX runtime scope in {root / _MANIFEST}"
        )
    if verify_hashes:
        _verify_files(root, manifest)
    record = _read_json(root / "foldx_runtime.json")
    runtime = _runtime_from_record(record)
    if record != runtime.to_record():
        raise FoldXInspectionError(
            "serialized FoldX runtime record does not match canonical schema"
        )
    summary = manifest.get("summary")
    if not isinstance(summary, dict) or summary != runtime.summary():
        raise FoldXInspectionError(
            "FoldX runtime manifest summary disagrees with canonical record"
        )
    return runtime


def foldx_runtime_manifest_sha256(directory: str | Path) -> str:
    """Return the SHA-256 of a verified FoldX runtime manifest."""

    root = Path(directory)
    load_foldx_inspection(root)
    return _sha256_file(root / _MANIFEST)


def _runtime_from_record(record: dict[str, Any]) -> FoldXRuntimeInspection:
    try:
        binary_record = _object(record, "binary")
        binary = BinaryProvenance(
            binary_name=_string(binary_record, "binary_name"),
            sha256=_string(binary_record, "sha256"),
            size_bytes=_integer(binary_record, "size_bytes", minimum=1),
            reported_version=_optional_string(binary_record.get("reported_version")),
        )
        rotabase_record = record.get("rotabase")
        rotabase = None
        if rotabase_record is not None:
            if not isinstance(rotabase_record, dict):
                raise ValueError("rotabase must be an object or null")
            rotabase = FoldXDataFileProvenance(
                file_name=_string(rotabase_record, "file_name"),
                sha256=_string(rotabase_record, "sha256"),
                size_bytes=_integer(rotabase_record, "size_bytes", minimum=1),
                discovery_method=_string(rotabase_record, "discovery_method"),
            )
        probes = tuple(
            FoldXProbeSummary(
                probe_name=_string(item, "probe_name"),
                arguments=_string_tuple(item.get("arguments"), "arguments"),
                return_code=_optional_integer(item.get("return_code")),
                timed_out=_boolean(item, "timed_out"),
                duration_seconds=_number(item, "duration_seconds"),
                stdout_bytes=_integer(item, "stdout_bytes", minimum=0),
                stderr_bytes=_integer(item, "stderr_bytes", minimum=0),
                stdout_truncated=_boolean(item, "stdout_truncated"),
                stderr_truncated=_boolean(item, "stderr_truncated"),
            )
            for item in _object_list(record.get("probes"), "probes")
        )
        issues = tuple(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity(_string(item, "severity")),
                code=_string(item, "code"),
                message=_string(item, "message"),
                probe_name=_optional_string(item.get("probe_name")),
            )
            for item in _object_list(record.get("issues"), "issues")
        )
        return FoldXRuntimeInspection(
            binary=binary,
            binary_format=_string(record, "binary_format"),
            binary_architectures=_string_tuple(
                record.get("binary_architectures"),
                "binary_architectures",
            ),
            detected_version=_optional_string(record.get("detected_version")),
            tested_version=_string(record, "tested_version"),
            compatibility_status=FoldXCompatibilityStatus(
                _string(record, "compatibility_status")
            ),
            available_commands=_string_tuple(
                record.get("available_commands"),
                "available_commands",
            ),
            capabilities=_string_tuple(record.get("capabilities"), "capabilities"),
            probes=probes,
            issues=issues,
            rotabase=rotabase,
            rotabase_strategy=FoldXRotabaseStrategy(
                _string(record, "rotabase_strategy")
            ),
            host_system=_string(record, "host_system"),
            host_release=_string(record, "host_release"),
            host_machine=_string(record, "host_machine"),
            python_version=_string(record, "python_version"),
            timeout_seconds=_number(record, "timeout_seconds"),
            output_limit_bytes=_integer(record, "output_limit_bytes", minimum=1),
            scoring_smoke_tested=_boolean(record, "scoring_smoke_tested"),
            dna_scoring_smoke_tested=_boolean(
                record,
                "dna_scoring_smoke_tested",
            ),
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise FoldXInspectionError(
            f"FoldX runtime records violate the v8 schema: {exc}"
        ) from exc


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise FoldXInspectionError(
            "FoldX runtime manifest has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise FoldXInspectionError(
            "FoldX runtime bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise FoldXInspectionError(
            "FoldX runtime bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise FoldXInspectionError(
                "invalid FoldX runtime hash registry entry"
            )
        if _sha256_file(root / name) != expected_hash:
            raise FoldXInspectionError(
                f"FoldX runtime file failed SHA-256 verification: {name}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise FoldXInspectionError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXInspectionError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise FoldXInspectionError(f"JSON file must contain an object: {path}")
    return value


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _object(record: dict[str, Any], field: str) -> dict[str, Any]:
    value = record[field]
    if not isinstance(value, dict):
        raise ValueError(f"{field} must be an object")
    return value


def _object_list(value: Any, field: str) -> tuple[dict[str, Any], ...]:
    if not isinstance(value, list):
        raise ValueError(f"{field} must be a list")
    if not all(isinstance(item, dict) for item in value):
        raise ValueError(f"{field} must contain objects")
    return tuple(value)


def _string(record: dict[str, Any], field: str) -> str:
    value = record[field]
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a nonempty string")
    return value


def _optional_string(value: Any) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError("optional string must be nonempty when supplied")
    return value


def _string_tuple(value: Any, field: str) -> tuple[str, ...]:
    if not isinstance(value, list) or not all(
        isinstance(item, str) and item.strip() for item in value
    ):
        raise ValueError(f"{field} must be a list of nonempty strings")
    return tuple(value)


def _integer(record: dict[str, Any], field: str, *, minimum: int) -> int:
    value = record[field]
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{field} must be an integer >= {minimum}")
    return value


def _optional_integer(value: Any) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError("optional integer is invalid")
    return value


def _number(record: dict[str, Any], field: str) -> float:
    value = record[field]
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{field} must be numeric")
    return float(value)


def _boolean(record: dict[str, Any], field: str) -> bool:
    value = record[field]
    if not isinstance(value, bool):
        raise ValueError(f"{field} must be boolean")
    return value
