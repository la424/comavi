"""Verified loading of biological-assembly realization bundles."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

from ..domain import PolymerType
from .assembly_models import (
    AssemblyComponentInstance,
    AssemblyRealizationBundle,
    AssemblyRealizationIssue,
    CartesianOperator,
)
from .errors import StructureInspectionError
from .models import StructureIssueSeverity

_SCOPE = "biological_assembly_realization_v1"
_MANIFEST = "assembly_realization_manifest.json"


def load_assembly_realization(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> AssemblyRealizationBundle:
    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise StructureInspectionError(
            f"assembly-realization bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("realization_scope") != _SCOPE:
        raise StructureInspectionError(
            f"unrecognized assembly-realization scope in {root / _MANIFEST}"
        )
    if verify_hashes:
        _verify_files(root, manifest)
    source = _required_object(manifest, "source")
    parser = _required_object(manifest, "parser")
    summary = _required_object(manifest, "summary")
    try:
        operators = tuple(
            _operator_from_record(item)
            for item in _read_jsonl(root / "operators.jsonl")
        )
        components = tuple(
            _component_from_record(item)
            for item in _read_jsonl(root / "assembly_components.jsonl")
        )
        issues = tuple(
            _issue_from_record(item)
            for item in _read_jsonl(root / "assembly_issues.jsonl")
        )
        bundle = AssemblyRealizationBundle(
            source_name=_required_string(source, "name"),
            source_sha256=_required_string(source, "sha256"),
            source_inspection_manifest_sha256=_required_string(
                source, "inspection_manifest_sha256"
            ),
            structure_id=_required_string(summary, "structure_id"),
            assembly_id=_required_string(summary, "assembly_id"),
            model_number=_required_int(summary, "model_number"),
            operators=operators,
            components=components,
            issues=issues,
            parser_name=_required_string(parser, "name"),
            parser_version=_required_string(parser, "version"),
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise StructureInspectionError(
            f"assembly-realization records violate the v8 schema: {exc}"
        ) from exc
    if summary != bundle.summary():
        raise StructureInspectionError(
            "assembly manifest summary disagrees with recomputed canonical records"
        )
    expected_source = {
        "name": bundle.source_name,
        "sha256": bundle.source_sha256,
        "inspection_manifest_sha256": (
            bundle.source_inspection_manifest_sha256
        ),
    }
    if source != expected_source:
        raise StructureInspectionError(
            "assembly manifest source provenance disagrees with canonical records"
        )
    expected_parser = {
        "name": bundle.parser_name,
        "version": bundle.parser_version,
    }
    if parser != expected_parser:
        raise StructureInspectionError(
            "assembly manifest parser provenance disagrees with canonical records"
        )
    return bundle


def assembly_manifest_sha256(directory: str | Path) -> str:
    path = Path(directory) / _MANIFEST
    if not path.is_file() or path.is_symlink():
        raise StructureInspectionError(f"missing or unsafe assembly manifest: {path}")
    return _sha256_file(path)


def _operator_from_record(record: dict[str, Any]) -> CartesianOperator:
    return CartesianOperator(
        operator_id=_required_string(record, "operator_id"),
        matrix=_matrix(record.get("matrix")),
        vector=_vector(record.get("vector")),
        operator_type=_optional_string(record.get("operator_type")),
        name=_optional_string(record.get("name")),
        symmetry_operation=_optional_string(record.get("symmetry_operation")),
    )


def _component_from_record(record: dict[str, Any]) -> AssemblyComponentInstance:
    item = AssemblyComponentInstance(
        structure_id=_required_string(record, "structure_id"),
        assembly_id=_required_string(record, "assembly_id"),
        source_component_id=_required_string(record, "source_component_id"),
        source_asym_id=_required_string(record, "source_asym_id"),
        source_entity_id=_optional_string(record.get("source_entity_id")),
        source_author_chain_id=_optional_string(
            record.get("source_author_chain_id")
        ),
        polymer_type=PolymerType(_required_string(record, "polymer_type")),
        label=_required_string(record, "label"),
        copy_index=_required_int(record, "copy_index"),
        operator_ids=_string_tuple(record.get("operator_ids"), "operator_ids"),
        composite_matrix=_matrix(record.get("composite_matrix")),
        composite_vector=_vector(record.get("composite_vector")),
    )
    _require_identifier(record, "assembly_component_id", item.assembly_component_id)
    return item


def _issue_from_record(record: dict[str, Any]) -> AssemblyRealizationIssue:
    return AssemblyRealizationIssue(
        severity=StructureIssueSeverity(_required_string(record, "severity")),
        code=_required_string(record, "code"),
        message=_required_string(record, "message"),
        source_asym_id=_optional_string(record.get("source_asym_id")),
        operator_expression=_optional_string(record.get("operator_expression")),
    )


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise StructureInspectionError(
            "assembly manifest has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise StructureInspectionError(
            "assembly bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise StructureInspectionError(
            "assembly bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise StructureInspectionError("invalid assembly hash registry entry")
        if _sha256_file(root / name) != expected_hash:
            raise StructureInspectionError(
                f"assembly bundle file failed SHA-256 verification: {name}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise StructureInspectionError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise StructureInspectionError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise StructureInspectionError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path) -> Iterable[dict[str, Any]]:
    if not path.is_file() or path.is_symlink():
        raise StructureInspectionError(f"missing or unsafe JSONL file: {path}")
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                value = json.loads(line)
            except json.JSONDecodeError as exc:
                raise StructureInspectionError(
                    f"invalid JSONL record in {path.name} line {line_number}"
                ) from exc
            if not isinstance(value, dict):
                raise StructureInspectionError(
                    f"JSONL record in {path.name} line {line_number} is not an object"
                )
            yield value


def _matrix(value: object) -> tuple[tuple[float, float, float], ...]:
    if not isinstance(value, list) or len(value) != 3:
        raise StructureInspectionError("matrix must be a three-row list")
    rows: list[tuple[float, float, float]] = []
    for row in value:
        if not isinstance(row, list) or len(row) != 3:
            raise StructureInspectionError("matrix row must contain three values")
        rows.append(tuple(float(item) for item in row))
    return tuple(rows)


def _vector(value: object) -> tuple[float, float, float]:
    if not isinstance(value, list) or len(value) != 3:
        raise StructureInspectionError("vector must contain three values")
    return tuple(float(item) for item in value)  # type: ignore[return-value]


def _required_object(record: dict[str, Any], key: str) -> dict[str, Any]:
    value = record.get(key)
    if not isinstance(value, dict):
        raise StructureInspectionError(f"manifest field {key!r} must be an object")
    return value


def _required_string(record: dict[str, Any], key: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise StructureInspectionError(f"field {key!r} must be a nonblank string")
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise StructureInspectionError("optional string field must be nonblank")
    return value.strip()


def _required_int(record: dict[str, Any], key: str) -> int:
    value = record.get(key)
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise StructureInspectionError(f"field {key!r} must be a positive integer")
    return value


def _string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise StructureInspectionError(f"{field_name} must be a list")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise StructureInspectionError(
                f"{field_name} must contain nonblank strings"
            )
        result.append(item.strip())
    return tuple(result)


def _require_identifier(
    record: dict[str, Any], field_name: str, expected: str
) -> None:
    observed = _required_string(record, field_name)
    if observed != expected:
        raise StructureInspectionError(
            f"serialized {field_name} does not match recomputed identifier"
        )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
