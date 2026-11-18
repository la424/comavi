"""Validation and loading of pinned FoldX runtime-parity fixtures."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

from .errors import FoldXExecutionError
from .parity_models import (
    FoldXParityFixture,
    ParityFixtureView,
    ParityMetricExpectation,
)

FIXTURE_SCOPE = "comavi_v8_real_foldx_runtime_parity_fixture_v1"
_SAFE_NAME = frozenset(
    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-"
)


def load_parity_fixture(directory: str | Path) -> FoldXParityFixture:
    """Load and validate one pinned runtime-parity fixture."""

    root = Path(directory).expanduser().resolve()
    if not root.is_dir() or root.is_symlink():
        raise FoldXExecutionError(
            f"parity fixture is not a regular directory: {root}"
        )
    manifest_path = root / "FIXTURE_PROVENANCE.json"
    record = read_json(manifest_path, error_type=FoldXExecutionError)
    scope = record.get("scope")
    if scope != FIXTURE_SCOPE:
        raise FoldXExecutionError(
            f"unsupported parity fixture scope: {scope!r}"
        )
    views = _load_views(root, record.get("views"))
    expectations = _load_expectations(record.get("metric_expectations"), views)
    return FoldXParityFixture(
        root=root,
        scope=scope,
        manifest_sha256=sha256_file(manifest_path),
        views=views,
        expectations=expectations,
    )


def _load_views(root: Path, value: object) -> tuple[ParityFixtureView, ...]:
    if not isinstance(value, list) or not value:
        raise FoldXExecutionError("parity fixture must define at least one view")
    views: list[ParityFixtureView] = []
    names: set[str] = set()
    for item in value:
        if not isinstance(item, dict):
            raise FoldXExecutionError("parity fixture views must be objects")
        name = safe_basename(item.get("view_name"), "view_name")
        if name in names:
            raise FoldXExecutionError(f"duplicate parity view name: {name}")
        names.add(name)
        run_spec_name = safe_basename(item.get("run_spec"), "run_spec")
        view_directory = root / name
        specification_path = root / run_spec_name
        if not view_directory.is_dir() or view_directory.is_symlink():
            raise FoldXExecutionError(
                f"parity view directory is missing or unsafe: {name}"
            )
        if not specification_path.is_file() or specification_path.is_symlink():
            raise FoldXExecutionError(
                f"parity run specification is missing or unsafe: {run_spec_name}"
            )
        views.append(
            ParityFixtureView(
                name=name,
                view_directory=view_directory,
                specification_path=specification_path,
            )
        )
    return tuple(views)


def _load_expectations(
    value: object,
    views: tuple[ParityFixtureView, ...],
) -> tuple[ParityMetricExpectation, ...]:
    if not isinstance(value, list) or not value:
        raise FoldXExecutionError(
            "parity fixture must define metric_expectations"
        )
    view_names = {item.name for item in views}
    expectations: list[ParityMetricExpectation] = []
    metric_names: set[str] = set()
    for item in value:
        if not isinstance(item, dict):
            raise FoldXExecutionError(
                "parity metric expectations must be objects"
            )
        metric_name = safe_identifier(item.get("metric_name"), "metric_name")
        if metric_name in metric_names:
            raise FoldXExecutionError(
                f"duplicate parity metric expectation: {metric_name}"
            )
        metric_names.add(metric_name)
        view_name = safe_basename(item.get("view_name"), "view_name")
        if view_name not in view_names:
            raise FoldXExecutionError(
                f"metric expectation references unknown view: {view_name}"
            )
        axis = safe_identifier(item.get("axis"), "axis")
        partner = item.get("partner_group_id")
        if partner is not None:
            partner = safe_identifier(partner, "partner_group_id")
        expectations.append(
            ParityMetricExpectation(
                metric_name=metric_name,
                view_name=view_name,
                axis=axis,
                partner_group_id=partner,
                expected_value=finite_number(
                    item.get("expected_value"),
                    "expected_value",
                ),
                units=nonempty_string(item.get("units"), "units"),
            )
        )
    return tuple(expectations)


def read_json(
    path: Path,
    *,
    error_type: type[Exception] = FoldXExecutionError,
) -> dict[str, Any]:
    """Read one JSON object using the caller's domain error type."""

    if not path.is_file() or path.is_symlink():
        raise error_type(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise error_type(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise error_type(f"JSON file must contain an object: {path}")
    return value


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    """Read a JSON-lines file containing only objects."""

    if not path.is_file() or path.is_symlink():
        raise FoldXExecutionError(f"missing or unsafe JSONL file: {path}")
    rows: list[dict[str, Any]] = []
    try:
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            value = json.loads(line)
            if not isinstance(value, dict):
                raise ValueError("JSONL rows must be objects")
            rows.append(value)
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        raise FoldXExecutionError(f"could not parse JSONL file: {path}") from exc
    return rows


def sha256_file(path: Path) -> str:
    """Return a streaming SHA-256 for one regular file."""

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_basename(value: object, field: str) -> str:
    """Validate a portable, path-free fixture name."""

    text = nonempty_string(value, field)
    if text in {".", ".."} or any(char not in _SAFE_NAME for char in text):
        raise FoldXExecutionError(f"{field} must be a safe basename")
    return text


def safe_identifier(value: object, field: str) -> str:
    """Validate a compact schema identifier."""

    text = nonempty_string(value, field)
    allowed = _SAFE_NAME | frozenset(":")
    if any(char not in allowed for char in text):
        raise FoldXExecutionError(f"{field} contains unsupported characters")
    return text


def nonempty_string(value: object, field: str) -> str:
    """Return a stripped nonempty string."""

    if not isinstance(value, str) or not value.strip():
        raise FoldXExecutionError(f"{field} must be a nonempty string")
    return value.strip()


def optional_string(value: object) -> str | None:
    """Validate an optional nonempty string."""

    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise FoldXExecutionError(
            "optional string must be nonempty when present"
        )
    return value.strip()


def finite_number(value: object, field: str) -> float:
    """Return a finite real number, excluding booleans."""

    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise FoldXExecutionError(f"{field} must be numeric")
    number = float(value)
    if not math.isfinite(number):
        raise FoldXExecutionError(f"{field} must be finite")
    return number


def nonnegative_int(value: object, field: str) -> int:
    """Return a nonnegative integer, excluding booleans."""

    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise FoldXExecutionError(f"{field} must be a nonnegative integer")
    return value
