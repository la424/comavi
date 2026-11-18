"""Shared validation, identifiers, and serialization for COMAVI domain records."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, is_dataclass
from datetime import date, datetime
from enum import Enum
from pathlib import Path
from typing import Any, TypeVar

_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
E = TypeVar("E", bound=Enum)


class DomainValidationError(ValueError):
    """Raised when a domain record violates a scientific or schema invariant."""



def coerce_enum(value: E | str, enum_type: type[E], field_name: str) -> E:
    """Coerce a serialized enum value while returning a domain-specific error."""

    if isinstance(value, enum_type):
        return value
    try:
        return enum_type(value)
    except (TypeError, ValueError) as exc:
        allowed = ", ".join(repr(item.value) for item in enum_type)
        raise DomainValidationError(
            f"{field_name} must be one of: {allowed}; received {value!r}"
        ) from exc


def require_nonempty(value: str, field_name: str) -> str:
    cleaned = value.strip()
    if not cleaned:
        raise DomainValidationError(f"{field_name} must not be empty")
    return cleaned


def validate_sha256(value: str, field_name: str = "sha256") -> str:
    cleaned = value.strip().lower()
    if not _SHA256_RE.fullmatch(cleaned):
        raise DomainValidationError(
            f"{field_name} must be a 64-character lowercase hexadecimal SHA-256"
        )
    return cleaned


def stable_identifier(prefix: str, *parts: object, length: int = 20) -> str:
    """Create a deterministic, opaque identifier from canonical record parts."""

    if not re.fullmatch(r"[a-z][a-z0-9_]*", prefix):
        raise DomainValidationError(f"invalid identifier prefix: {prefix!r}")
    if not 12 <= length <= 64:
        raise DomainValidationError("identifier digest length must be between 12 and 64")
    canonical = "\x1f".join("" if part is None else str(part) for part in parts)
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:length]
    return f"{prefix}_{digest}"


def _jsonable(value: Any) -> Any:
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, (datetime, date)):
        return value.isoformat()
    if isinstance(value, Path):
        return str(value)
    if is_dataclass(value):
        return {key: _jsonable(item) for key, item in asdict(value).items()}
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        items = [_jsonable(item) for item in value]
        return sorted(
            items,
            key=lambda item: json.dumps(
                item,
                sort_keys=True,
                separators=(",", ":"),
            ),
        )
    if isinstance(value, (tuple, list)):
        return [_jsonable(item) for item in value]
    return value


class JsonRecordMixin:
    """Provide a stable JSON-compatible representation for frozen records."""

    def to_record(self) -> dict[str, Any]:
        if not is_dataclass(self):
            raise TypeError("JsonRecordMixin must be used with a dataclass")
        result = _jsonable(self)
        if not isinstance(result, dict):  # pragma: no cover - defensive invariant
            raise TypeError("record serialization did not produce a mapping")
        return result
