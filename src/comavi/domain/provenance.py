"""Paper-grade execution and file provenance records."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta

from .common import (
    DomainValidationError,
    JsonRecordMixin,
    require_nonempty,
    validate_sha256,
)
from ..version import (
    ENGINE_VERSION,
    FROZEN_V7_COMMIT_PREFIX,
    FROZEN_V7_RELEASE,
    PROTEIN_DNA_SPECIFICATION,
    SCHEMA_VERSION,
    STRUCTURAL_SCORE_SPECIFICATION,
)


@dataclass(frozen=True, slots=True)
class BinaryProvenance(JsonRecordMixin):
    """Identity of a locally supplied executable without retaining sensitive paths."""

    binary_name: str
    sha256: str
    size_bytes: int
    reported_version: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(
            self, "binary_name", require_nonempty(self.binary_name, "binary_name")
        )
        object.__setattr__(self, "sha256", validate_sha256(self.sha256))
        if self.size_bytes <= 0:
            raise DomainValidationError("size_bytes must be positive")
        if self.reported_version is not None:
            version = self.reported_version.strip()
            object.__setattr__(self, "reported_version", version or None)


@dataclass(frozen=True, slots=True)
class FileProvenance(JsonRecordMixin):
    """Hash and role for a run input or generated derivative."""

    role: str
    relative_path: str
    sha256: str
    size_bytes: int

    def __post_init__(self) -> None:
        object.__setattr__(self, "role", require_nonempty(self.role, "role"))
        path = require_nonempty(self.relative_path, "relative_path")
        if "\\" in path or path.startswith("/") or ".." in path.split("/"):
            raise DomainValidationError(
                "relative_path must be repository/run-relative and must not contain '..'"
            )
        object.__setattr__(self, "relative_path", path)
        object.__setattr__(self, "sha256", validate_sha256(self.sha256))
        if self.size_bytes < 0:
            raise DomainValidationError("size_bytes must not be negative")


@dataclass(frozen=True, slots=True)
class RunProvenance(JsonRecordMixin):
    """Top-level provenance carried by every v8 result bundle."""

    run_id: str
    started_at_utc: datetime
    repository_commit: str
    input_files: tuple[FileProvenance, ...]
    foldx: BinaryProvenance | None = None
    engine_version: str = ENGINE_VERSION
    schema_version: int = SCHEMA_VERSION
    structural_score_specification: str = STRUCTURAL_SCORE_SPECIFICATION
    protein_dna_specification: str = PROTEIN_DNA_SPECIFICATION
    frozen_v7_release: str = FROZEN_V7_RELEASE
    frozen_v7_commit_prefix: str = FROZEN_V7_COMMIT_PREFIX

    def __post_init__(self) -> None:
        object.__setattr__(self, "run_id", require_nonempty(self.run_id, "run_id"))
        commit = require_nonempty(self.repository_commit, "repository_commit").lower()
        if not all(character in "0123456789abcdef" for character in commit):
            raise DomainValidationError(
                "repository_commit must contain only hexadecimal characters"
            )
        if len(commit) < 7:
            raise DomainValidationError(
                "repository_commit must contain at least seven hexadecimal characters"
            )
        if self.started_at_utc.tzinfo is None:
            raise DomainValidationError("started_at_utc must be timezone-aware")
        if self.started_at_utc.utcoffset() is None:
            raise DomainValidationError("started_at_utc must include a UTC offset")
        if self.started_at_utc.utcoffset() != timedelta(0):
            raise DomainValidationError("started_at_utc must be expressed in UTC")
        object.__setattr__(self, "repository_commit", commit)
