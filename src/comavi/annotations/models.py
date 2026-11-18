"""Validated annotation-provider records for COMAVI v8."""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from ..domain import AnnotationResult
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)


class AnnotationIssueSeverity(str, Enum):
    """Severity for one annotation-provider observation."""

    ERROR = "error"
    WARNING = "warning"
    INFO = "info"


@dataclass(frozen=True, slots=True)
class AnnotationIssue(JsonRecordMixin):
    """One machine-readable provider, input, or normalization observation."""

    severity: AnnotationIssueSeverity
    code: str
    message: str
    variant_id: str | None = None
    model: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(
            self.severity,
            AnnotationIssueSeverity,
            "severity",
        )
        code = require_nonempty(self.code, "code").lower()
        if not code[0].isalpha() or not all(
            character.islower() or character.isdigit() or character == "_"
            for character in code
        ):
            raise DomainValidationError(
                "annotation issue code must begin with a letter and contain "
                "lowercase letters, digits, or underscores"
            )
        message = require_nonempty(self.message, "message")
        variant_id = (
            require_nonempty(self.variant_id, "variant_id")
            if self.variant_id is not None
            else None
        )
        model = (
            require_nonempty(self.model, "model")
            if self.model is not None
            else None
        )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "variant_id", variant_id)
        object.__setattr__(self, "model", model)


@dataclass(frozen=True, slots=True)
class AnnotationBundle(JsonRecordMixin):
    """Canonical long-form output of one provider invocation."""

    provider: str
    provider_version: str
    dataset_revision: str
    input_manifest_sha256: str
    results: tuple[AnnotationResult, ...]
    issues: tuple[AnnotationIssue, ...] = ()
    metadata: tuple[tuple[str, str], ...] = ()
    bundle_id: str = field(init=False)

    def __post_init__(self) -> None:
        provider = require_nonempty(self.provider, "provider")
        provider_version = require_nonempty(
            self.provider_version,
            "provider_version",
        )
        dataset_revision = require_nonempty(
            self.dataset_revision,
            "dataset_revision",
        )
        manifest_sha = validate_sha256(
            self.input_manifest_sha256,
            "input_manifest_sha256",
        )
        results = tuple(self.results)
        issues = tuple(self.issues)
        metadata: list[tuple[str, str]] = []
        seen: set[str] = set()
        for key, value in self.metadata:
            cleaned_key = require_nonempty(key, "metadata key")
            if cleaned_key in seen:
                raise DomainValidationError(
                    f"duplicate annotation metadata key: {cleaned_key}"
                )
            seen.add(cleaned_key)
            metadata.append((cleaned_key, str(value).strip()))
        result_keys = [
            (
                item.variant_id,
                item.model,
                item.score_name,
                item.tissue,
                item.ontology_term,
                item.track,
            )
            for item in results
        ]
        if len(result_keys) != len(set(result_keys)):
            raise DomainValidationError(
                "annotation bundle contains duplicate result identities"
            )
        object.__setattr__(self, "provider", provider)
        object.__setattr__(self, "provider_version", provider_version)
        object.__setattr__(self, "dataset_revision", dataset_revision)
        object.__setattr__(self, "input_manifest_sha256", manifest_sha)
        object.__setattr__(self, "results", results)
        object.__setattr__(self, "issues", issues)
        object.__setattr__(self, "metadata", tuple(metadata))
        object.__setattr__(
            self,
            "bundle_id",
            stable_identifier(
                "ann",
                provider,
                provider_version,
                dataset_revision,
                manifest_sha,
                *(item.to_record() for item in results),
                *(item.to_record() for item in issues),
                *metadata,
            ),
        )

    @property
    def error_count(self) -> int:
        return sum(
            item.severity is AnnotationIssueSeverity.ERROR
            for item in self.issues
        )

    @property
    def warning_count(self) -> int:
        return sum(
            item.severity is AnnotationIssueSeverity.WARNING
            for item in self.issues
        )

    @property
    def info_count(self) -> int:
        return sum(
            item.severity is AnnotationIssueSeverity.INFO
            for item in self.issues
        )

    def summary(self) -> dict[str, object]:
        status_counts: dict[str, int] = {}
        for result in self.results:
            status_counts[result.status.value] = (
                status_counts.get(result.status.value, 0) + 1
            )
        return {
            "bundle_id": self.bundle_id,
            "provider": self.provider,
            "provider_version": self.provider_version,
            "dataset_revision": self.dataset_revision,
            "input_manifest_sha256": self.input_manifest_sha256,
            "result_count": len(self.results),
            "status_counts": dict(sorted(status_counts.items())),
            "error_count": self.error_count,
            "warning_count": self.warning_count,
            "info_count": self.info_count,
        }
