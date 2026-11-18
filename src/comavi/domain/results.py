"""Long-form structural and annotation result records."""

from __future__ import annotations

import math
from dataclasses import dataclass

from .common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
)
from .enums import (
    AnalysisAxis,
    AnnotationStatus,
    EvaluationStatus,
    QualityStatus,
)


def _finite_or_none(value: float | None, field_name: str) -> float | None:
    if value is not None and not math.isfinite(value):
        raise DomainValidationError(f"{field_name} must be finite when supplied")
    return value


@dataclass(frozen=True, slots=True)
class StructuralAxisResult(JsonRecordMixin):
    """One structural result for one variant, view, component, and axis."""

    variant_id: str
    system_id: str
    view_id: str
    component_id: str
    axis: AnalysisAxis
    metric_name: str
    status: EvaluationStatus
    quality_status: QualityStatus
    value: float | None = None
    units: str | None = None
    failure_reason: str | None = None
    partner_group_id: str | None = None
    replicate_count: int | None = None
    dispersion: float | None = None

    def __post_init__(self) -> None:
        for field_name in (
            "variant_id",
            "system_id",
            "view_id",
            "component_id",
            "metric_name",
        ):
            object.__setattr__(
                self,
                field_name,
                require_nonempty(getattr(self, field_name), field_name),
            )
        axis = coerce_enum(self.axis, AnalysisAxis, "axis")
        status = coerce_enum(self.status, EvaluationStatus, "status")
        quality_status = coerce_enum(
            self.quality_status, QualityStatus, "quality_status"
        )
        value = _finite_or_none(self.value, "value")
        dispersion = _finite_or_none(self.dispersion, "dispersion")
        if dispersion is not None and dispersion < 0:
            raise DomainValidationError("dispersion must not be negative")
        if self.replicate_count is not None and self.replicate_count <= 0:
            raise DomainValidationError("replicate_count must be positive")
        units = self.units.strip() if self.units is not None else None
        failure_reason = (
            self.failure_reason.strip() if self.failure_reason is not None else None
        )
        partner_group = (
            self.partner_group_id.strip()
            if self.partner_group_id is not None
            else None
        )
        if status is EvaluationStatus.SUCCESS:
            if value is None:
                raise DomainValidationError("successful structural results require a value")
            if not units:
                raise DomainValidationError("successful structural results require units")
            if failure_reason:
                raise DomainValidationError(
                    "successful structural results must not include a failure_reason"
                )
        else:
            if value is not None:
                raise DomainValidationError(
                    "non-success structural results must not carry a numerical value"
                )
            if not failure_reason:
                raise DomainValidationError(
                    "non-success structural results require a failure_reason"
                )
        if (
            axis is AnalysisAxis.PROTEIN_PROTEIN_BINDING
            and not partner_group
        ):
            raise DomainValidationError(
                "protein-protein binding results require partner_group_id"
            )
        object.__setattr__(self, "axis", axis)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "quality_status", quality_status)
        object.__setattr__(self, "value", value)
        object.__setattr__(self, "dispersion", dispersion)
        object.__setattr__(self, "units", units)
        object.__setattr__(self, "failure_reason", failure_reason)
        object.__setattr__(self, "partner_group_id", partner_group)


@dataclass(frozen=True, slots=True)
class AnnotationResult(JsonRecordMixin):
    """One provider score or annotation in tidy long-form representation."""

    variant_id: str
    provider: str
    model: str
    score_name: str
    status: AnnotationStatus
    dataset_revision: str
    numeric_value: float | None = None
    text_value: str | None = None
    tissue: str | None = None
    ontology_term: str | None = None
    track: str | None = None
    failure_reason: str | None = None

    def __post_init__(self) -> None:
        for field_name in (
            "variant_id",
            "provider",
            "model",
            "score_name",
            "dataset_revision",
        ):
            object.__setattr__(
                self,
                field_name,
                require_nonempty(getattr(self, field_name), field_name),
            )
        status = coerce_enum(self.status, AnnotationStatus, "status")
        numeric = _finite_or_none(self.numeric_value, "numeric_value")
        text = self.text_value.strip() if self.text_value is not None else None
        failure_reason = (
            self.failure_reason.strip() if self.failure_reason is not None else None
        )
        if status is AnnotationStatus.SUCCESS:
            supplied = int(numeric is not None) + int(bool(text))
            if supplied != 1:
                raise DomainValidationError(
                    "successful annotation results require exactly one numeric or text value"
                )
            if failure_reason:
                raise DomainValidationError(
                    "successful annotation results must not include a failure_reason"
                )
        else:
            if numeric is not None or text:
                raise DomainValidationError(
                    "non-success annotation results must not carry a value"
                )
            if not failure_reason:
                raise DomainValidationError(
                    "non-success annotation results require a failure_reason"
                )
        for field_name in ("tissue", "ontology_term", "track"):
            value = getattr(self, field_name)
            if value is not None:
                value = value.strip() or None
                object.__setattr__(self, field_name, value)
        object.__setattr__(self, "status", status)
        object.__setattr__(self, "numeric_value", numeric)
        object.__setattr__(self, "text_value", text)
        object.__setattr__(self, "failure_reason", failure_reason)
