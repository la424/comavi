"""Biological-assembly realization records for COMAVI v8.

The records in this module describe *which transformed physical copies* are
present in a selected PDBx/mmCIF biological assembly.  They deliberately remain
independent of FoldX chain names and variant scoring.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from ..domain import PolymerType
from ..domain.common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
    validate_sha256,
)
from .models import StructureIssueSeverity

_ISSUE_CODE_RE = re.compile(r"^[a-z][a-z0-9_]*$")

Matrix3 = tuple[
    tuple[float, float, float],
    tuple[float, float, float],
    tuple[float, float, float],
]
Vector3 = tuple[float, float, float]


def _validate_matrix(value: Matrix3, field_name: str) -> Matrix3:
    if len(value) != 3 or any(len(row) != 3 for row in value):
        raise DomainValidationError(f"{field_name} must be a 3x3 matrix")
    matrix = tuple(tuple(float(item) for item in row) for row in value)
    if not all(math.isfinite(item) for row in matrix for item in row):
        raise DomainValidationError(f"{field_name} must contain finite values")
    return matrix  # type: ignore[return-value]


def _validate_vector(value: Vector3, field_name: str) -> Vector3:
    if len(value) != 3:
        raise DomainValidationError(f"{field_name} must contain three values")
    vector = tuple(float(item) for item in value)
    if not all(math.isfinite(item) for item in vector):
        raise DomainValidationError(f"{field_name} must contain finite values")
    return vector  # type: ignore[return-value]


@dataclass(frozen=True, slots=True)
class CartesianOperator(JsonRecordMixin):
    """One Cartesian rotation/translation operation from mmCIF."""

    operator_id: str
    matrix: Matrix3
    vector: Vector3
    operator_type: str | None = None
    name: str | None = None
    symmetry_operation: str | None = None
    transform_id: str = field(init=False)

    def __post_init__(self) -> None:
        operator_id = require_nonempty(self.operator_id, "operator_id")
        matrix = _validate_matrix(self.matrix, "matrix")
        vector = _validate_vector(self.vector, "vector")
        optional: dict[str, str | None] = {}
        for field_name in ("operator_type", "name", "symmetry_operation"):
            value = getattr(self, field_name)
            optional[field_name] = value.strip() if value and value.strip() else None
        object.__setattr__(self, "operator_id", operator_id)
        object.__setattr__(self, "matrix", matrix)
        object.__setattr__(self, "vector", vector)
        for field_name, value in optional.items():
            object.__setattr__(self, field_name, value)
        object.__setattr__(
            self,
            "transform_id",
            stable_identifier(
                "op",
                operator_id,
                *(item for row in matrix for item in row),
                *vector,
            ),
        )

    @property
    def is_identity(self) -> bool:
        expected: Matrix3 = (
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
        )
        return all(
            math.isclose(self.matrix[i][j], expected[i][j], abs_tol=1e-9)
            for i in range(3)
            for j in range(3)
        ) and all(math.isclose(item, 0.0, abs_tol=1e-9) for item in self.vector)

    def apply(self, xyz: Vector3) -> Vector3:
        x, y, z = xyz
        result = tuple(
            self.matrix[row][0] * x
            + self.matrix[row][1] * y
            + self.matrix[row][2] * z
            + self.vector[row]
            for row in range(3)
        )
        return result  # type: ignore[return-value]


@dataclass(frozen=True, slots=True)
class AssemblyComponentInstance(JsonRecordMixin):
    """One physical copy generated for a selected biological assembly."""

    structure_id: str
    assembly_id: str
    source_component_id: str
    source_asym_id: str
    source_entity_id: str | None
    source_author_chain_id: str | None
    polymer_type: PolymerType
    label: str
    copy_index: int
    operator_ids: tuple[str, ...]
    composite_matrix: Matrix3
    composite_vector: Vector3
    assembly_component_id: str = field(init=False)

    def __post_init__(self) -> None:
        structure_id = require_nonempty(self.structure_id, "structure_id")
        assembly_id = require_nonempty(self.assembly_id, "assembly_id")
        source_component_id = require_nonempty(
            self.source_component_id, "source_component_id"
        )
        source_asym_id = require_nonempty(self.source_asym_id, "source_asym_id")
        polymer_type = coerce_enum(self.polymer_type, PolymerType, "polymer_type")
        label = require_nonempty(self.label, "label")
        if self.copy_index <= 0:
            raise DomainValidationError("copy_index must be positive")
        operator_ids = tuple(
            require_nonempty(item, "operator_id") for item in self.operator_ids
        )
        if not operator_ids:
            raise DomainValidationError("assembly component requires operator_ids")
        matrix = _validate_matrix(self.composite_matrix, "composite_matrix")
        vector = _validate_vector(self.composite_vector, "composite_vector")
        entity_id = (
            require_nonempty(self.source_entity_id, "source_entity_id")
            if self.source_entity_id is not None
            else None
        )
        author_chain = (
            require_nonempty(self.source_author_chain_id, "source_author_chain_id")
            if self.source_author_chain_id is not None
            else None
        )
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "assembly_id", assembly_id)
        object.__setattr__(self, "source_component_id", source_component_id)
        object.__setattr__(self, "source_asym_id", source_asym_id)
        object.__setattr__(self, "source_entity_id", entity_id)
        object.__setattr__(self, "source_author_chain_id", author_chain)
        object.__setattr__(self, "polymer_type", polymer_type)
        object.__setattr__(self, "label", label)
        object.__setattr__(self, "operator_ids", operator_ids)
        object.__setattr__(self, "composite_matrix", matrix)
        object.__setattr__(self, "composite_vector", vector)
        object.__setattr__(
            self,
            "assembly_component_id",
            stable_identifier(
                "acmp",
                structure_id,
                assembly_id,
                source_component_id,
                source_asym_id,
                self.copy_index,
                *operator_ids,
                *(item for row in matrix for item in row),
                *vector,
            ),
        )

    @property
    def is_identity_transform(self) -> bool:
        expected: Matrix3 = (
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
        )
        return all(
            math.isclose(self.composite_matrix[i][j], expected[i][j], abs_tol=1e-9)
            for i in range(3)
            for j in range(3)
        ) and all(
            math.isclose(item, 0.0, abs_tol=1e-9)
            for item in self.composite_vector
        )

    def transform(self, xyz: Vector3) -> Vector3:
        x, y, z = xyz
        result = tuple(
            self.composite_matrix[row][0] * x
            + self.composite_matrix[row][1] * y
            + self.composite_matrix[row][2] * z
            + self.composite_vector[row]
            for row in range(3)
        )
        return result  # type: ignore[return-value]


@dataclass(frozen=True, slots=True)
class AssemblyRealizationIssue(JsonRecordMixin):
    """One machine-readable biological-assembly realization observation."""

    severity: StructureIssueSeverity
    code: str
    message: str
    source_asym_id: str | None = None
    operator_expression: str | None = None

    def __post_init__(self) -> None:
        severity = coerce_enum(self.severity, StructureIssueSeverity, "severity")
        code = require_nonempty(self.code, "code").lower()
        if not _ISSUE_CODE_RE.fullmatch(code):
            raise DomainValidationError(
                "assembly issue code must begin with a lowercase letter and contain "
                "only lowercase letters, digits, and underscores"
            )
        message = require_nonempty(self.message, "message")
        source_asym_id = (
            require_nonempty(self.source_asym_id, "source_asym_id")
            if self.source_asym_id is not None
            else None
        )
        expression = (
            require_nonempty(self.operator_expression, "operator_expression")
            if self.operator_expression is not None
            else None
        )
        object.__setattr__(self, "severity", severity)
        object.__setattr__(self, "code", code)
        object.__setattr__(self, "message", message)
        object.__setattr__(self, "source_asym_id", source_asym_id)
        object.__setattr__(self, "operator_expression", expression)


@dataclass(frozen=True, slots=True)
class AssemblyRealizationBundle(JsonRecordMixin):
    """Reviewable realization of one selected biological assembly."""

    source_name: str
    source_sha256: str
    source_inspection_manifest_sha256: str
    structure_id: str
    assembly_id: str
    model_number: int
    operators: tuple[CartesianOperator, ...]
    components: tuple[AssemblyComponentInstance, ...]
    issues: tuple[AssemblyRealizationIssue, ...]
    parser_name: str
    parser_version: str

    def __post_init__(self) -> None:
        source_name = require_nonempty(self.source_name, "source_name")
        source_sha = validate_sha256(self.source_sha256, "source_sha256")
        inspection_sha = validate_sha256(
            self.source_inspection_manifest_sha256,
            "source_inspection_manifest_sha256",
        )
        structure_id = require_nonempty(self.structure_id, "structure_id")
        assembly_id = require_nonempty(self.assembly_id, "assembly_id")
        if self.model_number <= 0:
            raise DomainValidationError("model_number must be positive")
        operator_ids = [item.operator_id for item in self.operators]
        if len(operator_ids) != len(set(operator_ids)):
            raise DomainValidationError("operator IDs must be unique")
        available = set(operator_ids)
        component_ids = [item.assembly_component_id for item in self.components]
        if len(component_ids) != len(set(component_ids)):
            raise DomainValidationError("assembly component IDs must be unique")
        for component in self.components:
            if component.structure_id != structure_id:
                raise DomainValidationError(
                    "assembly component structure_id differs from bundle"
                )
            if component.assembly_id != assembly_id:
                raise DomainValidationError(
                    "assembly component assembly_id differs from bundle"
                )
            missing = set(component.operator_ids) - available
            if missing:
                raise DomainValidationError(
                    "assembly component refers to absent operator IDs: "
                    + ", ".join(sorted(missing))
                )
        object.__setattr__(self, "source_name", source_name)
        object.__setattr__(self, "source_sha256", source_sha)
        object.__setattr__(
            self, "source_inspection_manifest_sha256", inspection_sha
        )
        object.__setattr__(self, "structure_id", structure_id)
        object.__setattr__(self, "assembly_id", assembly_id)
        object.__setattr__(
            self, "parser_name", require_nonempty(self.parser_name, "parser_name")
        )
        object.__setattr__(
            self,
            "parser_version",
            require_nonempty(self.parser_version, "parser_version"),
        )

    @property
    def has_errors(self) -> bool:
        return any(
            item.severity is StructureIssueSeverity.ERROR for item in self.issues
        )

    def summary(self) -> dict[str, object]:
        counts = {item.value: 0 for item in StructureIssueSeverity}
        for issue in self.issues:
            counts[issue.severity.value] += 1
        polymer_counts = {item.value: 0 for item in PolymerType}
        for component in self.components:
            polymer_counts[component.polymer_type.value] += 1
        status = (
            "blocked"
            if counts[StructureIssueSeverity.ERROR.value]
            else (
                "review_required"
                if counts[StructureIssueSeverity.WARNING.value]
                else "complete"
            )
        )
        return {
            "realization_status": status,
            "source_name": self.source_name,
            "source_sha256": self.source_sha256,
            "structure_id": self.structure_id,
            "assembly_id": self.assembly_id,
            "model_number": self.model_number,
            "operator_count": len(self.operators),
            "assembly_component_count": len(self.components),
            "transformed_component_count": sum(
                not item.is_identity_transform for item in self.components
            ),
            "polymer_component_counts": polymer_counts,
            "error_count": counts[StructureIssueSeverity.ERROR.value],
            "warning_count": counts[StructureIssueSeverity.WARNING.value],
            "info_count": counts[StructureIssueSeverity.INFO.value],
        }
