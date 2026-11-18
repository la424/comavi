"""Deterministic realization of PDBx/mmCIF biological assemblies."""

from __future__ import annotations

import gzip
import hashlib
import itertools
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, TextIO

import Bio
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from .assembly_models import (
    AssemblyComponentInstance,
    AssemblyRealizationBundle,
    AssemblyRealizationIssue,
    CartesianOperator,
    Matrix3,
    Vector3,
)
from .bundle_io import inspection_manifest_sha256, load_structure_inspection
from .errors import StructureInspectionError
from .models import StructureIssueSeverity

_OPERATOR_ID_RE = re.compile(r"^[A-Za-z0-9_.:+/]+$")
_NUMERIC_RANGE_RE = re.compile(r"^(\d+)-(\d+)$")
_PARENTHESES_RE = re.compile(r"\(([^()]*)\)")


def realize_biological_assembly(
    source_mmcif: str | Path,
    inspection_directory: str | Path,
    *,
    maximum_instances: int = 4096,
) -> AssemblyRealizationBundle:
    """Realize physical component copies for the selected biological assembly.

    Coordinate transformation is deferred until an explicit analysis view is
    prepared.  This stage nevertheless resolves every operator expression,
    composes its matrices, and gives each generated physical copy a stable ID.
    """

    if maximum_instances <= 0:
        raise StructureInspectionError("maximum_instances must be positive")
    source_path = Path(source_mmcif)
    if not source_path.is_file() or source_path.is_symlink():
        raise StructureInspectionError(
            f"source mmCIF is not a regular file: {source_path}"
        )
    inspection_root = Path(inspection_directory)
    inspection = load_structure_inspection(inspection_root)
    source_sha = _sha256_file(source_path)
    if source_sha != inspection.source_sha256:
        raise StructureInspectionError(
            "source mmCIF SHA-256 differs from the verified inspection bundle"
        )
    assembly_id = inspection.selected_assembly_id
    if assembly_id is None:
        raise StructureInspectionError(
            "biological assembly realization requires an explicitly selected assembly"
        )
    assembly = next(
        (item for item in inspection.assemblies if item.assembly_id == assembly_id),
        None,
    )
    if assembly is None:
        raise StructureInspectionError(
            f"selected assembly {assembly_id!r} is absent from inspection bundle"
        )
    if not assembly.generators:
        raise StructureInspectionError(
            f"selected assembly {assembly_id!r} has no generation instructions"
        )

    raw = _read_mmcif(source_path)
    operators = _parse_operators(raw)
    operators_by_id = {item.operator_id: item for item in operators}
    components_by_asym = {
        item.component.source_asym_id: item for item in inspection.components
    }
    issues: list[AssemblyRealizationIssue] = []

    for issue in inspection.issues:
        if issue.severity is not StructureIssueSeverity.ERROR:
            continue
        if issue.code == "assembly_coordinate_expansion_required":
            issues.append(
                AssemblyRealizationIssue(
                    severity=StructureIssueSeverity.INFO,
                    code="source_expansion_requirement_resolved",
                    message=(
                        "the source inspection required coordinate expansion; this "
                        "assembly-realization stage resolves that requirement"
                    ),
                )
            )
            continue
        issues.append(
            AssemblyRealizationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="source_inspection_error",
                message=f"source inspection error {issue.code}: {issue.message}",
                source_asym_id=issue.source_asym_id,
            )
        )

    realized: list[AssemblyComponentInstance] = []
    seen_instances: set[tuple[str, tuple[str, ...]]] = set()
    copy_counts: dict[str, int] = defaultdict(int)

    for generator in assembly.generators:
        try:
            sequences = parse_operator_expression(
                generator.operator_expression,
                available_operator_ids=frozenset(operators_by_id),
                maximum_combinations=maximum_instances,
            )
        except ValueError as exc:
            issues.append(
                AssemblyRealizationIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="invalid_operator_expression",
                    message=str(exc),
                    operator_expression=generator.operator_expression,
                )
            )
            continue
        for asym_id in generator.asym_ids:
            inspected = components_by_asym.get(asym_id)
            if inspected is None:
                issues.append(
                    AssemblyRealizationIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="assembly_unknown_source_asym",
                        message=(
                            f"assembly generator references label asym {asym_id!r}, "
                            "which is absent from the verified inspection bundle"
                        ),
                        source_asym_id=asym_id,
                        operator_expression=generator.operator_expression,
                    )
                )
                continue
            for operator_ids in sequences:
                key = (asym_id, operator_ids)
                if key in seen_instances:
                    issues.append(
                        AssemblyRealizationIssue(
                            severity=StructureIssueSeverity.WARNING,
                            code="duplicate_assembly_instance",
                            message=(
                                f"label asym {asym_id} with operator sequence "
                                f"{','.join(operator_ids)} was declared more than once; "
                                "the duplicate was removed"
                            ),
                            source_asym_id=asym_id,
                            operator_expression=generator.operator_expression,
                        )
                    )
                    continue
                seen_instances.add(key)
                copy_counts[asym_id] += 1
                matrix, vector = compose_operators(
                    tuple(operators_by_id[item] for item in operator_ids)
                )
                component = inspected.component
                label = component.label
                if len(sequences) > 1 or copy_counts[asym_id] > 1:
                    label = f"{label}@{'.'.join(operator_ids)}"
                realized.append(
                    AssemblyComponentInstance(
                        structure_id=inspection.structure_source.structure_id,
                        assembly_id=assembly_id,
                        source_component_id=component.component_id,
                        source_asym_id=component.source_asym_id,
                        source_entity_id=component.entity_id,
                        source_author_chain_id=component.author_chain_id,
                        polymer_type=component.polymer_type,
                        label=label,
                        copy_index=copy_counts[asym_id],
                        operator_ids=operator_ids,
                        composite_matrix=matrix,
                        composite_vector=vector,
                    )
                )
                if len(realized) > maximum_instances:
                    raise StructureInspectionError(
                        "selected biological assembly exceeds maximum_instances="
                        f"{maximum_instances}; increase the explicit bound only after "
                        "reviewing the assembly definition"
                    )

    if not realized:
        issues.append(
            AssemblyRealizationIssue(
                severity=StructureIssueSeverity.ERROR,
                code="assembly_realized_no_components",
                message="no physical component instances could be realized",
            )
        )

    if assembly.oligomeric_count is not None:
        polymer_count = sum(
            item.polymer_type.value != "nonpolymer" for item in realized
        )
        if polymer_count != assembly.oligomeric_count:
            issues.append(
                AssemblyRealizationIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="oligomeric_count_disagreement",
                    message=(
                        f"assembly metadata reports oligomeric_count="
                        f"{assembly.oligomeric_count}, while realization contains "
                        f"{polymer_count} polymer component instance(s); metadata "
                        "conventions differ across entries, so review is required"
                    ),
                )
            )

    return AssemblyRealizationBundle(
        source_name=source_path.name,
        source_sha256=source_sha,
        source_inspection_manifest_sha256=inspection_manifest_sha256(
            inspection_root
        ),
        structure_id=inspection.structure_source.structure_id,
        assembly_id=assembly_id,
        model_number=inspection.selected_model_number,
        operators=tuple(operators),
        components=tuple(realized),
        issues=tuple(issues),
        parser_name="Bio.PDB.MMCIF2Dict",
        parser_version=Bio.__version__,
    )


def parse_operator_expression(
    expression: str,
    *,
    available_operator_ids: frozenset[str] | None = None,
    maximum_combinations: int = 4096,
) -> tuple[tuple[str, ...], ...]:
    """Expand an mmCIF operation expression into application-order sequences.

    PDBx defines a Cartesian product of parenthetical groups and specifies that
    operations are applied from right to left.  Returned tuples therefore list
    the operation applied first at index zero.
    """

    if maximum_combinations <= 0:
        raise ValueError("maximum_combinations must be positive")
    cleaned = "".join(str(expression).split())
    if not cleaned:
        raise ValueError("operator expression must not be blank")
    if "(" in cleaned or ")" in cleaned:
        matches = list(_PARENTHESES_RE.finditer(cleaned))
        if not matches or "".join(match.group(0) for match in matches) != cleaned:
            raise ValueError(f"unsupported operator expression syntax: {expression!r}")
        group_texts = [match.group(1) for match in matches]
    else:
        group_texts = [cleaned]
    groups = tuple(_expand_operator_group(item) for item in group_texts)
    combination_count = math.prod(len(item) for item in groups)
    if combination_count > maximum_combinations:
        raise ValueError(
            f"operator expression expands to {combination_count} combinations, "
            f"exceeding the explicit maximum of {maximum_combinations}"
        )
    sequences: list[tuple[str, ...]] = []
    seen: set[tuple[str, ...]] = set()
    for expression_order in itertools.product(*groups):
        application_order = tuple(reversed(expression_order))
        if available_operator_ids is not None:
            missing = set(application_order) - available_operator_ids
            if missing:
                raise ValueError(
                    "operator expression refers to undefined operations: "
                    + ", ".join(sorted(missing))
                )
        if application_order not in seen:
            seen.add(application_order)
            sequences.append(application_order)
    return tuple(sequences)


def compose_operators(
    operators_in_application_order: tuple[CartesianOperator, ...],
) -> tuple[Matrix3, Vector3]:
    """Compose operations that are applied to coordinates in tuple order."""

    if not operators_in_application_order:
        raise ValueError("at least one Cartesian operator is required")
    matrix: Matrix3 = (
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
    )
    vector: Vector3 = (0.0, 0.0, 0.0)
    for operator in operators_in_application_order:
        matrix, vector = _compose_after(
            operator.matrix,
            operator.vector,
            matrix,
            vector,
        )
    return matrix, vector


def _compose_after(
    after_matrix: Matrix3,
    after_vector: Vector3,
    before_matrix: Matrix3,
    before_vector: Vector3,
) -> tuple[Matrix3, Vector3]:
    matrix = tuple(
        tuple(
            sum(after_matrix[i][k] * before_matrix[k][j] for k in range(3))
            for j in range(3)
        )
        for i in range(3)
    )
    vector = tuple(
        sum(after_matrix[i][k] * before_vector[k] for k in range(3))
        + after_vector[i]
        for i in range(3)
    )
    return matrix, vector  # type: ignore[return-value]


def _expand_operator_group(group: str) -> tuple[str, ...]:
    if not group:
        raise ValueError("operator-expression group must not be empty")
    values: list[str] = []
    for token in group.split(","):
        if not token:
            raise ValueError("operator-expression group contains an empty item")
        range_match = _NUMERIC_RANGE_RE.fullmatch(token)
        if range_match:
            start = int(range_match.group(1))
            end = int(range_match.group(2))
            if start > end:
                raise ValueError(
                    f"descending operator ranges are not supported: {token!r}"
                )
            values.extend(str(item) for item in range(start, end + 1))
            continue
        if not _OPERATOR_ID_RE.fullmatch(token):
            raise ValueError(f"invalid operator identifier: {token!r}")
        values.append(token)
    deduplicated = tuple(dict.fromkeys(values))
    if not deduplicated:
        raise ValueError("operator-expression group produced no operations")
    return deduplicated


def _parse_operators(raw: dict[str, Any]) -> tuple[CartesianOperator, ...]:
    ids = _values(raw, "_pdbx_struct_oper_list.id")
    if not ids:
        raise StructureInspectionError(
            "mmCIF has no `_pdbx_struct_oper_list` operations"
        )
    length = len(ids)
    types = _column(raw, "_pdbx_struct_oper_list.type", length)
    names = _column(raw, "_pdbx_struct_oper_list.name", length)
    symops = _column(raw, "_pdbx_struct_oper_list.symmetry_operation", length)
    matrix_columns = {
        (i, j): _column(
            raw,
            f"_pdbx_struct_oper_list.matrix[{i}][{j}]",
            length,
        )
        for i in range(1, 4)
        for j in range(1, 4)
    }
    vector_columns = {
        i: _column(raw, f"_pdbx_struct_oper_list.vector[{i}]", length)
        for i in range(1, 4)
    }
    operators: list[CartesianOperator] = []
    for index, operator_id_raw in enumerate(ids):
        operator_id = _clean(operator_id_raw)
        if operator_id is None:
            raise StructureInspectionError("operator list contains a blank ID")
        try:
            matrix: Matrix3 = tuple(
                tuple(
                    _required_float(matrix_columns[(i, j)][index])
                    for j in range(1, 4)
                )
                for i in range(1, 4)
            )  # type: ignore[assignment]
            vector: Vector3 = tuple(
                _required_float(vector_columns[i][index]) for i in range(1, 4)
            )  # type: ignore[assignment]
        except ValueError as exc:
            raise StructureInspectionError(
                f"operator {operator_id!r} has incomplete or invalid matrix data"
            ) from exc
        operators.append(
            CartesianOperator(
                operator_id=operator_id,
                matrix=matrix,
                vector=vector,
                operator_type=types[index],
                name=names[index],
                symmetry_operation=symops[index],
            )
        )
    if len({item.operator_id for item in operators}) != len(operators):
        raise StructureInspectionError("operator list contains duplicate IDs")
    return tuple(operators)


def _read_mmcif(path: Path) -> dict[str, Any]:
    try:
        with _open_text(path) as handle:
            return dict(MMCIF2Dict(handle))
    except (OSError, ValueError, IndexError) as exc:
        raise StructureInspectionError(
            f"could not parse mmCIF source {path.name}: {exc}"
        ) from exc


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _values(raw: dict[str, Any], key: str) -> list[str]:
    value = raw.get(key)
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def _column(
    raw: dict[str, Any], key: str, length: int
) -> list[str | None]:
    values = [_clean(item) for item in _values(raw, key)]
    if not values:
        return [None] * length
    if len(values) == 1 and length > 1:
        return values * length
    if len(values) != length:
        raise StructureInspectionError(
            f"mmCIF column {key} has {len(values)} rows; expected {length}"
        )
    return values


def _clean(value: object | None) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return None if text in {"", ".", "?"} else text


def _required_float(value: str | None) -> float:
    if value is None:
        raise ValueError("missing floating-point value")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("non-finite floating-point value")
    return number
