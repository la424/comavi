"""Strict, auditable parsers for FoldX 5 text outputs."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

from .errors import FoldXExecutionError

_PDB_TOKEN_RE = re.compile(r"(?:^|[\s,;])([^\s,;]+\.pdb)(?=$|[\s,;])", re.I)


@dataclass(frozen=True, slots=True)
class ParsedEnergyTable:
    """Numerical values extracted from one named FoldX energy column."""

    values: tuple[float, ...]
    column_name: str
    row_labels: tuple[str, ...]
    legacy_fallback_used: bool = False


def parse_buildmodel_dif(
    path: str | Path,
    *,
    expected_runs: int,
) -> ParsedEnergyTable:
    """Parse replicate BuildModel differences from ``Dif_*_BM.fxout``."""

    table = _parse_energy_table(
        Path(path),
        column_candidates=("totalenergy",),
        headerless_value_index=None,
    )
    if len(table.values) != expected_runs:
        raise FoldXExecutionError(
            f"BuildModel difference file contains {len(table.values)} data rows; "
            f"expected exactly {expected_runs}: {Path(path).name}"
        )
    return table


def parse_stability_energy(path: str | Path) -> ParsedEnergyTable:
    """Parse one Stability total energy value."""

    table = _parse_energy_table(
        Path(path),
        column_candidates=("totalenergy", "stability"),
        headerless_value_index=1,
    )
    if len(table.values) != 1:
        raise FoldXExecutionError(
            f"Stability output must contain exactly one data row: {Path(path).name}"
        )
    return table


def parse_interaction_energy(path: str | Path) -> ParsedEnergyTable:
    """Parse one AnalyseComplex interaction energy value."""

    table = _parse_energy_table(
        Path(path),
        column_candidates=("interactionenergy", "interaction"),
        headerless_value_index=5,
    )
    if len(table.values) != 1:
        raise FoldXExecutionError(
            "AnalyseComplex interaction output must contain exactly one data row: "
            + Path(path).name
        )
    return table


def parse_buildmodel_pdb_list(
    path: str | Path,
    *,
    expected_runs: int,
) -> tuple[str, ...]:
    """Extract mutant PDB basenames from ``PdbList_*_BM.fxout``."""

    source = Path(path)
    try:
        lines = source.read_text(encoding="utf-8", errors="strict").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXExecutionError(
            f"could not read FoldX PDB list: {source}"
        ) from exc
    mutants: list[str] = []
    for raw in lines:
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        tokens = [match.group(1) for match in _PDB_TOKEN_RE.finditer(" " + line)]
        if not tokens:
            continue
        candidates = [
            Path(item).name
            for item in tokens
            if not Path(item).name.upper().startswith("WT_")
        ]
        if not candidates:
            continue
        candidate = candidates[0]
        if candidate not in mutants:
            mutants.append(candidate)
    if len(mutants) != expected_runs:
        raise FoldXExecutionError(
            f"PdbList contains {len(mutants)} mutant PDB names; expected "
            f"exactly {expected_runs}: {source.name}"
        )
    return tuple(mutants)


def _parse_energy_table(
    path: Path,
    *,
    column_candidates: tuple[str, ...],
    headerless_value_index: int | None,
) -> ParsedEnergyTable:
    try:
        lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXExecutionError(f"could not read FoldX output: {path}") from exc
    records = [
        _split_line(line)
        for line in lines
        if line.strip() and not line.lstrip().startswith("#")
    ]
    records = [record for record in records if record]
    if not records:
        raise FoldXExecutionError(f"FoldX output has no data: {path.name}")

    header_index = None
    value_index = None
    normalized_candidates = set(column_candidates)
    for index, record in enumerate(records):
        normalized = [_normalize_column(item) for item in record]
        for candidate in normalized_candidates:
            if candidate in normalized:
                header_index = index
                value_index = normalized.index(candidate)
                break
        if header_index is not None:
            break

    legacy = False
    if header_index is None or value_index is None:
        if headerless_value_index is None:
            raise FoldXExecutionError(
                "FoldX output has no recognized energy header; expected one of "
                f"{sorted(normalized_candidates)}: {path.name}"
            )
        required_columns = headerless_value_index + 1
        if len(records) != 1 or len(records[0]) < required_columns:
            raise FoldXExecutionError(
                "headerless FoldX output must contain one row with at least "
                f"{required_columns} columns: {path.name}"
            )
        values = (_parse_finite(records[0][headerless_value_index], path),)
        label = records[0][0]
        return ParsedEnergyTable(
            values=values,
            column_name=f"legacy_column_{headerless_value_index + 1}",
            row_labels=(label,),
            legacy_fallback_used=True,
        )

    header = records[header_index]
    data = records[header_index + 1 :]
    values: list[float] = []
    labels: list[str] = []
    for row in data:
        if len(row) <= value_index:
            continue
        try:
            value = _parse_finite(row[value_index], path)
        except FoldXExecutionError:
            continue
        values.append(value)
        labels.append(row[0] if row else "")
    if not values:
        raise FoldXExecutionError(
            f"FoldX output contains a recognized header but no numeric rows: {path.name}"
        )
    return ParsedEnergyTable(
        values=tuple(values),
        column_name=header[value_index],
        row_labels=tuple(labels),
        legacy_fallback_used=legacy,
    )


def _split_line(line: str) -> list[str]:
    stripped = line.strip()
    if not stripped:
        return []
    if "\t" in stripped:
        return [item.strip() for item in stripped.split("\t")]
    return stripped.split()


def _normalize_column(value: str) -> str:
    return "".join(character.lower() for character in value if character.isalnum())


def _parse_finite(value: str, path: Path) -> float:
    try:
        parsed = float(value)
    except ValueError as exc:
        raise FoldXExecutionError(
            f"non-numeric FoldX energy value {value!r} in {path.name}"
        ) from exc
    if not math.isfinite(parsed):
        raise FoldXExecutionError(
            f"non-finite FoldX energy value {value!r} in {path.name}"
        )
    return parsed
