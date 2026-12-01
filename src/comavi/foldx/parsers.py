"""Strict, auditable parsers for FoldX 5 text outputs.

The parsers in this module intentionally validate relationships among FoldX
outputs rather than reading one scalar from whichever file happens to exist.
That distinction matters because BuildModel writes several mutually
cross-checkable artifacts and AnalyseComplex records the chain groups it
actually evaluated.
"""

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
    format_name: str = "named_header"


@dataclass(frozen=True, slots=True)
class BuildModelRawPair:
    """One mutant/reference pair from a BuildModel ``Raw_*`` table."""

    mutant_label: str
    wildtype_label: str
    mutant_total_energy: float
    wildtype_total_energy: float

    @property
    def difference(self) -> float:
        return self.mutant_total_energy - self.wildtype_total_energy


@dataclass(frozen=True, slots=True)
class ParsedBuildModelContract:
    """Cross-validated BuildModel difference, raw, and PDB-list outputs."""

    differences: tuple[float, ...]
    mutant_labels: tuple[str, ...]
    raw_pairs: tuple[BuildModelRawPair, ...]
    maximum_raw_difference_error: float


@dataclass(frozen=True, slots=True)
class ParsedInteractionRecord:
    """One named AnalyseComplex interaction row."""

    pdb_label: str
    group1: str
    group2: str
    interaction_energy: float
    column_name: str
    legacy_fallback_used: bool = False



def parse_buildmodel_dif(
    path: str | Path,
    *,
    expected_runs: int,
) -> ParsedEnergyTable:
    """Parse replicate BuildModel differences from ``Dif_*.fxout``."""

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



def parse_buildmodel_raw(path: str | Path) -> tuple[BuildModelRawPair, ...]:
    """Parse and pair mutant/WT total energies from ``Raw_*.fxout``.

    FoldX 5 names each reference row by prefixing the corresponding mutant PDB
    basename with ``WT_``.  Pairing is therefore based on exact labels rather
    than row order.
    """

    source = Path(path)
    table = _parse_energy_table(
        source,
        column_candidates=("totalenergy",),
        headerless_value_index=None,
    )
    labels = tuple(Path(label).name for label in table.row_labels)
    if len(set(labels)) != len(labels):
        raise FoldXExecutionError(
            f"BuildModel raw output contains duplicate PDB labels: {source.name}"
        )
    energy_by_label = dict(zip(labels, table.values, strict=True))
    mutant_labels = tuple(label for label in labels if not label.upper().startswith("WT_"))
    wt_labels = tuple(label for label in labels if label.upper().startswith("WT_"))
    if not mutant_labels or not wt_labels:
        raise FoldXExecutionError(
            f"BuildModel raw output must contain mutant and WT rows: {source.name}"
        )
    pairs: list[BuildModelRawPair] = []
    used_wildtypes: set[str] = set()
    for mutant_label in mutant_labels:
        wildtype_label = "WT_" + mutant_label
        if wildtype_label not in energy_by_label:
            raise FoldXExecutionError(
                "BuildModel raw output has no exact WT row for mutant "
                f"{mutant_label!r}: {source.name}"
            )
        used_wildtypes.add(wildtype_label)
        pairs.append(
            BuildModelRawPair(
                mutant_label=mutant_label,
                wildtype_label=wildtype_label,
                mutant_total_energy=energy_by_label[mutant_label],
                wildtype_total_energy=energy_by_label[wildtype_label],
            )
        )
    unused = sorted(set(wt_labels) - used_wildtypes)
    if unused:
        raise FoldXExecutionError(
            "BuildModel raw output contains unpaired WT rows: "
            + ", ".join(unused)
        )
    return tuple(pairs)



FOLDX_PRINTED_SIGNIFICANT_DIGITS = 6


def printed_rounding_bound(value: float, digits: int = FOLDX_PRINTED_SIGNIFICANT_DIGITS) -> float:
    """Half a unit in the last place of ``value`` printed to ``digits`` significant digits."""

    if not math.isfinite(value) or value == 0.0:
        return 0.0
    exponent = math.floor(math.log10(abs(value)))
    return 0.5 * 10.0 ** (exponent - digits + 1)


def parse_buildmodel_contract(
    dif_path: str | Path,
    raw_path: str | Path,
    pdb_list_path: str | Path,
    *,
    expected_runs: int,
    raw_difference_tolerance: float = 0.002,
) -> ParsedBuildModelContract:
    """Cross-check BuildModel's three canonical output surfaces.

    The ``Raw_*`` values are printed at lower precision than ``Dif_*`` in real
    FoldX 5.1 output, so the default tolerance is deliberately small but not
    zero.  A mismatch beyond this printing tolerance is treated as corruption
    or a parser/association error.
    """

    if not math.isfinite(raw_difference_tolerance) or raw_difference_tolerance < 0:
        raise FoldXExecutionError("raw_difference_tolerance must be finite and non-negative")
    dif = parse_buildmodel_dif(dif_path, expected_runs=expected_runs)
    raw_pairs = parse_buildmodel_raw(raw_path)
    pdb_list = parse_buildmodel_pdb_list(
        pdb_list_path,
        expected_runs=expected_runs,
    )
    dif_labels = tuple(Path(label).name for label in dif.row_labels)
    raw_labels = tuple(pair.mutant_label for pair in raw_pairs)
    if len(raw_pairs) != expected_runs:
        raise FoldXExecutionError(
            f"BuildModel raw output contains {len(raw_pairs)} mutant/WT pairs; "
            f"expected exactly {expected_runs}: {Path(raw_path).name}"
        )
    if dif_labels != raw_labels:
        raise FoldXExecutionError(
            "BuildModel Dif and Raw mutant labels disagree: "
            f"Dif={list(dif_labels)}, Raw={list(raw_labels)}"
        )
    if dif_labels != tuple(Path(item).name for item in pdb_list):
        raise FoldXExecutionError(
            "BuildModel Dif and PdbList mutant labels disagree: "
            f"Dif={list(dif_labels)}, PdbList={list(pdb_list)}"
        )
    errors = tuple(
        abs(difference - pair.difference)
        for difference, pair in zip(dif.values, raw_pairs, strict=True)
    )
    # FoldX 5.1 prints fxout energies with six significant digits, so a Raw
    # total of magnitude >= 1000 carries only two decimals and the Raw
    # mutant-minus-WT difference can legitimately be off by up to ~0.01.
    # Each pair is checked against the larger of the fixed tolerance and the
    # rounding bound implied by the printed precision of the three values.
    allowed = tuple(
        max(
            raw_difference_tolerance,
            printed_rounding_bound(pair.mutant_total_energy)
            + printed_rounding_bound(pair.wildtype_total_energy)
            + printed_rounding_bound(difference)
            + 1e-9,
        )
        for difference, pair in zip(dif.values, raw_pairs, strict=True)
    )
    maximum_error = max(errors, default=0.0)
    excess = [(error, bound) for error, bound in zip(errors, allowed) if error > bound]
    if excess:
        error, bound = max(excess)
        raise FoldXExecutionError(
            "BuildModel Dif values disagree with Raw mutant-minus-WT energies; "
            f"maximum absolute error={error:.6g}, "
            f"tolerance={bound:.6g} (fixed {raw_difference_tolerance:.6g} or "
            "six-significant-digit rounding bound, whichever is larger)"
        )
    return ParsedBuildModelContract(
        differences=dif.values,
        mutant_labels=dif_labels,
        raw_pairs=raw_pairs,
        maximum_raw_difference_error=maximum_error,
    )



def parse_stability_energy(path: str | Path) -> ParsedEnergyTable:
    """Parse one Stability total energy value.

    Real FoldX 5.1 can emit the documented 24-field energy decomposition as a
    single headerless row.  That is a recognized output contract, not a
    degraded parser fallback.  Shorter historical or mock rows remain
    supported as an explicit legacy fallback and retain a warning at the
    execution layer.
    """

    source = Path(path)
    records = _read_records(source)
    if len(records) == 1 and len(records[0]) == 24:
        row = records[0]
        label = row[0]
        if not label.lower().endswith(".pdb"):
            raise FoldXExecutionError(
                "FoldX 5 headerless Stability row must begin with a PDB name: "
                f"{source.name}"
            )
        numeric = tuple(_parse_finite(value, source) for value in row[1:])
        residue_count = numeric[-1]
        if residue_count <= 0 or not residue_count.is_integer():
            raise FoldXExecutionError(
                "FoldX 5 headerless Stability row has an invalid residue count: "
                f"{source.name}"
            )
        return ParsedEnergyTable(
            values=(numeric[0],),
            column_name="Total Energy",
            row_labels=(label,),
            legacy_fallback_used=False,
            format_name="foldx5_headerless_24_column",
        )

    table = _parse_energy_table(
        source,
        column_candidates=("totalenergy", "stability"),
        headerless_value_index=1,
    )
    if len(table.values) != 1:
        raise FoldXExecutionError(
            f"Stability output must contain exactly one data row: {source.name}"
        )
    return table



def parse_interaction_record(
    path: str | Path,
    *,
    expected_groups: tuple[str, str] | None = None,
) -> ParsedInteractionRecord:
    """Parse one AnalyseComplex row and optionally validate its chain groups."""

    source = Path(path)
    records = _read_records(source)
    header_index: int | None = None
    header: list[str] | None = None
    normalized: list[str] = []
    for index, record in enumerate(records):
        candidate = [_normalize_column(item) for item in record]
        if "interactionenergy" in candidate:
            header_index = index
            header = record
            normalized = candidate
            break
    if header_index is None or header is None:
        # Historical/headerless compatibility is intentionally explicit.
        if len(records) != 1 or len(records[0]) < 6:
            raise FoldXExecutionError(
                "AnalyseComplex output has no recognized Interaction Energy header: "
                + source.name
            )
        row = records[0]
        record = ParsedInteractionRecord(
            pdb_label=row[0],
            group1=row[1],
            group2=row[2],
            interaction_energy=_parse_finite(row[5], source),
            column_name="legacy_column_6",
            legacy_fallback_used=True,
        )
    else:
        data_rows: list[list[str]] = []
        value_index = normalized.index("interactionenergy")
        group1_index = normalized.index("group1") if "group1" in normalized else None
        group2_index = normalized.index("group2") if "group2" in normalized else None
        pdb_index = normalized.index("pdb") if "pdb" in normalized else 0
        if group1_index is None or group2_index is None:
            raise FoldXExecutionError(
                f"AnalyseComplex header lacks Group1/Group2 columns: {source.name}"
            )
        for row in records[header_index + 1 :]:
            required = max(value_index, group1_index, group2_index, pdb_index)
            if len(row) <= required:
                continue
            try:
                _parse_finite(row[value_index], source)
            except FoldXExecutionError:
                continue
            data_rows.append(row)
        if len(data_rows) != 1:
            raise FoldXExecutionError(
                "AnalyseComplex interaction output must contain exactly one data row: "
                + source.name
            )
        row = data_rows[0]
        record = ParsedInteractionRecord(
            pdb_label=row[pdb_index],
            group1=row[group1_index],
            group2=row[group2_index],
            interaction_energy=_parse_finite(row[value_index], source),
            column_name=header[value_index],
            legacy_fallback_used=False,
        )
    if expected_groups is not None:
        observed = (record.group1.strip(), record.group2.strip())
        expected = tuple(item.strip() for item in expected_groups)
        if observed != expected:
            raise FoldXExecutionError(
                "AnalyseComplex output groups disagree with the requested pair; "
                f"expected={expected}, observed={observed}: {source.name}"
            )
    return record



def parse_interaction_energy(path: str | Path) -> ParsedEnergyTable:
    """Compatibility wrapper returning one AnalyseComplex interaction energy."""

    record = parse_interaction_record(path)
    return ParsedEnergyTable(
        values=(record.interaction_energy,),
        column_name=record.column_name,
        row_labels=(record.pdb_label,),
        legacy_fallback_used=record.legacy_fallback_used,
    )



def parse_buildmodel_pdb_list(
    path: str | Path,
    *,
    expected_runs: int,
) -> tuple[str, ...]:
    """Extract mutant PDB basenames from ``PdbList_*.fxout``.

    FoldX 5.1 may emit mutant and WT names on the same line or on separate
    lines; both forms are accepted.  Only exact PDB tokens are considered.
    """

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
        for item in tokens:
            candidate = Path(item).name
            if candidate.upper().startswith("WT_"):
                continue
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
    records = _read_records(path)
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
            format_name="legacy_headerless",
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
        legacy_fallback_used=False,
    )



def _read_records(path: Path) -> list[list[str]]:
    try:
        lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXExecutionError(f"could not read FoldX output: {path}") from exc
    records = [
        _split_line(line)
        for line in lines
        if line.strip() and not line.lstrip().startswith("#")
    ]
    return [record for record in records if record]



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
