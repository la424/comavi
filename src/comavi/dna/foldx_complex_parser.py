"""Strict FoldX 5.1 AnalyseComplex parsers for protein-DNA captures."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path

from .errors import FoldXDNAContactError
from .foldx_complex_models import (
    FoldXComplexCoordinateState,
    FoldXComplexEnergyTerm,
    FoldXComplexGroupingMode,
    FoldXProteinDNAComplexRun,
)

_INTERFACE_HEADER_RE = re.compile(
    r"^interface residues between\s+([A-Za-z0-9]+)\s+and\s+([A-Za-z0-9]+)\s*$",
    re.IGNORECASE,
)

_COMMON_COLUMNS = frozenset(
    {
        "pdb",
        "group1",
        "group2",
        "intraclashesgroup1",
        "intraclashesgroup2",
        "interactionenergy",
        "stabilitygroup1",
        "stabilitygroup2",
        "numberofresidues",
        "interfaceresidues",
        "interfaceresiduesclashing",
        "interfaceresiduesvdwclashing",
        "interfaceresiduesbbclashing",
    }
)


def parse_foldx_protein_dna_complex_run(
    directory: str | Path,
    *,
    coordinate_state: FoldXComplexCoordinateState | str,
    grouping_mode: FoldXComplexGroupingMode | str,
    source_pdb_name: str,
    protein_chain_group: str,
    dna_chain_group: str,
) -> FoldXProteinDNAComplexRun:
    """Parse and cross-check one complete AnalyseComplex output family."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXDNAContactError(f"AnalyseComplex run is not a regular directory: {root}")
    state = FoldXComplexCoordinateState(coordinate_state)
    mode = FoldXComplexGroupingMode(grouping_mode)
    pdb_path = root / source_pdb_name
    if not pdb_path.is_file() or pdb_path.is_symlink():
        raise FoldXDNAContactError(f"AnalyseComplex source PDB is missing: {pdb_path}")

    summary_path = _unique(root, "Summary_*_AC.fxout")
    interaction_path = _unique(root, "Interaction_*_AC.fxout")
    indiv_path = _unique(root, "Indiv_energies_*_AC.fxout")
    interface_path = _unique(root, "Interface_Residues_*_AC.fxout")

    summary = _single_row(summary_path, "interactionenergy")
    interaction = _single_row(interaction_path, "interactionenergy")
    individual = _multiple_rows(indiv_path, "totalenergy")
    interface_groups, interface_tokens = _interface_tokens(interface_path)

    for name in (
        "pdb",
        "group1",
        "group2",
        "intraclashesgroup1",
        "intraclashesgroup2",
        "interactionenergy",
        "stabilitygroup1",
        "stabilitygroup2",
    ):
        if name not in summary:
            raise FoldXDNAContactError(
                f"Summary output lacks required {name!r}: {summary_path.name}"
            )
    for name in (
        "pdb",
        "group1",
        "group2",
        "intraclashesgroup1",
        "intraclashesgroup2",
        "interactionenergy",
        "numberofresidues",
        "interfaceresidues",
        "interfaceresiduesclashing",
        "interfaceresiduesvdwclashing",
        "interfaceresiduesbbclashing",
    ):
        if name not in interaction:
            raise FoldXDNAContactError(
                f"Interaction output lacks required {name!r}: {interaction_path.name}"
            )

    group1 = summary["group1"].strip()
    group2 = summary["group2"].strip()
    if interaction["group1"].strip() != group1 or interaction["group2"].strip() != group2:
        raise FoldXDNAContactError("Summary and Interaction group labels disagree")
    if interface_groups != (group1, group2):
        raise FoldXDNAContactError(
            "Interface_Residues group labels disagree with Summary/Interaction"
        )
    expected_groups = {protein_chain_group, dna_chain_group}
    if {group1, group2} != expected_groups:
        raise FoldXDNAContactError(
            "AnalyseComplex groups disagree with the reviewed protein/DNA groups; "
            f"observed={(group1, group2)}, expected={sorted(expected_groups)}"
        )

    _same_float(summary, interaction, "intraclashesgroup1")
    _same_float(summary, interaction, "intraclashesgroup2")
    _same_float(summary, interaction, "interactionenergy")
    _same_pdb(summary["pdb"], interaction["pdb"], source_pdb_name)

    individual_by_group: dict[str, float] = {}
    for row in individual:
        group = row.get("group", "").strip()
        if not group:
            raise FoldXDNAContactError("Indiv_energies row has no Group value")
        if group in individual_by_group:
            raise FoldXDNAContactError("Indiv_energies contains a duplicate group")
        individual_by_group[group] = _float(row.get("totalenergy"), indiv_path)
    if set(individual_by_group) != expected_groups:
        raise FoldXDNAContactError(
            "Indiv_energies groups disagree with the reviewed protein/DNA groups"
        )
    group1_stability = _float(summary["stabilitygroup1"], summary_path)
    group2_stability = _float(summary["stabilitygroup2"], summary_path)
    _assert_close(group1_stability, individual_by_group[group1], "Group1 stability")
    _assert_close(group2_stability, individual_by_group[group2], "Group2 stability")

    pdb_label = summary["pdb"]
    _same_pdb(pdb_label, source_pdb_name, source_pdb_name)

    protein_is_group1 = group1 == protein_chain_group
    intraclashes_group1 = _float(summary["intraclashesgroup1"], summary_path)
    intraclashes_group2 = _float(summary["intraclashesgroup2"], summary_path)
    stability_protein = individual_by_group[protein_chain_group]
    stability_dna = individual_by_group[dna_chain_group]

    terms = []
    for original_name, normalized_name in interaction["__columns__"]:
        if normalized_name in _COMMON_COLUMNS:
            continue
        raw = interaction.get(normalized_name)
        if raw is None:
            continue
        value = _float(raw, interaction_path)
        terms.append(FoldXComplexEnergyTerm(name=original_name, value=value))
    terms.sort(key=lambda item: item.name)

    number_of_residues = _integer(interaction["numberofresidues"], interaction_path)
    interface_count = _integer(interaction["interfaceresidues"], interaction_path)
    if interface_count != len(interface_tokens):
        raise FoldXDNAContactError(
            "Interaction interface-residue count disagrees with Interface_Residues"
        )

    return FoldXProteinDNAComplexRun(
        coordinate_state=state,
        grouping_mode=mode,
        source_pdb_name=source_pdb_name,
        source_pdb_sha256=_sha256(pdb_path),
        summary_sha256=_sha256(summary_path),
        interaction_sha256=_sha256(interaction_path),
        individual_energies_sha256=_sha256(indiv_path),
        interface_residues_sha256=_sha256(interface_path),
        protein_chain_group=protein_chain_group,
        dna_chain_group=dna_chain_group,
        reported_group1=group1,
        reported_group2=group2,
        intraclashes_protein=(
            intraclashes_group1 if protein_is_group1 else intraclashes_group2
        ),
        intraclashes_dna=(
            intraclashes_group2 if protein_is_group1 else intraclashes_group1
        ),
        stability_protein=stability_protein,
        stability_dna=stability_dna,
        interaction_energy=_float(summary["interactionenergy"], summary_path),
        energy_terms=tuple(terms),
        number_of_residues=number_of_residues,
        interface_residue_count=interface_count,
        interface_residue_tokens=tuple(interface_tokens),
        interface_residues_clashing=_integer(
            interaction["interfaceresiduesclashing"], interaction_path
        ),
        interface_residues_vdw_clashing=_integer(
            interaction["interfaceresiduesvdwclashing"], interaction_path
        ),
        interface_residues_bb_clashing=_integer(
            interaction["interfaceresiduesbbclashing"], interaction_path
        ),
    )


def _single_row(path: Path, header_marker: str) -> dict[str, object]:
    rows = _tabular_rows(path, header_marker)
    if len(rows) != 1:
        raise FoldXDNAContactError(
            f"{path.name} must contain exactly one numeric data row"
        )
    return rows[0]


def _multiple_rows(path: Path, header_marker: str) -> list[dict[str, object]]:
    rows = _tabular_rows(path, header_marker)
    if not rows:
        raise FoldXDNAContactError(f"{path.name} contains no numeric data rows")
    return rows


def _tabular_rows(path: Path, header_marker: str) -> list[dict[str, object]]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXDNAContactError(f"could not read FoldX output: {path}") from exc
    header_index = None
    header: list[str] = []
    normalized: list[str] = []
    for index, line in enumerate(lines):
        fields = next(csv.reader([line], delimiter="\t"))
        candidate = [_normalize(item) for item in fields]
        if header_marker in candidate:
            header_index = index
            header = fields
            normalized = candidate
            break
    if header_index is None:
        raise FoldXDNAContactError(
            f"{path.name} lacks a recognized {header_marker!r} header"
        )
    if len(set(normalized)) != len(normalized):
        raise FoldXDNAContactError(f"{path.name} has duplicate normalized columns")
    rows: list[dict[str, object]] = []
    for line in lines[header_index + 1 :]:
        if not line.strip():
            continue
        fields = next(csv.reader([line], delimiter="\t"))
        if len(fields) != len(header):
            raise FoldXDNAContactError(
                f"malformed tabular row in {path.name}: "
                f"expected {len(header)} fields, observed {len(fields)}"
            )
        record: dict[str, object] = dict(zip(normalized, fields, strict=True))
        record["__columns__"] = tuple(zip(header, normalized, strict=True))
        rows.append(record)
    return rows


def _interface_tokens(path: Path) -> tuple[tuple[str, str], list[str]]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXDNAContactError(f"could not read FoldX output: {path}") from exc
    for index, line in enumerate(lines):
        match = _INTERFACE_HEADER_RE.match(line.strip())
        if match is None:
            continue
        tokens: list[str] = []
        for candidate in lines[index + 1 :]:
            if candidate.strip():
                tokens.extend(candidate.split())
        if len(tokens) != len(set(tokens)):
            raise FoldXDNAContactError(
                "Interface_Residues contains duplicate residue tokens"
            )
        return (match.group(1), match.group(2)), tokens
    raise FoldXDNAContactError(
        f"{path.name} lacks a recognized interface-residue header"
    )


def _normalize(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def _float(value: object, path: Path) -> float:
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise FoldXDNAContactError(
            f"non-numeric value in {path.name}: {value!r}"
        ) from exc
    if not math.isfinite(number):
        raise FoldXDNAContactError(f"non-finite value in {path.name}")
    return number


def _integer(value: object, path: Path) -> int:
    number = _float(value, path)
    if not number.is_integer() or number < 0:
        raise FoldXDNAContactError(
            f"expected nonnegative integer in {path.name}: {value!r}"
        )
    return int(number)


def _same_float(left: dict[str, object], right: dict[str, object], field: str) -> None:
    a = _float(left[field], Path("Summary"))
    b = _float(right[field], Path("Interaction"))
    _assert_close(a, b, field)


def _assert_close(left: float, right: float, label: str, tolerance: float = 1e-6) -> None:
    if abs(left - right) > tolerance:
        raise FoldXDNAContactError(
            f"FoldX outputs disagree for {label}: {left} versus {right}"
        )


def _same_pdb(left: str, right: str, expected_name: str) -> None:
    left_name = Path(left.strip()).name
    right_name = Path(right.strip()).name
    if left_name != expected_name or right_name != expected_name:
        raise FoldXDNAContactError(
            "FoldX output references an unexpected source PDB; "
            f"expected={expected_name}, observed={(left_name, right_name)}"
        )


def _unique(root: Path, pattern: str) -> Path:
    matches = [item for item in root.glob(pattern) if item.is_file() and not item.is_symlink()]
    if len(matches) != 1:
        raise FoldXDNAContactError(
            f"expected exactly one {pattern!r} file in {root}; found {len(matches)}"
        )
    return matches[0]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()
