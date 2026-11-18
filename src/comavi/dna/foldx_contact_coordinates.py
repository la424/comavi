"""Coordinate-level support for FoldX DNAContact verification.

The routines here compare FoldX contact membership with an independent 4 A
heavy-atom residue screen.  They deliberately do not infer hydrogen bonds,
residue-pair assignments from FoldX output, or binding energy.
"""

from __future__ import annotations

import hashlib
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from ..domain import PolymerType
from ..structures.view_models import ExportedResidue, PreparedAnalysisView
from .errors import FoldXDNAContactError
from .foldx_contact_models import FoldXRepairCoordinateSummary

_AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
_DNA_RESIDUE_TO_BASE = {
    "A": "A",
    "DA": "A",
    "C": "C",
    "DC": "C",
    "G": "G",
    "DG": "G",
    "T": "T",
    "DT": "T",
    "U": "U",
    "DU": "U",
}
_DNA_ATOM_ALIASES = {
    "O1P": "OP1",
    "O2P": "OP2",
    "O3P": "OP3",
    "C5M": "C7",
}


@dataclass(frozen=True, slots=True)
class CoordinateContactEvidence:
    """Independent residue-contact sets for one coordinate file."""

    coordinate_sha256: str
    atom_count: int
    protein_residue_ids: frozenset[str]
    target_residue_ids: frozenset[str]
    dna_residue_ids: frozenset[str]
    all_contact_pair_count: int
    target_contact_pair_count: int
    required_minimum_distances: dict[str, float]
    atom_coordinates: dict[tuple[str, str], tuple[float, float, float]]
    atom_polymer_kinds: dict[tuple[str, str], str]
    target_atom_keys: frozenset[tuple[str, str]]


@dataclass(frozen=True, slots=True)
class _PDBAtom:
    exported_residue_id: str
    assembly_component_id: str
    polymer_kind: str
    target_component: bool
    chain_id: str
    residue_number: int
    insertion_code: str | None
    residue_symbol: str
    atom_name: str
    x: float
    y: float
    z: float

    @property
    def coordinate_key(self) -> tuple[str, str]:
        return (self.exported_residue_id, self.atom_name)


@dataclass(frozen=True, slots=True)
class _ExportedAddress:
    residue: ExportedResidue
    polymer_type: PolymerType
    residue_symbol: str


def analyze_coordinate_contact_sets(
    pdb_path: str | Path,
    *,
    prepared: PreparedAnalysisView,
    direct_cutoff_angstrom: float,
) -> CoordinateContactEvidence:
    """Calculate all-protein, target-protein, and DNA residue contact sets."""

    source = Path(pdb_path)
    if not source.is_file() or source.is_symlink():
        raise FoldXDNAContactError(
            f"contact coordinate source must be a regular file: {source}"
        )
    cutoff = float(direct_cutoff_angstrom)
    if not math.isfinite(cutoff) or cutoff <= 0:
        raise FoldXDNAContactError(
            "direct_contact_cutoff_angstrom must be finite and positive"
        )
    data = source.read_bytes()
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise FoldXDNAContactError(
            f"contact coordinate source is not UTF-8 text: {source.name}"
        ) from exc
    atoms = _parse_atoms(text, prepared=prepared)
    target_component_id = prepared.analysis_view.target_component_id
    if target_component_id is None:
        raise FoldXDNAContactError(
            "DNAContact verification requires an explicit target component"
        )
    dna_components = set(prepared.analysis_view.nucleic_acid_component_ids)
    protein_atoms = tuple(atom for atom in atoms if atom.polymer_kind == "protein")
    dna_atoms = tuple(
        atom
        for atom in atoms
        if atom.polymer_kind == "dna"
        and atom.assembly_component_id in dna_components
    )
    if not protein_atoms:
        raise FoldXDNAContactError("coordinate file contains no mapped protein atoms")
    if not dna_atoms:
        raise FoldXDNAContactError("coordinate file contains no declared DNA atoms")

    grid = _build_grid(dna_atoms, cutoff)
    protein_residue_ids: set[str] = set()
    target_residue_ids: set[str] = set()
    dna_residue_ids: set[str] = set()
    all_pair_count = 0
    target_pair_count = 0
    cutoff_squared = cutoff * cutoff
    for protein_atom in protein_atoms:
        for dna_atom in _nearby_atoms(protein_atom, grid, cutoff):
            if _distance_squared(protein_atom, dna_atom) > cutoff_squared:
                continue
            all_pair_count += 1
            protein_residue_ids.add(protein_atom.exported_residue_id)
            dna_residue_ids.add(dna_atom.exported_residue_id)
            if protein_atom.target_component:
                target_pair_count += 1
                target_residue_ids.add(protein_atom.exported_residue_id)

    required_ids = {
        item.exported_residue_id
        for item in prepared.required_residue_checks
        if item.exported_residue_id is not None
    }
    target_atoms_by_residue: dict[str, list[_PDBAtom]] = defaultdict(list)
    for atom in protein_atoms:
        if atom.target_component:
            target_atoms_by_residue[atom.exported_residue_id].append(atom)
    missing_required = sorted(required_ids - set(target_atoms_by_residue))
    if missing_required:
        raise FoldXDNAContactError(
            "required target residues are missing from the coordinate source: "
            + ", ".join(missing_required)
        )
    required_distances = {
        residue_id: _minimum_distance(target_atoms_by_residue[residue_id], dna_atoms)
        for residue_id in sorted(required_ids)
    }
    atom_coordinates: dict[tuple[str, str], tuple[float, float, float]] = {}
    atom_kinds: dict[tuple[str, str], str] = {}
    target_atom_keys: set[tuple[str, str]] = set()
    for atom in atoms:
        key = atom.coordinate_key
        if key in atom_coordinates:
            raise FoldXDNAContactError(
                "coordinate source contains duplicate normalized atom address: "
                f"{key[0]}:{key[1]}"
            )
        atom_coordinates[key] = (atom.x, atom.y, atom.z)
        atom_kinds[key] = atom.polymer_kind
        if atom.target_component:
            target_atom_keys.add(key)
    return CoordinateContactEvidence(
        coordinate_sha256=hashlib.sha256(data).hexdigest(),
        atom_count=len(atoms),
        protein_residue_ids=frozenset(protein_residue_ids),
        target_residue_ids=frozenset(target_residue_ids),
        dna_residue_ids=frozenset(dna_residue_ids),
        all_contact_pair_count=all_pair_count,
        target_contact_pair_count=target_pair_count,
        required_minimum_distances=required_distances,
        atom_coordinates=atom_coordinates,
        atom_polymer_kinds=atom_kinds,
        target_atom_keys=frozenset(target_atom_keys),
    )


def summarize_repair_coordinate_changes(
    prepared: CoordinateContactEvidence,
    repaired: CoordinateContactEvidence,
) -> FoldXRepairCoordinateSummary:
    """Summarize same-frame atom displacements after RepairPDB."""

    prepared_keys = set(prepared.atom_coordinates)
    repaired_keys = set(repaired.atom_coordinates)
    common = prepared_keys & repaired_keys
    added = repaired_keys - prepared_keys
    removed = prepared_keys - repaired_keys

    def kind_set(keys: set[tuple[str, str]], kind: str) -> set[tuple[str, str]]:
        result = set()
        for key in keys:
            observed = repaired.atom_polymer_kinds.get(
                key,
                prepared.atom_polymer_kinds.get(key),
            )
            if observed == kind:
                result.add(key)
        return result

    protein_common = kind_set(common, "protein")
    dna_common = kind_set(common, "dna")
    protein_added = kind_set(added, "protein")
    protein_removed = kind_set(removed, "protein")
    dna_added = kind_set(added, "dna")
    dna_removed = kind_set(removed, "dna")
    target_common = common & set(prepared.target_atom_keys) & set(
        repaired.target_atom_keys
    )
    protein_stats = _displacement_stats(
        protein_common,
        prepared.atom_coordinates,
        repaired.atom_coordinates,
    )
    target_stats = _displacement_stats(
        target_common,
        prepared.atom_coordinates,
        repaired.atom_coordinates,
    )
    dna_stats = _displacement_stats(
        dna_common,
        prepared.atom_coordinates,
        repaired.atom_coordinates,
    )
    return FoldXRepairCoordinateSummary(
        matched_protein_atom_count=len(protein_common),
        matched_dna_atom_count=len(dna_common),
        added_protein_atom_count=len(protein_added),
        removed_protein_atom_count=len(protein_removed),
        added_dna_atom_count=len(dna_added),
        removed_dna_atom_count=len(dna_removed),
        protein_rms_displacement_angstrom=protein_stats[0],
        protein_mean_displacement_angstrom=protein_stats[1],
        protein_max_displacement_angstrom=protein_stats[2],
        target_rms_displacement_angstrom=target_stats[0],
        target_mean_displacement_angstrom=target_stats[1],
        target_max_displacement_angstrom=target_stats[2],
        dna_rms_displacement_angstrom=dna_stats[0],
        dna_mean_displacement_angstrom=dna_stats[1],
        dna_max_displacement_angstrom=dna_stats[2],
    )


def _parse_atoms(text: str, *, prepared: PreparedAnalysisView) -> tuple[_PDBAtom, ...]:
    assignment_by_chain = {
        item.foldx_chain_id: item for item in prepared.chain_assignments
    }
    exported_by_address: dict[tuple[str, int, str | None], _ExportedAddress] = {}
    for item in prepared.exported_residues:
        assignment = assignment_by_chain.get(item.foldx_chain_id)
        if assignment is None:
            raise FoldXDNAContactError(
                f"exported residue uses unassigned chain {item.foldx_chain_id!r}"
            )
        symbol = exported_residue_symbol(item, assignment.polymer_type)
        key = (item.foldx_chain_id, item.pdb_residue_number, item.insertion_code)
        if key in exported_by_address:
            raise FoldXDNAContactError(
                "prepared view has duplicate exported PDB residue address: "
                f"{key}"
            )
        exported_by_address[key] = _ExportedAddress(
            residue=item,
            polymer_type=assignment.polymer_type,
            residue_symbol=symbol,
        )
    target_component_id = prepared.analysis_view.target_component_id
    dna_components = set(prepared.analysis_view.nucleic_acid_component_ids)
    atoms: list[_PDBAtom] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 54:
            raise FoldXDNAContactError(
                f"PDB atom line {line_number} is shorter than coordinate columns"
            )
        chain_id = line[21].strip()
        try:
            residue_number = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError as exc:
            raise FoldXDNAContactError(
                f"PDB atom line {line_number} has invalid numeric fields"
            ) from exc
        if not all(math.isfinite(value) for value in (x, y, z)):
            raise FoldXDNAContactError(
                f"PDB atom line {line_number} contains non-finite coordinates"
            )
        insertion = line[26].strip() or None
        address = exported_by_address.get((chain_id, residue_number, insertion))
        if address is None:
            raise FoldXDNAContactError(
                "coordinate residue is absent from the reviewed view mapping: "
                f"chain={chain_id!r}, residue={residue_number}, "
                f"insertion={insertion!r}"
            )
        observed_symbol = _pdb_symbol(
            line[17:20].strip().upper(),
            address.polymer_type,
        )
        if observed_symbol != address.residue_symbol:
            raise FoldXDNAContactError(
                "coordinate residue identity disagrees with the reviewed view: "
                f"chain={chain_id}, residue={residue_number}, "
                f"expected={address.residue_symbol}, observed={observed_symbol}"
            )
        atom_name = _normalize_atom_name(
            line[12:16].strip().upper(),
            address.polymer_type,
        )
        element = _element(line, atom_name)
        if element in {"H", "D"}:
            continue
        polymer_kind = (
            "protein"
            if address.polymer_type is PolymerType.PROTEIN
            else "dna"
            if address.polymer_type in {PolymerType.DNA, PolymerType.DNA_RNA_HYBRID}
            and address.residue.assembly_component_id in dna_components
            else "other"
        )
        if polymer_kind == "other":
            continue
        atoms.append(
            _PDBAtom(
                exported_residue_id=address.residue.exported_residue_id,
                assembly_component_id=address.residue.assembly_component_id,
                polymer_kind=polymer_kind,
                target_component=(
                    address.residue.assembly_component_id == target_component_id
                ),
                chain_id=chain_id,
                residue_number=residue_number,
                insertion_code=insertion,
                residue_symbol=observed_symbol,
                atom_name=atom_name,
                x=x,
                y=y,
                z=z,
            )
        )
    if not atoms:
        raise FoldXDNAContactError("coordinate source contains no mapped atoms")
    return tuple(atoms)


def exported_residue_symbol(
    item: ExportedResidue,
    polymer_type: PolymerType,
) -> str:
    if polymer_type is PolymerType.PROTEIN:
        symbol = _AA3_TO_1.get(item.residue_name)
        if symbol is None:
            raise FoldXDNAContactError(
                "unsupported protein residue name in prepared view: "
                f"{item.residue_name}"
            )
        return symbol
    if polymer_type in {PolymerType.DNA, PolymerType.DNA_RNA_HYBRID}:
        symbol = _DNA_RESIDUE_TO_BASE.get(item.residue_name)
        if symbol is None:
            raise FoldXDNAContactError(
                f"unsupported DNA residue name in prepared view: {item.residue_name}"
            )
        return symbol
    raise FoldXDNAContactError(
        f"unsupported polymer type in contact view: {polymer_type.value}"
    )


def _pdb_symbol(residue_name: str, polymer_type: PolymerType) -> str:
    if polymer_type is PolymerType.PROTEIN:
        symbol = _AA3_TO_1.get(residue_name)
    else:
        symbol = _DNA_RESIDUE_TO_BASE.get(residue_name)
    if symbol is None:
        raise FoldXDNAContactError(
            f"unsupported PDB residue name for {polymer_type.value}: {residue_name}"
        )
    return symbol


def _normalize_atom_name(atom_name: str, polymer_type: PolymerType) -> str:
    name = atom_name.replace("*", "'")
    if polymer_type in {PolymerType.DNA, PolymerType.DNA_RNA_HYBRID}:
        return _DNA_ATOM_ALIASES.get(name, name)
    return name


def _element(line: str, atom_name: str) -> str:
    if len(line) >= 78:
        element = line[76:78].strip().upper()
        if element:
            return element
    stripped = atom_name.lstrip("0123456789")
    return stripped[:1].upper() or "X"


def _build_grid(
    atoms: tuple[_PDBAtom, ...],
    cell_size: float,
) -> dict[tuple[int, int, int], tuple[_PDBAtom, ...]]:
    mutable: dict[tuple[int, int, int], list[_PDBAtom]] = defaultdict(list)
    for atom in atoms:
        mutable[_grid_cell(atom, cell_size)].append(atom)
    return {
        key: tuple(value)
        for key, value in mutable.items()
    }


def _grid_cell(atom: _PDBAtom, cell_size: float) -> tuple[int, int, int]:
    return (
        math.floor(atom.x / cell_size),
        math.floor(atom.y / cell_size),
        math.floor(atom.z / cell_size),
    )


def _nearby_atoms(
    atom: _PDBAtom,
    grid: dict[tuple[int, int, int], tuple[_PDBAtom, ...]],
    cell_size: float,
) -> tuple[_PDBAtom, ...]:
    origin = _grid_cell(atom, cell_size)
    found: list[_PDBAtom] = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                found.extend(
                    grid.get(
                        (origin[0] + dx, origin[1] + dy, origin[2] + dz),
                        (),
                    )
                )
    return tuple(found)


def _distance_squared(first: _PDBAtom, second: _PDBAtom) -> float:
    return (
        (first.x - second.x) ** 2
        + (first.y - second.y) ** 2
        + (first.z - second.z) ** 2
    )


def _minimum_distance(
    protein_atoms: list[_PDBAtom],
    dna_atoms: tuple[_PDBAtom, ...],
) -> float:
    minimum = math.inf
    for protein_atom in protein_atoms:
        for dna_atom in dna_atoms:
            squared = _distance_squared(protein_atom, dna_atom)
            if squared < minimum:
                minimum = squared
    if not math.isfinite(minimum):
        raise FoldXDNAContactError("could not calculate required-residue DNA distance")
    return math.sqrt(minimum)


def _displacement_stats(
    keys: set[tuple[str, str]],
    prepared: dict[tuple[str, str], tuple[float, float, float]],
    repaired: dict[tuple[str, str], tuple[float, float, float]],
) -> tuple[float, float, float]:
    if not keys:
        raise FoldXDNAContactError(
            "cannot calculate repair displacement without matched atoms"
        )
    values = [math.dist(prepared[key], repaired[key]) for key in keys]
    return (
        math.sqrt(sum(value * value for value in values) / len(values)),
        sum(values) / len(values),
        max(values),
    )
