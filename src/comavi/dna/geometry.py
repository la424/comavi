"""Independent heavy-atom protein-DNA contact geometry.

This module intentionally does not invoke FoldX and does not estimate binding
free energy.  It reports deterministic geometric evidence from a verified
COMAVI analysis view.
"""

from __future__ import annotations

import json
import math
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from ..domain import AnalysisAxis, PolymerType
from ..domain.common import stable_identifier
from ..structures import analysis_view_manifest_sha256, load_prepared_analysis_view
from ..structures.models import StructureIssueSeverity
from ..structures.view_models import ExportedResidue, FoldXChainAssignment
from ..version import (
    DNA_CONTACT_GEOMETRY_SPECIFICATION,
    ENGINE_VERSION,
    SCHEMA_VERSION,
)
from .errors import ProteinDNAGeometryError
from .models import (
    DNAAtomRegion,
    NucleotideContactSummary,
    ProteinDNAContactPair,
    ProteinDNAGeometryBundle,
    ProteinDNAGeometryIssue,
    ProteinDNAGeometryParameters,
    ProteinDNAGeometryResult,
    ResidueContactSummary,
    ResidueDistanceStatus,
    ResidueProximityClass,
)

_PHOSPHATE_ATOMS = frozenset({"P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P"})
_SUGAR_TERMINAL_ATOMS = frozenset({"O3T", "O5T"})
_BASE_ATOMS = frozenset(
    {
        "N1",
        "N2",
        "N3",
        "N4",
        "N6",
        "N7",
        "N9",
        "C2",
        "C4",
        "C5",
        "C5M",
        "C6",
        "C7",
        "C8",
        "O2",
        "O4",
        "O6",
    }
)
_BASIC_SIDECHAIN_ATOMS = {
    "ARG": frozenset({"NE", "NH1", "NH2"}),
    "LYS": frozenset({"NZ"}),
    "HIP": frozenset({"ND1", "NE2"}),
}
_POLAR_ELEMENTS = frozenset({"N", "O", "S"})
_DNA_POLAR_ELEMENTS = frozenset({"N", "O"})


@dataclass(frozen=True, slots=True)
class _PDBAtom:
    serial: int
    atom_name: str
    residue_name: str
    chain_id: str
    residue_number: int
    insertion_code: str | None
    x: float
    y: float
    z: float
    occupancy: float
    element: str
    assembly_component_id: str
    polymer_type: PolymerType

    @property
    def residue_key(self) -> tuple[str, int, str | None, str]:
        return (
            self.chain_id,
            self.residue_number,
            self.insertion_code,
            self.residue_name,
        )


@dataclass(slots=True)
class _ResidueAccumulator:
    minimum_distance: float | None = None
    nearest_nucleotide_id: str | None = None
    direct_pairs: list[ProteinDNAContactPair] = field(default_factory=list)


@dataclass(slots=True)
class _NucleotideAccumulator:
    minimum_distance: float | None = None
    direct_pairs: list[ProteinDNAContactPair] = field(default_factory=list)


def analyze_protein_dna_contacts(
    prepared_view_directory: str | Path,
    *,
    parameters: ProteinDNAGeometryParameters | None = None,
) -> ProteinDNAGeometryBundle:
    """Calculate deterministic target-protein to declared-DNA geometry."""

    parameters = parameters or ProteinDNAGeometryParameters()
    view_directory = Path(prepared_view_directory)
    artifacts = load_prepared_analysis_view(view_directory)
    prepared = artifacts.prepared_view
    specification = artifacts.specification
    if artifacts.pdb_text is None or prepared.has_errors:
        raise ProteinDNAGeometryError(
            "protein-DNA geometry requires an unblocked prepared analysis view"
        )
    if AnalysisAxis.CONTACT_GEOMETRY not in specification.supported_axes:
        raise ProteinDNAGeometryError(
            "analysis view does not declare the contact_geometry axis"
        )
    target_component_id = specification.target_component_id
    if target_component_id is None:
        raise ProteinDNAGeometryError(
            "protein-DNA geometry requires an explicit target_component_id"
        )
    if not specification.nucleic_acid_component_ids:
        raise ProteinDNAGeometryError(
            "protein-DNA geometry requires declared nucleic_acid_component_ids"
        )

    assignments = {
        item.assembly_component_id: item for item in prepared.chain_assignments
    }
    target_assignment = assignments.get(target_component_id)
    if (
        target_assignment is None
        or target_assignment.polymer_type is not PolymerType.PROTEIN
    ):
        raise ProteinDNAGeometryError(
            "target_component_id must resolve to a protein component"
        )
    dna_component_ids = tuple(specification.nucleic_acid_component_ids)
    dna_component_id_set = set(dna_component_ids)
    for component_id in dna_component_ids:
        assignment = assignments.get(component_id)
        if assignment is None:
            raise ProteinDNAGeometryError(
                "declared nucleic-acid component is absent from the view: "
                f"{component_id}"
            )
        if assignment.polymer_type not in {
            PolymerType.DNA,
            PolymerType.DNA_RNA_HYBRID,
        }:
            raise ProteinDNAGeometryError(
                f"component {component_id} is not DNA-containing: "
                f"{assignment.polymer_type.value}"
            )

    chain_to_assignment = {
        item.foldx_chain_id: item for item in prepared.chain_assignments
    }
    atoms = _parse_prepared_pdb(
        artifacts.pdb_text,
        chain_to_assignment=chain_to_assignment,
        include_hydrogens=parameters.include_hydrogens,
    )
    target_atoms = tuple(
        atom for atom in atoms if atom.assembly_component_id == target_component_id
    )
    dna_atoms = tuple(
        atom for atom in atoms if atom.assembly_component_id in dna_component_id_set
    )
    if not target_atoms:
        raise ProteinDNAGeometryError("prepared view contains no target-protein atoms")
    if not dna_atoms:
        raise ProteinDNAGeometryError("prepared view contains no declared DNA atoms")

    exported_by_key: dict[
        tuple[str, int, str | None, str],
        ExportedResidue,
    ] = {}
    for item in prepared.exported_residues:
        if item.assembly_component_id != target_component_id:
            continue
        key = (
            item.foldx_chain_id,
            item.pdb_residue_number,
            item.insertion_code,
            item.residue_name,
        )
        if key in exported_by_key:
            raise ProteinDNAGeometryError(
                "target exported-residue map contains duplicate PDB addresses: "
                f"{_format_residue_key(key)}"
            )
        exported_by_key[key] = item
    target_residue_atoms: dict[
        tuple[str, int, str | None, str],
        list[_PDBAtom],
    ] = defaultdict(list)
    for atom in target_atoms:
        target_residue_atoms[atom.residue_key].append(atom)
    dna_residue_atoms: dict[
        tuple[str, int, str | None, str],
        list[_PDBAtom],
    ] = defaultdict(list)
    for atom in dna_atoms:
        dna_residue_atoms[atom.residue_key].append(atom)

    missing_exported = sorted(set(target_residue_atoms) - set(exported_by_key))
    if missing_exported:
        raise ProteinDNAGeometryError(
            "prepared PDB target residues are missing from exported residue maps: "
            + ", ".join(_format_residue_key(item) for item in missing_exported[:10])
        )
    missing_coordinates = sorted(set(exported_by_key) - set(target_residue_atoms))
    if missing_coordinates:
        raise ProteinDNAGeometryError(
            "exported target residues are missing from the prepared PDB: "
            + ", ".join(
                _format_residue_key(item) for item in missing_coordinates[:10]
            )
        )

    nucleotide_id_by_key = {
        key: stable_identifier(
            "nt",
            dna_residue_atoms[key][0].assembly_component_id,
            key[0],
            key[1],
            key[2],
            key[3],
        )
        for key in dna_residue_atoms
    }
    nearby = parameters.nearby_cutoff_angstrom
    grid = _build_grid(dna_atoms, nearby)
    residue_accumulators = {
        key: _ResidueAccumulator() for key in target_residue_atoms
    }
    nucleotide_accumulators = {
        key: _NucleotideAccumulator() for key in dna_residue_atoms
    }
    contact_pairs: list[ProteinDNAContactPair] = []

    for protein_atom in target_atoms:
        protein_key = protein_atom.residue_key
        exported = exported_by_key[protein_key]
        for dna_atom in _nearby_atoms(protein_atom, grid, nearby):
            distance = _distance(protein_atom, dna_atom)
            if distance > nearby:
                continue
            dna_key = dna_atom.residue_key
            nucleotide_id = nucleotide_id_by_key[dna_key]
            _update_minimum(
                residue_accumulators[protein_key],
                distance,
                nucleotide_id,
            )
            _update_nucleotide_minimum(nucleotide_accumulators[dna_key], distance)
            if distance > parameters.direct_contact_cutoff_angstrom:
                continue
            region = classify_dna_atom_region(dna_atom.atom_name)
            pair = ProteinDNAContactPair(
                target_component_id=target_component_id,
                exported_residue_id=exported.exported_residue_id,
                protein_chain_id=protein_atom.chain_id,
                protein_residue_number=protein_atom.residue_number,
                protein_insertion_code=protein_atom.insertion_code,
                protein_residue_name=protein_atom.residue_name,
                protein_atom_name=protein_atom.atom_name,
                protein_element=protein_atom.element,
                protein_accession=(
                    exported.protein_accession.display
                    if exported.protein_accession is not None
                    else None
                ),
                reference_position=exported.reference_position,
                reference_amino_acid=exported.reference_amino_acid,
                nucleic_acid_component_id=dna_atom.assembly_component_id,
                nucleotide_id=nucleotide_id,
                dna_chain_id=dna_atom.chain_id,
                dna_residue_number=dna_atom.residue_number,
                dna_insertion_code=dna_atom.insertion_code,
                dna_residue_name=dna_atom.residue_name,
                dna_atom_name=dna_atom.atom_name,
                dna_element=dna_atom.element,
                dna_region=region,
                distance_angstrom=distance,
                polar_close_contact=(
                    distance <= parameters.polar_close_contact_cutoff_angstrom
                    and protein_atom.element in _POLAR_ELEMENTS
                    and dna_atom.element in _DNA_POLAR_ELEMENTS
                ),
                salt_bridge_compatible=(
                    distance <= parameters.salt_bridge_compatible_cutoff_angstrom
                    and _is_basic_sidechain_atom(protein_atom)
                    and region is DNAAtomRegion.PHOSPHATE
                    and dna_atom.element == "O"
                ),
            )
            residue_accumulators[protein_key].direct_pairs.append(pair)
            nucleotide_accumulators[dna_key].direct_pairs.append(pair)
            contact_pairs.append(pair)

    required_exported_ids = {
        item.exported_residue_id
        for item in prepared.required_residue_checks
        if item.assembly_component_id == target_component_id
        and item.exported_residue_id is not None
    }
    if required_exported_ids:
        by_exported_id = {
            item.exported_residue_id: item
            for item in exported_by_key.values()
        }
        missing_required = required_exported_ids - set(by_exported_id)
        if missing_required:
            raise ProteinDNAGeometryError(
                "required target residues are absent from the exported residue map: "
                + ", ".join(sorted(missing_required))
            )
        for exported_id in sorted(required_exported_ids):
            exported = by_exported_id[exported_id]
            key = (
                exported.foldx_chain_id,
                exported.pdb_residue_number,
                exported.insertion_code,
                exported.residue_name,
            )
            accumulator = residue_accumulators[key]
            if accumulator.minimum_distance is None:
                minimum, nucleotide_id = _exact_residue_minimum(
                    target_residue_atoms[key],
                    dna_atoms,
                    nucleotide_id_by_key,
                )
                accumulator.minimum_distance = minimum
                accumulator.nearest_nucleotide_id = nucleotide_id

    residue_summaries = tuple(
        _residue_summary(
            key,
            exported_by_key[key],
            residue_accumulators[key],
            required=exported_by_key[key].exported_residue_id in required_exported_ids,
            parameters=parameters,
        )
        for key in sorted(target_residue_atoms, key=_residue_sort_key)
    )
    nucleotide_summaries = tuple(
        _nucleotide_summary(
            key,
            dna_residue_atoms[key][0],
            nucleotide_id_by_key[key],
            nucleotide_accumulators[key],
            nearby_cutoff=nearby,
        )
        for key in sorted(dna_residue_atoms, key=_residue_sort_key)
    )
    contact_pairs_tuple = tuple(
        sorted(
            contact_pairs,
            key=lambda item: (
                item.protein_chain_id,
                item.protein_residue_number,
                item.protein_insertion_code or "",
                item.protein_atom_name,
                item.dna_chain_id,
                item.dna_residue_number,
                item.dna_insertion_code or "",
                item.dna_atom_name,
                item.distance_angstrom,
            ),
        )
    )
    issues: list[ProteinDNAGeometryIssue] = []
    if prepared.summary()["view_status"] == "review_required":
        issues.append(
            ProteinDNAGeometryIssue(
                severity=StructureIssueSeverity.WARNING,
                code="source_view_review_required",
                message=(
                    "The prepared analysis view contains one or more cautionary "
                    "structure or required-residue quality findings. Review the "
                    "linked view bundle before interpreting contact geometry."
                ),
            )
        )
    if not contact_pairs_tuple:
        issues.append(
            ProteinDNAGeometryIssue(
                severity=StructureIssueSeverity.INFO,
                code="no_direct_protein_dna_contacts",
                message=(
                    "No target-protein/DNA heavy-atom pairs fell within the "
                    "declared direct-contact cutoff."
                ),
            )
        )
    unknown_pairs = [
        item for item in contact_pairs_tuple if item.dna_region is DNAAtomRegion.UNKNOWN
    ]
    if unknown_pairs:
        issues.append(
            ProteinDNAGeometryIssue(
                severity=StructureIssueSeverity.WARNING,
                code="unknown_dna_atom_region",
                message=(
                    f"{len(unknown_pairs)} direct contact pair(s) contain DNA atoms "
                    "that could not be classified as phosphate, sugar, or base."
                ),
            )
        )
    view_manifest_sha = analysis_view_manifest_sha256(view_directory)
    geometry_id = stable_identifier(
        "pdnageom",
        view_manifest_sha,
        target_component_id,
        dna_component_ids,
        json.dumps(
            parameters.to_record(),
            sort_keys=True,
            separators=(",", ":"),
        ),
    )
    result = ProteinDNAGeometryResult(
        geometry_id=geometry_id,
        engine_version=ENGINE_VERSION,
        schema_version=SCHEMA_VERSION,
        specification=DNA_CONTACT_GEOMETRY_SPECIFICATION,
        analysis_view_manifest_sha256=view_manifest_sha,
        view_id=prepared.analysis_view.view_id,
        target_component_id=target_component_id,
        nucleic_acid_component_ids=dna_component_ids,
        parameters=parameters,
        contact_pair_count=len(contact_pairs_tuple),
        residue_summary_count=len(residue_summaries),
        nucleotide_summary_count=len(nucleotide_summaries),
        required_residue_count=len(required_exported_ids),
        issues=tuple(issues),
    )
    return ProteinDNAGeometryBundle(
        result=result,
        contact_pairs=contact_pairs_tuple,
        residue_summaries=residue_summaries,
        nucleotide_summaries=nucleotide_summaries,
    )


def classify_dna_atom_region(atom_name: str) -> DNAAtomRegion:
    """Classify a DNA atom name into phosphate, sugar, or base."""

    name = atom_name.strip().upper().replace("*", "'")
    if name in _PHOSPHATE_ATOMS:
        return DNAAtomRegion.PHOSPHATE
    if "'" in name or name in _SUGAR_TERMINAL_ATOMS:
        return DNAAtomRegion.SUGAR
    if name in _BASE_ATOMS:
        return DNAAtomRegion.BASE
    return DNAAtomRegion.UNKNOWN


def _parse_prepared_pdb(
    text: str,
    *,
    chain_to_assignment: dict[str, FoldXChainAssignment],
    include_hydrogens: bool,
) -> tuple[_PDBAtom, ...]:
    atoms: list[_PDBAtom] = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 80:
            raise ProteinDNAGeometryError(
                f"prepared PDB atom line {line_number} is shorter than 80 columns"
            )
        chain_id = line[21].strip()
        assignment = chain_to_assignment.get(chain_id)
        if assignment is None:
            raise ProteinDNAGeometryError(
                f"prepared PDB chain {chain_id!r} has no verified component assignment"
            )
        try:
            serial = int(line[6:11])
            residue_number = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            occupancy = float(line[54:60])
        except ValueError as exc:
            raise ProteinDNAGeometryError(
                f"prepared PDB atom line {line_number} has invalid numeric fields"
            ) from exc
        if not all(math.isfinite(value) for value in (x, y, z, occupancy)):
            raise ProteinDNAGeometryError(
                f"prepared PDB atom line {line_number} contains non-finite values"
            )
        if not 0 <= occupancy <= 1:
            raise ProteinDNAGeometryError(
                f"prepared PDB atom line {line_number} has occupancy outside 0-1"
            )
        atom_name = line[12:16].strip().upper()
        element = line[76:78].strip().upper() or _infer_element(atom_name)
        if not include_hydrogens and element in {"H", "D"}:
            continue
        insertion = line[26].strip() or None
        atoms.append(
            _PDBAtom(
                serial=serial,
                atom_name=atom_name,
                residue_name=line[17:20].strip().upper(),
                chain_id=chain_id,
                residue_number=residue_number,
                insertion_code=insertion,
                x=x,
                y=y,
                z=z,
                occupancy=occupancy,
                element=element,
                assembly_component_id=assignment.assembly_component_id,
                polymer_type=assignment.polymer_type,
            )
        )
    if len({atom.serial for atom in atoms}) != len(atoms):
        raise ProteinDNAGeometryError("prepared PDB atom serial numbers are not unique")
    return tuple(atoms)


def _infer_element(atom_name: str) -> str:
    stripped = atom_name.lstrip("0123456789")
    if not stripped:
        return "X"
    return stripped[0].upper()


def _build_grid(
    atoms: tuple[_PDBAtom, ...],
    cell_size: float,
) -> dict[tuple[int, int, int], tuple[_PDBAtom, ...]]:
    mutable: dict[tuple[int, int, int], list[_PDBAtom]] = defaultdict(list)
    for atom in atoms:
        mutable[_grid_cell(atom.x, atom.y, atom.z, cell_size)].append(atom)
    return {
        key: tuple(sorted(value, key=lambda item: item.serial))
        for key, value in mutable.items()
    }


def _grid_cell(x: float, y: float, z: float, cell_size: float) -> tuple[int, int, int]:
    return (
        math.floor(x / cell_size),
        math.floor(y / cell_size),
        math.floor(z / cell_size),
    )


def _nearby_atoms(
    atom: _PDBAtom,
    grid: dict[tuple[int, int, int], tuple[_PDBAtom, ...]],
    cell_size: float,
) -> tuple[_PDBAtom, ...]:
    origin = _grid_cell(atom.x, atom.y, atom.z, cell_size)
    candidates: list[_PDBAtom] = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                candidates.extend(
                    grid.get((origin[0] + dx, origin[1] + dy, origin[2] + dz), ())
                )
    return tuple(candidates)


def _distance(first: _PDBAtom, second: _PDBAtom) -> float:
    return math.sqrt(
        (first.x - second.x) ** 2
        + (first.y - second.y) ** 2
        + (first.z - second.z) ** 2
    )


def _update_minimum(
    accumulator: _ResidueAccumulator,
    distance: float,
    nucleotide_id: str,
) -> None:
    if accumulator.minimum_distance is None or distance < accumulator.minimum_distance:
        accumulator.minimum_distance = distance
        accumulator.nearest_nucleotide_id = nucleotide_id
    elif distance == accumulator.minimum_distance:
        if (
            accumulator.nearest_nucleotide_id is None
            or nucleotide_id < accumulator.nearest_nucleotide_id
        ):
            accumulator.nearest_nucleotide_id = nucleotide_id


def _update_nucleotide_minimum(
    accumulator: _NucleotideAccumulator,
    distance: float,
) -> None:
    if accumulator.minimum_distance is None or distance < accumulator.minimum_distance:
        accumulator.minimum_distance = distance


def _exact_residue_minimum(
    protein_atoms: list[_PDBAtom],
    dna_atoms: tuple[_PDBAtom, ...],
    nucleotide_id_by_key: dict[tuple[str, int, str | None, str], str],
) -> tuple[float, str]:
    best_distance = math.inf
    best_nucleotide_id: str | None = None
    for protein_atom in protein_atoms:
        for dna_atom in dna_atoms:
            distance = _distance(protein_atom, dna_atom)
            nucleotide_id = nucleotide_id_by_key[dna_atom.residue_key]
            if distance < best_distance or (
                distance == best_distance
                and (best_nucleotide_id is None or nucleotide_id < best_nucleotide_id)
            ):
                best_distance = distance
                best_nucleotide_id = nucleotide_id
    if best_nucleotide_id is None or not math.isfinite(best_distance):
        raise ProteinDNAGeometryError(
            "could not compute the required residue's exact DNA distance"
        )
    return best_distance, best_nucleotide_id


def _residue_summary(
    key: tuple[str, int, str | None, str],
    exported: ExportedResidue,
    accumulator: _ResidueAccumulator,
    *,
    required: bool,
    parameters: ProteinDNAGeometryParameters,
) -> ResidueContactSummary:
    pairs = tuple(accumulator.direct_pairs)
    if accumulator.minimum_distance is None:
        status = ResidueDistanceStatus.GREATER_THAN_CUTOFF
        proximity = ResidueProximityClass.DISTAL
        minimum = None
        lower = parameters.nearby_cutoff_angstrom
    else:
        status = ResidueDistanceStatus.EXACT
        minimum = accumulator.minimum_distance
        lower = None
        proximity = (
            ResidueProximityClass.DIRECT
            if minimum <= parameters.direct_contact_cutoff_angstrom
            else (
                ResidueProximityClass.NEARBY
                if minimum <= parameters.nearby_cutoff_angstrom
                else ResidueProximityClass.DISTAL
            )
        )
    region_counts = _region_counts(pairs)
    return ResidueContactSummary(
        target_component_id=exported.assembly_component_id,
        exported_residue_id=exported.exported_residue_id,
        protein_chain_id=key[0],
        protein_residue_number=key[1],
        protein_insertion_code=key[2],
        protein_residue_name=key[3],
        protein_accession=(
            exported.protein_accession.display
            if exported.protein_accession is not None
            else None
        ),
        reference_position=exported.reference_position,
        reference_amino_acid=exported.reference_amino_acid,
        required_residue=required,
        distance_status=status,
        proximity_class=proximity,
        minimum_distance_angstrom=minimum,
        distance_lower_bound_angstrom=lower,
        nearest_nucleotide_id=accumulator.nearest_nucleotide_id,
        direct_atom_pair_count=len(pairs),
        contacted_nucleotide_ids=tuple(
            sorted({pair.nucleotide_id for pair in pairs})
        ),
        phosphate_pair_count=region_counts[DNAAtomRegion.PHOSPHATE],
        sugar_pair_count=region_counts[DNAAtomRegion.SUGAR],
        base_pair_count=region_counts[DNAAtomRegion.BASE],
        unknown_region_pair_count=region_counts[DNAAtomRegion.UNKNOWN],
        polar_close_contact_count=sum(pair.polar_close_contact for pair in pairs),
        salt_bridge_compatible_count=sum(pair.salt_bridge_compatible for pair in pairs),
    )


def _nucleotide_summary(
    key: tuple[str, int, str | None, str],
    representative: _PDBAtom,
    nucleotide_id: str,
    accumulator: _NucleotideAccumulator,
    *,
    nearby_cutoff: float,
) -> NucleotideContactSummary:
    pairs = tuple(accumulator.direct_pairs)
    region_counts = _region_counts(pairs)
    return NucleotideContactSummary(
        nucleic_acid_component_id=representative.assembly_component_id,
        nucleotide_id=nucleotide_id,
        dna_chain_id=key[0],
        dna_residue_number=key[1],
        dna_insertion_code=key[2],
        dna_residue_name=key[3],
        minimum_distance_angstrom=accumulator.minimum_distance,
        distance_lower_bound_angstrom=(
            None if accumulator.minimum_distance is not None else nearby_cutoff
        ),
        direct_atom_pair_count=len(pairs),
        contacted_exported_residue_ids=tuple(
            sorted({pair.exported_residue_id for pair in pairs})
        ),
        phosphate_pair_count=region_counts[DNAAtomRegion.PHOSPHATE],
        sugar_pair_count=region_counts[DNAAtomRegion.SUGAR],
        base_pair_count=region_counts[DNAAtomRegion.BASE],
        unknown_region_pair_count=region_counts[DNAAtomRegion.UNKNOWN],
        polar_close_contact_count=sum(pair.polar_close_contact for pair in pairs),
        salt_bridge_compatible_count=sum(pair.salt_bridge_compatible for pair in pairs),
    )


def _region_counts(
    pairs: tuple[ProteinDNAContactPair, ...],
) -> dict[DNAAtomRegion, int]:
    counts = {region: 0 for region in DNAAtomRegion}
    for pair in pairs:
        counts[pair.dna_region] += 1
    return counts


def _is_basic_sidechain_atom(atom: _PDBAtom) -> bool:
    return atom.atom_name in _BASIC_SIDECHAIN_ATOMS.get(atom.residue_name, ())


def _format_residue_key(key: tuple[str, int, str | None, str]) -> str:
    return f"{key[0]}:{key[3]}{key[1]}{key[2] or ''}"


def _residue_sort_key(key: tuple[str, int, str | None, str]) -> tuple[object, ...]:
    return (key[0], key[1], key[2] or "", key[3])
