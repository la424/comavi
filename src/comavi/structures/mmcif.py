"""mmCIF-first source inspection for experimental and predicted structures."""

from __future__ import annotations

import gzip
import hashlib
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, TextIO

import Bio
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from ..domain import (
    Component,
    PolymerType,
    SequenceAccession,
    StructureFormat,
    StructureMethod,
    StructureProvider,
    StructureSource,
)
from ..domain.common import DomainValidationError, coerce_enum
from .errors import StructureInspectionError
from .models import (
    AssemblyDefinition,
    AssemblyGenerator,
    InspectedComponent,
    NonpolymerClass,
    ObservedResidue,
    StructureInspectionBundle,
    StructureIssue,
    StructureIssueSeverity,
)

_UNKNOWN = {"", ".", "?"}
_PROTEIN_BACKBONE = frozenset({"N", "CA", "C", "O"})
_PROTEIN_HEAVY_ATOMS: dict[str, frozenset[str]] = {
    "ALA": frozenset({"N", "CA", "C", "O", "CB"}),
    "ARG": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}),
    "ASN": frozenset({"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}),
    "ASP": frozenset({"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"}),
    "CYS": frozenset({"N", "CA", "C", "O", "CB", "SG"}),
    "GLN": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"}),
    "GLU": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}),
    "GLY": frozenset({"N", "CA", "C", "O"}),
    "HIS": frozenset({"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}),
    "ILE": frozenset({"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}),
    "LEU": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}),
    "LYS": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}),
    "MET": frozenset({"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}),
    "PHE": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}),
    "PRO": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD"}),
    "SER": frozenset({"N", "CA", "C", "O", "CB", "OG"}),
    "THR": frozenset({"N", "CA", "C", "O", "CB", "OG1", "CG2"}),
    "TRP": frozenset(
        {
            "N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1",
            "CE2", "CE3", "CZ2", "CZ3", "CH2",
        }
    ),
    "TYR": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}),
    "VAL": frozenset({"N", "CA", "C", "O", "CB", "CG1", "CG2"}),
    "SEC": frozenset({"N", "CA", "C", "O", "CB", "SE"}),
    "MSE": frozenset({"N", "CA", "C", "O", "CB", "CG", "SE", "CE"}),
}
_PROTEIN_ONE_LETTER = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "MSE": "M",
}
_DNA_ONE_LETTER = {"DA": "A", "DC": "C", "DG": "G", "DT": "T", "DI": "I"}
_RNA_ONE_LETTER = {"A": "A", "C": "C", "G": "G", "U": "U", "I": "I"}
_COMMON_ION_COMPONENTS = frozenset(
    {
        "AL", "BA", "BR", "CA", "CD", "CL", "CO", "CS", "CU",
        "F", "FE", "HG", "I", "K", "LI", "MG", "MN", "NA",
        "NI", "PB", "RB", "SR", "YB", "ZN",
    }
)


def inspect_mmcif(
    path: str | Path,
    *,
    provider: StructureProvider | str | None = None,
    method: StructureMethod | str | None = None,
    accession: str | None = None,
    assembly_id: str | None = None,
    model_number: int | None = None,
) -> StructureInspectionBundle:
    """Inspect one mmCIF or gzipped mmCIF source without changing coordinates."""

    source_path = Path(path)
    if not source_path.is_file():
        raise StructureInspectionError(f"structure file does not exist: {source_path}")
    if not _looks_like_mmcif(source_path):
        raise StructureInspectionError(
            "PR-03 structure inspection accepts .cif, .mmcif, .cif.gz, or .mmcif.gz"
        )
    source_sha = _sha256_file(source_path)
    try:
        with _open_text(source_path) as handle:
            raw: dict[str, Any] = dict(MMCIF2Dict(handle))
    except (OSError, ValueError, IndexError) as exc:
        raise StructureInspectionError(
            f"could not parse mmCIF source {source_path.name}: {exc}"
        ) from exc

    issues: list[StructureIssue] = []
    parsed_method = _coerce_method(method) if method is not None else _detect_method(raw)
    parsed_accession = _clean(accession) or _scalar(raw, "_entry.id")
    parsed_provider = _coerce_provider(provider, parsed_accession, parsed_method)
    resolution = _extract_resolution(raw, parsed_method)
    assemblies = _parse_assemblies(raw, source_path.name, issues)
    selected_assembly = _select_assembly(
        assemblies, assembly_id, source_path.name, issues
    )
    selected_model = _select_model(raw, model_number, source_path.name, issues)

    source = StructureSource(
        provider=parsed_provider,
        method=parsed_method,
        source_format=StructureFormat.MMCIF,
        source_sha256=source_sha,
        accession=parsed_accession,
        biological_assembly_id=selected_assembly,
        model_id=str(selected_model),
        global_resolution_angstrom=resolution,
    )
    if parsed_method is StructureMethod.OTHER:
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.WARNING,
                code="unrecognized_structure_method",
                message=(
                    "the structure method was not recognized from `_exptl.method`; "
                    "supply --method before method-specific quality interpretation"
                ),
                source_name=source_path.name,
            )
        )
    if parsed_method in {StructureMethod.CRYO_EM, StructureMethod.X_RAY} and (
        resolution is None
    ):
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.WARNING,
                code="global_resolution_unavailable",
                message=(
                    f"no positive global resolution was found for {parsed_method.value}"
                ),
                source_name=source_path.name,
            )
        )
    if selected_assembly is not None:
        selected_definition = next(
            item for item in assemblies if item.assembly_id == selected_assembly
        )
        if not selected_definition.generators:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="selected_assembly_has_no_generators",
                    message=(
                        f"assembly {selected_assembly} has no `_pdbx_struct_assembly_gen` "
                        "records, so component membership cannot be established"
                    ),
                    source_name=source_path.name,
                )
            )

    entity_descriptions = _entity_descriptions(raw)
    polymer_rows = _polymer_entities(raw)
    struct_asym = _struct_asym_rows(raw)
    if not struct_asym:
        raise StructureInspectionError("mmCIF is missing `_struct_asym` component data")
    author_chains = _author_chain_map(raw, selected_model)
    references = _entity_accessions(raw, source_path.name, issues)
    gene_aliases = _entity_genes(raw, source_path.name, issues)
    nonpoly_monomers = _nonpolymer_monomers(raw)

    atom_groups, atom_counts = _collect_residue_atoms(
        raw, selected_model, source_path.name, issues
    )
    selected_asym_ids = _selected_asym_ids(assemblies, selected_assembly)
    entity_copy_totals: dict[str, int] = defaultdict(int)
    for _, entity_id in struct_asym:
        entity_copy_totals[entity_id] += 1
    entity_copy_seen: dict[str, int] = defaultdict(int)

    components: list[InspectedComponent] = []
    component_by_asym: dict[str, Component] = {}
    for asym_id, entity_id in struct_asym:
        entity_copy_seen[entity_id] += 1
        copy_index = entity_copy_seen[entity_id]
        polymer_type = _classify_polymer(
            polymer_rows.get(entity_id, {}).get("type"),
            raw_entity_type=_entity_type(raw, entity_id),
        )
        description = entity_descriptions.get(entity_id)
        label = description or f"entity_{entity_id}"
        if entity_copy_totals[entity_id] > 1:
            label = f"{label}#{copy_index}"
        chain_ids = tuple(sorted(author_chains.get(asym_id, set())))
        author_chain = chain_ids[0] if len(chain_ids) == 1 else None
        if len(chain_ids) > 1:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="ambiguous_author_chain_mapping",
                    message=(
                        f"label asym {asym_id} maps to multiple author chain IDs: "
                        + ", ".join(chain_ids)
                    ),
                    source_name=source_path.name,
                    source_asym_id=asym_id,
                    entity_id=entity_id,
                )
            )
        accession_record = references.get(entity_id)
        component = Component(
            structure_id=source.structure_id,
            polymer_type=polymer_type,
            source_asym_id=asym_id,
            copy_index=copy_index,
            label=label,
            author_chain_id=author_chain,
            entity_id=entity_id,
            gene=(
                gene_aliases[entity_id][0]
                if len(gene_aliases.get(entity_id, ())) == 1
                else None
            ),
            sequence_accession=(
                SequenceAccession(accession_record)
                if accession_record is not None
                else None
            ),
        )
        component_by_asym[asym_id] = component
        modeled_count = sum(1 for key in atom_groups if key[0] == asym_id)
        monomer = nonpoly_monomers.get(asym_id)
        nonpolymer_class = (
            _classify_nonpolymer(monomer, description)
            if polymer_type is PolymerType.NONPOLYMER
            else None
        )
        retention = _default_retention(polymer_type, nonpolymer_class)
        in_assembly = (
            asym_id in selected_asym_ids if selected_asym_ids is not None else None
        )
        components.append(
            InspectedComponent(
                component=component,
                entity_description=description,
                polymer_sequence=polymer_rows.get(entity_id, {}).get("sequence"),
                atom_count=atom_counts.get(asym_id, 0),
                modeled_residue_count=modeled_count,
                in_selected_assembly=in_assembly,
                author_chain_ids=chain_ids,
                gene_aliases=gene_aliases.get(entity_id, ()),
                chemical_component_id=monomer,
                nonpolymer_class=nonpolymer_class,
                retention_default=retention,
            )
        )
        if atom_counts.get(asym_id, 0) == 0:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="component_without_selected_model_atoms",
                    message=(
                        f"component {asym_id} has no atoms in model {selected_model}"
                    ),
                    source_name=source_path.name,
                    source_asym_id=asym_id,
                    entity_id=entity_id,
                )
            )

    residues: list[ObservedResidue] = []
    for key, atoms in sorted(atom_groups.items(), key=_residue_sort_key):
        asym_id, label_seq_id, author_seq_id, insertion, residue_name = key
        component = component_by_asym.get(asym_id)
        if component is None:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="atom_site_unknown_asym_id",
                    message=(
                        f"atom_site references label asym {asym_id}, which is absent "
                        "from `_struct_asym`"
                    ),
                    source_name=source_path.name,
                    source_asym_id=asym_id,
                )
            )
            continue
        residues.append(
            _build_observed_residue(
                component,
                residue_name,
                label_seq_id,
                author_seq_id,
                insertion,
                selected_model,
                atoms,
            )
        )

    known_asym = set(component_by_asym)
    for assembly in assemblies:
        for asym_id_value in assembly.asym_ids:
            if asym_id_value not in known_asym:
                issues.append(
                    StructureIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="assembly_references_unknown_asym_id",
                        message=(
                            f"assembly {assembly.assembly_id} references unknown label "
                            f"asym ID {asym_id_value}"
                        ),
                        source_name=source_path.name,
                        source_asym_id=asym_id_value,
                    )
                )
    if selected_assembly is not None:
        selected_definition = next(
            item for item in assemblies if item.assembly_id == selected_assembly
        )
        if selected_definition.requires_coordinate_expansion:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="assembly_coordinate_expansion_required",
                    message=(
                        f"assembly {selected_assembly} uses non-identity or multiple "
                        "operators; PR-03 inventories the deposited coordinates but "
                        "cannot treat them as the selected biological assembly "
                        "until transformed copies are generated"
                    ),
                    source_name=source_path.name,
                )
            )

    return StructureInspectionBundle(
        source_name=source_path.name,
        source_sha256=source_sha,
        structure_source=source,
        selected_model_number=selected_model,
        selected_assembly_id=selected_assembly,
        assemblies=tuple(assemblies),
        components=tuple(components),
        residues=tuple(residues),
        issues=tuple(issues),
        parser_name="Bio.PDB.MMCIF2Dict",
        parser_version=Bio.__version__,
    )


def _looks_like_mmcif(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith((".cif", ".mmcif", ".cif.gz", ".mmcif.gz"))


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _values(raw: dict[str, Any], key: str) -> list[str]:
    value = raw.get(key, [])
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def _clean(value: object | None) -> str | None:
    if value is None:
        return None
    cleaned = str(value).strip()
    return None if cleaned in _UNKNOWN else cleaned


def _scalar(raw: dict[str, Any], key: str) -> str | None:
    values = _values(raw, key)
    return _clean(values[0]) if values else None


def _column(raw: dict[str, Any], key: str, length: int) -> list[str | None]:
    values = [_clean(value) for value in _values(raw, key)]
    if not values:
        return [None] * length
    if len(values) == length:
        return values
    if len(values) == 1 and length > 1:
        return values * length
    raise StructureInspectionError(
        f"mmCIF column {key} has {len(values)} values; expected {length}"
    )


def _parse_int(value: str | None) -> int | None:
    if value is None:
        return None
    try:
        return int(value)
    except ValueError:
        return None


def _parse_float(value: str | None) -> float | None:
    if value is None:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if parsed == parsed else None


def _coerce_method(value: StructureMethod | str) -> StructureMethod:
    try:
        return coerce_enum(value, StructureMethod, "method")
    except DomainValidationError as exc:
        raise StructureInspectionError(str(exc)) from exc


def _detect_method(raw: dict[str, Any]) -> StructureMethod:
    methods = " ".join(value.upper() for value in _values(raw, "_exptl.method"))
    if "ELECTRON MICROSCOPY" in methods or "CRYO" in methods:
        return StructureMethod.CRYO_EM
    if "X-RAY" in methods or "NEUTRON DIFFRACTION" in methods:
        return StructureMethod.X_RAY
    if "NMR" in methods:
        return StructureMethod.NMR
    if "INTEGRATIVE" in methods or "HYBRID" in methods:
        return StructureMethod.INTEGRATIVE
    return StructureMethod.OTHER


def _coerce_provider(
    value: StructureProvider | str | None,
    accession: str | None,
    method: StructureMethod,
) -> StructureProvider:
    if value not in (None, "auto"):
        try:
            return coerce_enum(value, StructureProvider, "provider")
        except DomainValidationError as exc:
            raise StructureInspectionError(str(exc)) from exc
    if accession and re.fullmatch(r"[0-9][A-Za-z0-9]{3}", accession):
        if method in {
            StructureMethod.CRYO_EM,
            StructureMethod.X_RAY,
            StructureMethod.NMR,
            StructureMethod.INTEGRATIVE,
        }:
            return StructureProvider.PDB
    return StructureProvider.USER_UPLOAD


def _extract_resolution(
    raw: dict[str, Any], method: StructureMethod
) -> float | None:
    keys = (
        ("_em_3d_reconstruction.resolution",)
        if method is StructureMethod.CRYO_EM
        else (
            "_refine.ls_d_res_high",
            "_reflns.d_resolution_high",
            "_refine_hist.d_res_high",
        )
    )
    for key in keys:
        parsed = [_parse_float(_clean(value)) for value in _values(raw, key)]
        positive = [value for value in parsed if value is not None and value > 0]
        if positive:
            return min(positive)
    return None


def _parse_assemblies(
    raw: dict[str, Any], source_name: str, issues: list[StructureIssue]
) -> list[AssemblyDefinition]:
    ids = [_clean(value) for value in _values(raw, "_pdbx_struct_assembly.id")]
    ids = [value for value in ids if value is not None]
    details = _column(raw, "_pdbx_struct_assembly.details", len(ids)) if ids else []
    methods = (
        _column(raw, "_pdbx_struct_assembly.method_details", len(ids)) if ids else []
    )
    oligomeric = (
        _column(raw, "_pdbx_struct_assembly.oligomeric_details", len(ids))
        if ids
        else []
    )
    counts = (
        _column(raw, "_pdbx_struct_assembly.oligomeric_count", len(ids))
        if ids
        else []
    )
    generator_map: dict[str, list[AssemblyGenerator]] = defaultdict(list)
    gen_ids = [
        _clean(value)
        for value in _values(raw, "_pdbx_struct_assembly_gen.assembly_id")
    ]
    gen_ids = [value for value in gen_ids if value is not None]
    if gen_ids:
        expressions = _column(
            raw, "_pdbx_struct_assembly_gen.oper_expression", len(gen_ids)
        )
        asym_lists = _column(
            raw, "_pdbx_struct_assembly_gen.asym_id_list", len(gen_ids)
        )
        operators = _operator_identity_map(raw)
        for gen_id, expression, asym_list in zip(
            gen_ids, expressions, asym_lists, strict=True
        ):
            if expression is None or asym_list is None:
                issues.append(
                    StructureIssue(
                        severity=StructureIssueSeverity.ERROR,
                        code="incomplete_assembly_generator",
                        message=(
                            f"assembly {gen_id} has an incomplete generation record"
                        ),
                        source_name=source_name,
                    )
                )
                continue
            asym_ids = tuple(
                item.strip() for item in asym_list.split(",") if item.strip()
            )
            generator_map[gen_id].append(
                AssemblyGenerator(
                    assembly_id=gen_id,
                    operator_expression=expression,
                    asym_ids=asym_ids,
                    requires_coordinate_expansion=(
                        not _is_identity_operator_expression(expression, operators)
                    ),
                )
            )
    for gen_id in generator_map:
        if gen_id not in ids:
            ids.append(gen_id)
            details.append(None)
            methods.append(None)
            oligomeric.append(None)
            counts.append(None)
    return [
        AssemblyDefinition(
            assembly_id=assembly_id,
            details=details[index],
            method_details=methods[index],
            oligomeric_details=oligomeric[index],
            oligomeric_count=_parse_int(counts[index]),
            generators=tuple(generator_map.get(assembly_id, ())),
        )
        for index, assembly_id in enumerate(ids)
    ]


def _operator_identity_map(raw: dict[str, Any]) -> dict[str, bool]:
    ids = [_clean(value) for value in _values(raw, "_pdbx_struct_oper_list.id")]
    ids = [value for value in ids if value is not None]
    if not ids:
        return {}
    names = [
        f"_pdbx_struct_oper_list.matrix[{row}][{column}]"
        for row in range(1, 4)
        for column in range(1, 4)
    ] + [f"_pdbx_struct_oper_list.vector[{row}]" for row in range(1, 4)]
    columns = {name: _column(raw, name, len(ids)) for name in names}
    result: dict[str, bool] = {}
    for index, operator_id in enumerate(ids):
        matrix = [
            _parse_float(columns[name][index])
            for name in names[:9]
        ]
        vector = [
            _parse_float(columns[name][index])
            for name in names[9:]
        ]
        expected = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
        result[operator_id] = (
            all(value is not None for value in matrix + vector)
            and all(abs(value - target) < 1e-6 for value, target in zip(matrix, expected))
            and all(abs(value) < 1e-6 for value in vector if value is not None)
        )
    return result


def _is_identity_operator_expression(
    expression: str, operators: dict[str, bool]
) -> bool:
    cleaned = expression.replace(" ", "")
    match = re.fullmatch(r"\(?([A-Za-z0-9_.]+)\)?", cleaned)
    if match is None:
        return False
    operator_id = match.group(1)
    if operator_id in operators:
        return operators[operator_id]
    return operator_id == "1"


def _select_assembly(
    assemblies: list[AssemblyDefinition],
    requested: str | None,
    source_name: str,
    issues: list[StructureIssue],
) -> str | None:
    requested_clean = _clean(requested)
    ids = [item.assembly_id for item in assemblies]
    if requested_clean is not None:
        if requested_clean not in ids:
            raise StructureInspectionError(
                f"requested assembly {requested_clean!r} is absent; available: {ids}"
            )
        return requested_clean
    if len(ids) == 1:
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.INFO,
                code="single_assembly_selected_automatically",
                message=f"selected the only declared biological assembly: {ids[0]}",
                source_name=source_name,
            )
        )
        return ids[0]
    if len(ids) > 1:
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.ERROR,
                code="assembly_selection_required",
                message=(
                    "multiple biological assemblies are declared; select one "
                    "explicitly with --assembly"
                ),
                source_name=source_name,
            )
        )
    else:
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.WARNING,
                code="no_biological_assembly_metadata",
                message="the mmCIF source declares no biological assembly",
                source_name=source_name,
            )
        )
    return None


def _select_model(
    raw: dict[str, Any],
    requested: int | None,
    source_name: str,
    issues: list[StructureIssue],
) -> int:
    values = [_parse_int(_clean(value)) for value in _values(raw, "_atom_site.pdbx_PDB_model_num")]
    models = sorted({value for value in values if value is not None}) or [1]
    if requested is not None:
        if requested <= 0:
            raise StructureInspectionError("model number must be positive")
        if requested not in models:
            raise StructureInspectionError(
                f"requested model {requested} is absent; available: {models}"
            )
        return requested
    if len(models) > 1:
        issues.append(
            StructureIssue(
                severity=StructureIssueSeverity.WARNING,
                code="first_model_selected",
                message=(
                    f"models {models} are present; selected the first model {models[0]}"
                ),
                source_name=source_name,
            )
        )
    return models[0]


def _entity_descriptions(raw: dict[str, Any]) -> dict[str, str]:
    ids = [_clean(value) for value in _values(raw, "_entity.id")]
    ids = [value for value in ids if value is not None]
    descriptions = _column(raw, "_entity.pdbx_description", len(ids)) if ids else []
    return {
        entity_id: description
        for entity_id, description in zip(ids, descriptions, strict=True)
        if description is not None
    }


def _entity_type(raw: dict[str, Any], entity_id: str) -> str | None:
    ids = [_clean(value) for value in _values(raw, "_entity.id")]
    types = _column(raw, "_entity.type", len(ids)) if ids else []
    for current_id, current_type in zip(ids, types, strict=True):
        if current_id == entity_id:
            return current_type
    return None


def _polymer_entities(raw: dict[str, Any]) -> dict[str, dict[str, str | None]]:
    ids = [_clean(value) for value in _values(raw, "_entity_poly.entity_id")]
    ids = [value for value in ids if value is not None]
    types = _column(raw, "_entity_poly.type", len(ids)) if ids else []
    sequences = (
        _column(raw, "_entity_poly.pdbx_seq_one_letter_code_can", len(ids))
        if ids
        else []
    )
    return {
        entity_id: {"type": polymer_type, "sequence": sequence}
        for entity_id, polymer_type, sequence in zip(
            ids, types, sequences, strict=True
        )
    }


def _struct_asym_rows(raw: dict[str, Any]) -> list[tuple[str, str]]:
    ids = [_clean(value) for value in _values(raw, "_struct_asym.id")]
    entity_ids = [_clean(value) for value in _values(raw, "_struct_asym.entity_id")]
    if not ids and not entity_ids:
        return []
    if len(ids) != len(entity_ids):
        raise StructureInspectionError("inconsistent `_struct_asym` columns")
    return [
        (asym, entity)
        for asym, entity in zip(ids, entity_ids, strict=True)
        if asym is not None and entity is not None
    ]


def _author_chain_map(raw: dict[str, Any], model_number: int) -> dict[str, set[str]]:
    asym_ids = [_clean(value) for value in _values(raw, "_atom_site.label_asym_id")]
    author_ids = [_clean(value) for value in _values(raw, "_atom_site.auth_asym_id")]
    length = max(len(asym_ids), len(author_ids))
    if length == 0:
        return {}
    asym_ids = _column(raw, "_atom_site.label_asym_id", length)
    author_ids = _column(raw, "_atom_site.auth_asym_id", length)
    models = _column(raw, "_atom_site.pdbx_PDB_model_num", length)
    result: dict[str, set[str]] = defaultdict(set)
    for asym_id, author_id, model in zip(asym_ids, author_ids, models, strict=True):
        parsed_model = _parse_int(model) or 1
        if parsed_model != model_number or asym_id is None or author_id is None:
            continue
        result[asym_id].add(author_id)
    return result


def _entity_accessions(
    raw: dict[str, Any], source_name: str, issues: list[StructureIssue]
) -> dict[str, str]:
    entity_ids = [_clean(value) for value in _values(raw, "_struct_ref.entity_id")]
    entity_ids = [value for value in entity_ids if value is not None]
    if not entity_ids:
        return {}
    db_names = _column(raw, "_struct_ref.db_name", len(entity_ids))
    accessions = _column(raw, "_struct_ref.pdbx_db_accession", len(entity_ids))
    by_entity: dict[str, set[str]] = defaultdict(set)
    for entity_id, db_name, accession in zip(
        entity_ids, db_names, accessions, strict=True
    ):
        if db_name and db_name.upper() in {"UNP", "UNIPROT"} and accession:
            by_entity[entity_id].add(accession)
    result: dict[str, str] = {}
    for entity_id, values in by_entity.items():
        if len(values) == 1:
            result[entity_id] = next(iter(values))
        else:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="multiple_reference_accessions",
                    message=(
                        f"entity {entity_id} has multiple UniProt accessions: "
                        + ", ".join(sorted(values))
                    ),
                    source_name=source_name,
                    entity_id=entity_id,
                )
            )
    return result


def _entity_genes(
    raw: dict[str, Any], source_name: str, issues: list[StructureIssue]
) -> dict[str, tuple[str, ...]]:
    """Preserve every deposited gene alias without guessing a canonical symbol."""

    candidates: dict[str, set[str]] = defaultdict(set)
    for prefix in ("_entity_src_gen", "_entity_src_nat"):
        ids = [_clean(value) for value in _values(raw, f"{prefix}.entity_id")]
        ids = [value for value in ids if value is not None]
        if not ids:
            continue
        genes = _column(raw, f"{prefix}.pdbx_gene_src_gene", len(ids))
        for entity_id, gene_value in zip(ids, genes, strict=True):
            if gene_value:
                for gene in re.split(r"[,;/]", gene_value):
                    if gene.strip():
                        candidates[entity_id].add(gene.strip().upper())
    result = {
        entity_id: tuple(sorted(genes))
        for entity_id, genes in candidates.items()
        if genes
    }
    for entity_id, genes in result.items():
        if len(genes) > 1:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.INFO,
                    code="multiple_gene_aliases_preserved",
                    message=(
                        f"entity {entity_id} has multiple deposited gene aliases; "
                        "all aliases were preserved and no canonical symbol was "
                        "guessed: " + ", ".join(genes)
                    ),
                    source_name=source_name,
                    entity_id=entity_id,
                )
            )
    return result


def _nonpolymer_monomers(raw: dict[str, Any]) -> dict[str, str]:
    asym_ids = [_clean(value) for value in _values(raw, "_pdbx_nonpoly_scheme.asym_id")]
    asym_ids = [value for value in asym_ids if value is not None]
    monomers = _column(raw, "_pdbx_nonpoly_scheme.mon_id", len(asym_ids)) if asym_ids else []
    return {
        asym_id: monomer.upper()
        for asym_id, monomer in zip(asym_ids, monomers, strict=True)
        if monomer is not None
    }


def _classify_polymer(
    polymer_type: str | None, *, raw_entity_type: str | None
) -> PolymerType:
    cleaned = (polymer_type or "").lower()
    if "polypeptide" in cleaned:
        return PolymerType.PROTEIN
    if "polydeoxyribonucleotide/polyribonucleotide" in cleaned:
        return PolymerType.DNA_RNA_HYBRID
    if "polydeoxyribonucleotide" in cleaned:
        return PolymerType.DNA
    if "polyribonucleotide" in cleaned:
        return PolymerType.RNA
    if raw_entity_type and raw_entity_type.lower() == "non-polymer":
        return PolymerType.NONPOLYMER
    if polymer_type:
        return PolymerType.OTHER_POLYMER
    return PolymerType.NONPOLYMER


def _classify_nonpolymer(
    monomer: str | None,
    description: str | None,
) -> NonpolymerClass:
    component_id = (monomer or "").upper()
    text = (description or "").lower()
    if component_id in {"HOH", "DOD"} or "water" in text:
        return NonpolymerClass.WATER
    if component_id in _COMMON_ION_COMPONENTS or " ion" in f" {text}":
        return NonpolymerClass.ION
    if component_id:
        return NonpolymerClass.LIGAND
    return NonpolymerClass.OTHER


def _default_retention(
    polymer_type: PolymerType,
    nonpolymer_class: NonpolymerClass | None,
) -> str:
    if polymer_type is not PolymerType.NONPOLYMER:
        return "retain"
    if nonpolymer_class is NonpolymerClass.WATER:
        return "drop_water_by_default"
    if nonpolymer_class is NonpolymerClass.ION:
        return "review_ion_or_cofactor"
    if nonpolymer_class is NonpolymerClass.LIGAND:
        return "review_ligand_or_cofactor"
    return "review_nonpolymer"


def _selected_asym_ids(
    assemblies: list[AssemblyDefinition], selected: str | None
) -> set[str] | None:
    if selected is None:
        return None
    for assembly in assemblies:
        if assembly.assembly_id == selected:
            return set(assembly.asym_ids)
    return None


def _collect_residue_atoms(
    raw: dict[str, Any],
    model_number: int,
    source_name: str,
    issues: list[StructureIssue],
) -> tuple[
    dict[
        tuple[str, int | None, int | None, str | None, str],
        list[dict[str, object]],
    ],
    dict[str, int],
]:
    asym_values = _values(raw, "_atom_site.label_asym_id")
    if not asym_values:
        raise StructureInspectionError("mmCIF contains no `_atom_site` records")
    length = len(asym_values)
    columns = {
        "asym": _column(raw, "_atom_site.label_asym_id", length),
        "label_seq": _column(raw, "_atom_site.label_seq_id", length),
        "auth_seq": _column(raw, "_atom_site.auth_seq_id", length),
        "ins": _column(raw, "_atom_site.pdbx_PDB_ins_code", length),
        "residue": _column(raw, "_atom_site.label_comp_id", length),
        "atom": _column(raw, "_atom_site.label_atom_id", length),
        "alt": _column(raw, "_atom_site.label_alt_id", length),
        "occupancy": _column(raw, "_atom_site.occupancy", length),
        "model": _column(raw, "_atom_site.pdbx_PDB_model_num", length),
        "element": _column(raw, "_atom_site.type_symbol", length),
    }
    groups: dict[
        tuple[str, int | None, int | None, str | None, str],
        list[dict[str, object]],
    ] = defaultdict(list)
    atom_counts: dict[str, int] = defaultdict(int)
    for index in range(length):
        row_model = _parse_int(columns["model"][index]) or 1
        if row_model != model_number:
            continue
        asym_id = columns["asym"][index]
        residue_name = columns["residue"][index]
        atom_name = columns["atom"][index]
        if asym_id is None or residue_name is None or atom_name is None:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="incomplete_atom_site_identity",
                    message=f"atom_site row {index + 1} lacks asym, residue, or atom ID",
                    source_name=source_name,
                    source_asym_id=asym_id,
                )
            )
            continue
        label_seq = _parse_int(columns["label_seq"][index])
        author_seq = _parse_int(columns["auth_seq"][index])
        insertion = columns["ins"][index]
        if label_seq is None and author_seq is None:
            issues.append(
                StructureIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="residue_number_missing",
                    message=(
                        f"atom_site row {index + 1} has no usable label or author "
                        "residue number"
                    ),
                    source_name=source_name,
                    source_asym_id=asym_id,
                    residue_label=residue_name,
                )
            )
            continue
        key = (asym_id, label_seq, author_seq, insertion, residue_name.upper())
        groups[key].append(
            {
                "atom": atom_name.upper(),
                "alt": columns["alt"][index],
                "occupancy": _parse_float(columns["occupancy"][index]),
                "element": (columns["element"][index] or "").upper(),
            }
        )
        atom_counts[asym_id] += 1
    return groups, atom_counts


def _build_observed_residue(
    component: Component,
    residue_name: str,
    label_seq_id: int | None,
    author_seq_id: int | None,
    insertion: str | None,
    model_number: int,
    atoms: list[dict[str, object]],
) -> ObservedResidue:
    best_by_name: dict[str, dict[str, object]] = {}
    altlocs: set[str] = set()
    for atom in atoms:
        name = str(atom["atom"])
        occupancy = atom.get("occupancy")
        alt = atom.get("alt")
        if alt:
            altlocs.add(str(alt))
        previous = best_by_name.get(name)
        previous_occ = previous.get("occupancy") if previous else None
        if previous is None or _occupancy_rank(occupancy) > _occupancy_rank(previous_occ):
            best_by_name[name] = atom
    atom_names = tuple(sorted(best_by_name))
    occupancies = [
        float(atom["occupancy"])
        for atom in best_by_name.values()
        if atom.get("occupancy") is not None
    ]
    mean_occupancy = sum(occupancies) / len(occupancies) if occupancies else None
    minimum_occupancy = min(occupancies) if occupancies else None
    residue_name = residue_name.upper()
    flags: list[str] = []
    backbone_complete: bool | None = None
    sidechain_complete: bool | None = None
    one_letter: str | None = None
    if component.polymer_type is PolymerType.PROTEIN:
        present = set(atom_names)
        backbone_complete = _PROTEIN_BACKBONE.issubset(present)
        expected = _PROTEIN_HEAVY_ATOMS.get(residue_name)
        sidechain_complete = expected.issubset(present) if expected else None
        one_letter = _PROTEIN_ONE_LETTER.get(residue_name)
        if not backbone_complete:
            flags.append("missing_backbone_atoms")
        if expected is None:
            flags.append("unrecognized_protein_residue")
        elif not sidechain_complete:
            missing = sorted(expected - present)
            flags.append("missing_heavy_atoms:" + ",".join(missing))
    elif component.polymer_type is PolymerType.DNA:
        one_letter = _DNA_ONE_LETTER.get(residue_name)
    elif component.polymer_type is PolymerType.RNA:
        one_letter = _RNA_ONE_LETTER.get(residue_name)
    if altlocs:
        flags.append("alternate_locations")
    if minimum_occupancy is not None and minimum_occupancy < 0.99:
        flags.append("partial_occupancy")
    return ObservedResidue(
        component_id=component.component_id,
        source_asym_id=component.source_asym_id,
        polymer_type=component.polymer_type,
        residue_name=residue_name,
        label_seq_id=label_seq_id,
        author_seq_id=author_seq_id,
        insertion_code=insertion,
        model_number=model_number,
        atom_names=atom_names,
        altloc_ids=tuple(sorted(altlocs)),
        mean_occupancy=mean_occupancy,
        minimum_occupancy=minimum_occupancy,
        backbone_complete=backbone_complete,
        sidechain_complete=sidechain_complete,
        one_letter_code=one_letter,
        quality_flags=tuple(flags),
    )


def _occupancy_rank(value: object) -> float:
    return float(value) if value is not None else -1.0


def _residue_sort_key(
    item: tuple[
        tuple[str, int | None, int | None, str | None, str],
        list[dict[str, object]],
    ]
) -> tuple[object, ...]:
    asym_id, label_seq, author_seq, insertion, residue_name = item[0]
    return (
        asym_id,
        label_seq if label_seq is not None else 10**9,
        author_seq if author_seq is not None else 10**9,
        insertion or "",
        residue_name,
    )
