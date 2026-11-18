"""Verified loading of COMAVI structure-inspection bundles.

PR-03 writes reviewable JSON/JSONL artifacts plus a cryptographic manifest.
PR-04 consumes those artifacts only after verifying the complete file set and
all recorded hashes.  This prevents a manually edited inspection directory
from silently becoming an authoritative mapping input.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

from ..domain import (
    Component,
    PolymerType,
    SequenceAccession,
    StructureFormat,
    StructureMethod,
    StructureProvider,
    StructureSource,
)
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

_EXPECTED_SCOPE = "mmcif_source_preflight_v1"
_MANIFEST_NAME = "structure_inspection_manifest.json"


def load_structure_inspection(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> StructureInspectionBundle:
    """Load a structure-inspection bundle and verify its manifest.

    Parameters
    ----------
    directory:
        Directory created by :func:`write_structure_inspection`.
    verify_hashes:
        Verify every file listed in the manifest and reject extra files.
        Disabling verification is intended only for controlled migration tools;
        scientific workflows should leave it enabled.
    """

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise StructureInspectionError(
            f"structure-inspection bundle is not a regular directory: {root}"
        )
    manifest_path = root / _MANIFEST_NAME
    manifest = _read_json_object(manifest_path)
    if manifest.get("inspection_scope") != _EXPECTED_SCOPE:
        raise StructureInspectionError(
            f"unrecognized structure-inspection scope in {manifest_path}"
        )
    if verify_hashes:
        _verify_bundle_files(root, manifest)

    source_record = _read_json_object(root / "structure_source.json")
    assembly_records = list(_read_jsonl(root / "assemblies.jsonl"))
    component_records = list(_read_jsonl(root / "components.jsonl"))
    residue_records = list(_read_jsonl(root / "observed_residues.jsonl"))
    issue_records = list(_read_jsonl(root / "structure_issues.jsonl"))
    try:
        source = _structure_source_from_record(source_record)
        assemblies = tuple(
            _assembly_from_record(record) for record in assembly_records
        )
        components = tuple(
            _inspected_component_from_record(record)
            for record in component_records
        )
        residues = tuple(
            _observed_residue_from_record(record)
            for record in residue_records
        )
        issues = tuple(
            _structure_issue_from_record(record) for record in issue_records
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise StructureInspectionError(
            f"structure-inspection records violate the v8 schema: {exc}"
        ) from exc

    summary = manifest.get("summary")
    parser = manifest.get("parser")
    source_manifest = manifest.get("source")
    if not isinstance(summary, dict):
        raise StructureInspectionError("structure manifest has no summary object")
    if not isinstance(parser, dict):
        raise StructureInspectionError("structure manifest has no parser object")
    if not isinstance(source_manifest, dict):
        raise StructureInspectionError("structure manifest has no source object")

    bundle = StructureInspectionBundle(
        source_name=_required_string(source_manifest, "name"),
        source_sha256=_required_string(source_manifest, "sha256"),
        structure_source=source,
        selected_model_number=_required_positive_int(
            summary, "selected_model_number"
        ),
        selected_assembly_id=_optional_string(
            summary.get("selected_assembly_id")
        ),
        assemblies=assemblies,
        components=components,
        residues=residues,
        issues=issues,
        parser_name=_required_string(parser, "name"),
        parser_version=_required_string(parser, "version"),
    )
    _verify_serialized_identifiers(
        source_record=source_record,
        source=source,
        component_records=component_records,
        components=components,
        residue_records=residue_records,
        residues=residues,
    )
    return bundle


def inspection_manifest_sha256(directory: str | Path) -> str:
    """Return the SHA-256 of a verified inspection manifest file."""

    path = Path(directory) / _MANIFEST_NAME
    if not path.is_file():
        raise StructureInspectionError(
            f"missing structure-inspection manifest: {path}"
        )
    return _sha256_file(path)


def _verify_bundle_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise StructureInspectionError("structure manifest has no output hash registry")
    expected = set(hashes) | {_MANIFEST_NAME}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise StructureInspectionError(
            "structure bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise StructureInspectionError(
            "structure bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise StructureInspectionError("invalid output hash registry entry")
        path = root / name
        observed = _sha256_file(path)
        if observed != expected_hash:
            raise StructureInspectionError(
                f"structure bundle file failed SHA-256 verification: {name}"
            )


def _structure_source_from_record(record: dict[str, Any]) -> StructureSource:
    source = StructureSource(
        provider=StructureProvider(_required_string(record, "provider")),
        method=StructureMethod(_required_string(record, "method")),
        source_format=StructureFormat(_required_string(record, "source_format")),
        source_sha256=_required_string(record, "source_sha256"),
        accession=_optional_string(record.get("accession")),
        biological_assembly_id=_optional_string(
            record.get("biological_assembly_id")
        ),
        model_id=_optional_string(record.get("model_id")),
        global_resolution_angstrom=_optional_float(
            record.get("global_resolution_angstrom")
        ),
    )
    _require_identifier(record, "structure_id", source.structure_id)
    return source


def _assembly_from_record(record: dict[str, Any]) -> AssemblyDefinition:
    generators_value = record.get("generators", [])
    if not isinstance(generators_value, list):
        raise StructureInspectionError("assembly generators must be a list")
    generators = tuple(
        _assembly_generator_from_record(item) for item in generators_value
    )
    return AssemblyDefinition(
        assembly_id=_required_string(record, "assembly_id"),
        details=_optional_string(record.get("details")),
        method_details=_optional_string(record.get("method_details")),
        oligomeric_details=_optional_string(record.get("oligomeric_details")),
        oligomeric_count=_optional_int(record.get("oligomeric_count")),
        generators=generators,
    )


def _assembly_generator_from_record(record: object) -> AssemblyGenerator:
    if not isinstance(record, dict):
        raise StructureInspectionError("assembly generator must be an object")
    asym_ids = _string_tuple(record.get("asym_ids"), "asym_ids")
    generator = AssemblyGenerator(
        assembly_id=_required_string(record, "assembly_id"),
        operator_expression=_required_string(record, "operator_expression"),
        asym_ids=asym_ids,
        requires_coordinate_expansion=_required_bool(
            record, "requires_coordinate_expansion"
        ),
    )
    _require_identifier(record, "generator_id", generator.generator_id)
    return generator


def _inspected_component_from_record(record: dict[str, Any]) -> InspectedComponent:
    component_value = record.get("component")
    if not isinstance(component_value, dict):
        raise StructureInspectionError("component record lacks nested component")
    accession_value = component_value.get("sequence_accession")
    accession = None
    if accession_value is not None:
        if not isinstance(accession_value, dict):
            raise StructureInspectionError("sequence_accession must be an object")
        accession = SequenceAccession(
            accession=_required_string(accession_value, "accession"),
            version=_optional_int(accession_value.get("version")),
        )
    component = Component(
        structure_id=_required_string(component_value, "structure_id"),
        polymer_type=PolymerType(
            _required_string(component_value, "polymer_type")
        ),
        source_asym_id=_required_string(component_value, "source_asym_id"),
        copy_index=_required_positive_int(component_value, "copy_index"),
        label=_required_string(component_value, "label"),
        author_chain_id=_optional_string(component_value.get("author_chain_id")),
        entity_id=_optional_string(component_value.get("entity_id")),
        gene=_optional_string(component_value.get("gene")),
        sequence_accession=accession,
    )
    _require_identifier(component_value, "component_id", component.component_id)
    nonpolymer_value = record.get("nonpolymer_class")
    return InspectedComponent(
        component=component,
        entity_description=_optional_string(record.get("entity_description")),
        polymer_sequence=_optional_string(record.get("polymer_sequence")),
        atom_count=_required_nonnegative_int(record, "atom_count"),
        modeled_residue_count=_required_nonnegative_int(
            record, "modeled_residue_count"
        ),
        in_selected_assembly=_optional_bool(record.get("in_selected_assembly")),
        author_chain_ids=_string_tuple(
            record.get("author_chain_ids", []), "author_chain_ids"
        ),
        gene_aliases=_string_tuple(
            record.get("gene_aliases", []), "gene_aliases"
        ),
        chemical_component_id=_optional_string(
            record.get("chemical_component_id")
        ),
        nonpolymer_class=(
            NonpolymerClass(str(nonpolymer_value))
            if nonpolymer_value is not None
            else None
        ),
        retention_default=_required_string(record, "retention_default"),
    )


def _observed_residue_from_record(record: dict[str, Any]) -> ObservedResidue:
    residue = ObservedResidue(
        component_id=_required_string(record, "component_id"),
        source_asym_id=_required_string(record, "source_asym_id"),
        polymer_type=PolymerType(_required_string(record, "polymer_type")),
        residue_name=_required_string(record, "residue_name"),
        label_seq_id=_optional_int(record.get("label_seq_id")),
        author_seq_id=_optional_int(record.get("author_seq_id")),
        insertion_code=_optional_string(record.get("insertion_code")),
        model_number=_required_positive_int(record, "model_number"),
        atom_names=_string_tuple(record.get("atom_names"), "atom_names"),
        altloc_ids=_string_tuple(record.get("altloc_ids", []), "altloc_ids"),
        mean_occupancy=_optional_float(record.get("mean_occupancy")),
        minimum_occupancy=_optional_float(record.get("minimum_occupancy")),
        backbone_complete=_optional_bool(record.get("backbone_complete")),
        sidechain_complete=_optional_bool(record.get("sidechain_complete")),
        one_letter_code=_optional_string(record.get("one_letter_code")),
        quality_flags=_string_tuple(
            record.get("quality_flags", []), "quality_flags"
        ),
    )
    _require_identifier(record, "residue_id", residue.residue_id)
    return residue


def _structure_issue_from_record(record: dict[str, Any]) -> StructureIssue:
    return StructureIssue(
        severity=StructureIssueSeverity(_required_string(record, "severity")),
        code=_required_string(record, "code"),
        message=_required_string(record, "message"),
        source_name=_required_string(record, "source_name"),
        source_asym_id=_optional_string(record.get("source_asym_id")),
        entity_id=_optional_string(record.get("entity_id")),
        residue_label=_optional_string(record.get("residue_label")),
    )


def _verify_serialized_identifiers(
    *,
    source_record: dict[str, Any],
    source: StructureSource,
    component_records: list[dict[str, Any]],
    components: tuple[InspectedComponent, ...],
    residue_records: list[dict[str, Any]],
    residues: tuple[ObservedResidue, ...],
) -> None:
    _require_identifier(source_record, "structure_id", source.structure_id)
    if len(component_records) != len(components):
        raise StructureInspectionError("component record count changed during loading")
    if len(residue_records) != len(residues):
        raise StructureInspectionError("residue record count changed during loading")
    for record, inspected in zip(component_records, components, strict=True):
        nested = record.get("component")
        if not isinstance(nested, dict):
            raise StructureInspectionError("component record lacks nested component")
        _require_identifier(
            nested, "component_id", inspected.component.component_id
        )
    for record, residue in zip(residue_records, residues, strict=True):
        _require_identifier(record, "residue_id", residue.residue_id)


def _read_json_object(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise StructureInspectionError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise StructureInspectionError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise StructureInspectionError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path) -> Iterable[dict[str, Any]]:
    if not path.is_file() or path.is_symlink():
        raise StructureInspectionError(f"missing or unsafe JSONL file: {path}")
    try:
        with path.open("r", encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, start=1):
                if not line.strip():
                    continue
                value = json.loads(line)
                if not isinstance(value, dict):
                    raise StructureInspectionError(
                        f"JSONL record must be an object: {path}:{line_number}"
                    )
                yield value
    except json.JSONDecodeError as exc:
        raise StructureInspectionError(
            f"could not parse JSONL file {path}:{exc.lineno}"
        ) from exc
    except OSError as exc:
        raise StructureInspectionError(f"could not read JSONL file: {path}") from exc


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise StructureInspectionError(f"could not hash file: {path}") from exc
    return digest.hexdigest()


def _required_string(record: dict[str, Any], key: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise StructureInspectionError(f"record field {key!r} must be a string")
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str):
        raise StructureInspectionError("optional string field has invalid type")
    cleaned = value.strip()
    return cleaned or None


def _required_bool(record: dict[str, Any], key: str) -> bool:
    value = record.get(key)
    if not isinstance(value, bool):
        raise StructureInspectionError(f"record field {key!r} must be boolean")
    return value


def _optional_bool(value: object) -> bool | None:
    if value is None:
        return None
    if not isinstance(value, bool):
        raise StructureInspectionError("optional boolean field has invalid type")
    return value


def _required_positive_int(record: dict[str, Any], key: str) -> int:
    value = record.get(key)
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise StructureInspectionError(
            f"record field {key!r} must be a positive integer"
        )
    return value


def _required_nonnegative_int(record: dict[str, Any], key: str) -> int:
    value = record.get(key)
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise StructureInspectionError(
            f"record field {key!r} must be a nonnegative integer"
        )
    return value


def _optional_int(value: object) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise StructureInspectionError("optional integer field has invalid type")
    return value


def _optional_float(value: object) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise StructureInspectionError("optional numeric field has invalid type")
    return float(value)


def _string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise StructureInspectionError(f"{field_name} must be a list")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise StructureInspectionError(
                f"{field_name} must contain nonempty strings"
            )
        result.append(item.strip())
    return tuple(result)


def _require_identifier(
    record: dict[str, Any],
    key: str,
    recomputed: str,
) -> None:
    serialized = record.get(key)
    if serialized != recomputed:
        raise StructureInspectionError(
            f"serialized {key} does not match the recomputed stable identifier"
        )
