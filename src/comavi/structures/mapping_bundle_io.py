"""Verified loading of reference-sequence mapping bundles."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

from ..domain import MappingMethod, MappingStatus, ResidueAddress, SequenceAccession
from ..domain.enums import SequenceMappingStatus
from .errors import ReferenceMappingError
from .mapping_models import (
    ComponentReferenceAssignment,
    ComponentSequenceMapping,
    MappingIssue,
    ReferenceMappingBundle,
    ReferenceSequence,
    ResidueSequenceMapping,
)
from .models import StructureIssueSeverity

_SCOPE = "component_reference_mapping_v1"
_MANIFEST = "reference_mapping_manifest.json"


def load_reference_mapping(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> ReferenceMappingBundle:
    """Load and cryptographically verify a reference-mapping bundle."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise ReferenceMappingError(
            f"reference-mapping bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("mapping_scope") != _SCOPE:
        raise ReferenceMappingError(
            f"unrecognized reference-mapping scope in {root / _MANIFEST}"
        )
    if verify_hashes:
        _verify_files(root, manifest)
    source = _required_object(manifest, "source_inspection")
    fasta = _required_object(manifest, "reference_fasta")
    assignments_meta = _required_object(manifest, "assignment_table")
    aligner = _required_object(manifest, "aligner")
    summary = _required_object(manifest, "summary")
    try:
        references = tuple(
            _reference_from_record(item)
            for item in _read_jsonl(root / "reference_sequences.jsonl")
        )
        assignments = tuple(
            _assignment_from_record(item)
            for item in _read_jsonl(
                root / "component_reference_assignments.jsonl"
            )
        )
        component_mappings = tuple(
            _component_mapping_from_record(item)
            for item in _read_jsonl(root / "component_sequence_mappings.jsonl")
        )
        residue_mappings = tuple(
            _residue_mapping_from_record(item)
            for item in _read_jsonl(root / "residue_sequence_mappings.jsonl")
        )
        issues = tuple(
            _issue_from_record(item)
            for item in _read_jsonl(root / "mapping_issues.jsonl")
        )
        return ReferenceMappingBundle(
            structure_id=_required_string(summary, "structure_id"),
            source_inspection_manifest_sha256=_required_string(
                source, "manifest_sha256"
            ),
            source_inspection_name=_required_string(source, "directory_name"),
            reference_fasta_name=_required_string(fasta, "name"),
            reference_fasta_sha256=_required_string(fasta, "sha256"),
            assignment_name=_required_string(assignments_meta, "name"),
            assignment_sha256=_required_string(assignments_meta, "sha256"),
            references=references,
            assignments=assignments,
            component_mappings=component_mappings,
            residue_mappings=residue_mappings,
            issues=issues,
            aligner_name=_required_string(aligner, "name"),
            aligner_version=_required_string(aligner, "version"),
            scoring_scheme=_required_string(aligner, "scoring_scheme"),
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise ReferenceMappingError(
            f"reference-mapping records violate the v8 schema: {exc}"
        ) from exc


def reference_mapping_manifest_sha256(directory: str | Path) -> str:
    path = Path(directory) / _MANIFEST
    if not path.is_file():
        raise ReferenceMappingError(f"missing reference-mapping manifest: {path}")
    return _sha256_file(path)


def _reference_from_record(record: dict[str, Any]) -> ReferenceSequence:
    item = ReferenceSequence(
        record_id=_required_string(record, "record_id"),
        accession=_accession(record.get("accession")),
        sequence=_required_string(record, "sequence"),
        source_name=_required_string(record, "source_name"),
        source_sha256=_required_string(record, "source_sha256"),
        coordinate_start=_optional_positive_int(
            record.get("coordinate_start"), default=1
        ),
        gene=_optional_string(record.get("gene")),
        description=_optional_string(record.get("description")),
    )
    _require_identifier(record, "reference_sequence_id", item.reference_sequence_id)
    return item


def _assignment_from_record(
    record: dict[str, Any]
) -> ComponentReferenceAssignment:
    item = ComponentReferenceAssignment(
        component_id=_required_string(record, "component_id"),
        reference_record_id=_required_string(record, "reference_record_id"),
        accession=_accession(record.get("accession")),
        reference_start=_optional_positive_int(
            record.get("reference_start"), default=1
        ),
        gene=_optional_string(record.get("gene")),
        notes=_optional_string(record.get("notes")),
    )
    _require_identifier(record, "assignment_id", item.assignment_id)
    return item


def _component_mapping_from_record(
    record: dict[str, Any]
) -> ComponentSequenceMapping:
    item = ComponentSequenceMapping(
        structure_id=_required_string(record, "structure_id"),
        component_id=_required_string(record, "component_id"),
        reference_sequence_id=_required_string(record, "reference_sequence_id"),
        method=MappingMethod(_required_string(record, "method")),
        status=SequenceMappingStatus(_required_string(record, "status")),
        alignment_score=_required_float(record, "alignment_score"),
        structure_sequence_length=_required_nonnegative_int(
            record, "structure_sequence_length", positive=True
        ),
        reference_sequence_length=_required_nonnegative_int(
            record, "reference_sequence_length", positive=True
        ),
        mapped_structure_positions=_required_nonnegative_int(
            record, "mapped_structure_positions"
        ),
        identical_positions=_required_nonnegative_int(
            record, "identical_positions"
        ),
        mismatch_positions=_required_nonnegative_int(record, "mismatch_positions"),
        unaligned_structure_positions=_required_nonnegative_int(
            record, "unaligned_structure_positions"
        ),
        structure_coverage=_required_float(record, "structure_coverage"),
        reference_coverage=_required_float(record, "reference_coverage"),
        sequence_identity=_required_float(record, "sequence_identity"),
        alignment_ambiguous=_required_bool(record, "alignment_ambiguous"),
        scoring_scheme=_required_string(record, "scoring_scheme"),
        notes=_string_tuple(record.get("notes", []), "notes"),
    )
    _require_identifier(record, "component_mapping_id", item.component_mapping_id)
    return item


def _residue_mapping_from_record(record: dict[str, Any]) -> ResidueSequenceMapping:
    residue = record.get("residue")
    if not isinstance(residue, dict):
        raise ReferenceMappingError("residue mapping lacks a residue object")
    item = ResidueSequenceMapping(
        structure_id=_required_string(record, "structure_id"),
        component_id=_required_string(record, "component_id"),
        component_mapping_id=_required_string(record, "component_mapping_id"),
        reference_sequence_id=_required_string(record, "reference_sequence_id"),
        protein_accession=_accession(record.get("protein_accession")),
        observed_residue_id=_required_string(record, "observed_residue_id"),
        residue=ResidueAddress(
            source_asym_id=_required_string(residue, "source_asym_id"),
            label_seq_id=_optional_int(residue.get("label_seq_id")),
            author_seq_id=_optional_int(residue.get("author_seq_id")),
            insertion_code=_optional_string(residue.get("insertion_code")),
        ),
        structure_sequence_position=_optional_int(
            record.get("structure_sequence_position")
        ),
        reference_position=_optional_int(record.get("reference_position")),
        polymer_amino_acid=_optional_string(record.get("polymer_amino_acid")),
        observed_amino_acid=_optional_string(record.get("observed_amino_acid")),
        reference_amino_acid=_optional_string(record.get("reference_amino_acid")),
        method=MappingMethod(_required_string(record, "method")),
        status=MappingStatus(_required_string(record, "status")),
        reference_identity_confirmed=_required_bool(
            record, "reference_identity_confirmed"
        ),
        notes=_string_tuple(record.get("notes", []), "notes"),
    )
    _require_identifier(record, "residue_mapping_id", item.residue_mapping_id)
    return item


def _issue_from_record(record: dict[str, Any]) -> MappingIssue:
    return MappingIssue(
        severity=StructureIssueSeverity(_required_string(record, "severity")),
        code=_required_string(record, "code"),
        message=_required_string(record, "message"),
        component_id=_optional_string(record.get("component_id")),
        reference_record_id=_optional_string(record.get("reference_record_id")),
        observed_residue_id=_optional_string(record.get("observed_residue_id")),
    )


def _accession(value: object) -> SequenceAccession:
    if not isinstance(value, dict):
        raise ReferenceMappingError("accession must be an object")
    return SequenceAccession(
        accession=_required_string(value, "accession"),
        version=_optional_int(value.get("version")),
    )


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise ReferenceMappingError("mapping manifest has no output hash registry")
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise ReferenceMappingError(
            "mapping bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise ReferenceMappingError(
            "mapping bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise ReferenceMappingError("invalid mapping hash registry entry")
        if _sha256_file(root / name) != expected_hash:
            raise ReferenceMappingError(
                f"mapping bundle file failed SHA-256 verification: {name}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise ReferenceMappingError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ReferenceMappingError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise ReferenceMappingError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path) -> Iterable[dict[str, Any]]:
    if not path.is_file() or path.is_symlink():
        raise ReferenceMappingError(f"missing or unsafe JSONL file: {path}")
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                value = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ReferenceMappingError(
                    f"invalid JSONL record in {path.name} line {line_number}"
                ) from exc
            if not isinstance(value, dict):
                raise ReferenceMappingError(
                    f"JSONL record in {path.name} line {line_number} is not an object"
                )
            yield value


def _required_object(record: dict[str, Any], key: str) -> dict[str, Any]:
    value = record.get(key)
    if not isinstance(value, dict):
        raise ReferenceMappingError(f"manifest field {key!r} must be an object")
    return value


def _required_string(record: dict[str, Any], key: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ReferenceMappingError(f"field {key!r} must be a nonblank string")
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ReferenceMappingError("optional string field must be nonblank")
    return value.strip()


def _required_bool(record: dict[str, Any], key: str) -> bool:
    value = record.get(key)
    if not isinstance(value, bool):
        raise ReferenceMappingError(f"field {key!r} must be boolean")
    return value


def _required_float(record: dict[str, Any], key: str) -> float:
    value = record.get(key)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ReferenceMappingError(f"field {key!r} must be numeric")
    return float(value)


def _required_nonnegative_int(
    record: dict[str, Any], key: str, *, positive: bool = False
) -> int:
    value = record.get(key)
    minimum = 1 if positive else 0
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        qualifier = "positive" if positive else "nonnegative"
        raise ReferenceMappingError(f"field {key!r} must be a {qualifier} integer")
    return value



def _optional_positive_int(value: object, *, default: int) -> int:
    if value is None:
        return default
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise ReferenceMappingError("optional positive integer field is invalid")
    return value

def _optional_int(value: object) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        raise ReferenceMappingError("optional integer field must be an integer")
    return value


def _string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise ReferenceMappingError(f"{field_name} must be a list")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise ReferenceMappingError(
                f"{field_name} must contain nonblank strings"
            )
        result.append(item.strip())
    return tuple(result)


def _require_identifier(
    record: dict[str, Any], field_name: str, expected: str
) -> None:
    observed = _required_string(record, field_name)
    if observed != expected:
        raise ReferenceMappingError(
            f"serialized {field_name} does not match recomputed identifier"
        )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
