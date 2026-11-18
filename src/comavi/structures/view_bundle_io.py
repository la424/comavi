"""Verified loading of deterministic analysis-view preparation bundles."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Iterable

from ..domain import PolymerType, QualityStatus, SequenceAccession
from .errors import AnalysisViewPreparationError
from .models import StructureIssueSeverity
from .view_models import (
    AltlocPolicy,
    AltlocSelection,
    ExportedResidue,
    FoldXChainAssignment,
    PreparedAnalysisView,
    RequiredResidueCheck,
    ViewPreparationIssue,
)
from .view_preparation import (
    PreparedViewArtifacts,
    load_analysis_view_specification,
)

_SCOPE = "analysis_view_preparation_v1"
_MANIFEST = "analysis_view_manifest.json"
_PDB_NAME = "prepared_view.pdb"


def load_prepared_analysis_view(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> PreparedViewArtifacts:
    """Load and verify a prepared analysis-view bundle."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise AnalysisViewPreparationError(
            f"analysis-view bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("preparation_scope") != _SCOPE:
        raise AnalysisViewPreparationError(
            f"unrecognized analysis-view scope in {root / _MANIFEST}"
        )
    if verify_hashes:
        _verify_files(root, manifest)

    specification = load_analysis_view_specification(
        root / "analysis_view_specification.json"
    )
    prepared_record = _read_json(root / "prepared_analysis_view.json")
    source = _required_object(manifest, "source")
    pdb_manifest = _required_object(manifest, "pdb")
    analysis_view_record = _required_object(prepared_record, "analysis_view")
    structure_id = _required_string(analysis_view_record, "structure_id")
    analysis_view = specification.build_analysis_view(structure_id)
    _require_record_identity(
        analysis_view_record,
        analysis_view.to_record(),
        "analysis_view",
    )

    chain_assignments = tuple(
        _chain_assignment(item)
        for item in _read_jsonl(root / "chain_assignments.jsonl")
    )
    exported_residues = tuple(
        _exported_residue(item)
        for item in _read_jsonl(root / "exported_residues.jsonl")
    )
    altloc_selections = tuple(
        _altloc_selection(item)
        for item in _read_jsonl(root / "altloc_selections.jsonl")
    )
    required_checks = tuple(
        _required_residue_check(item)
        for item in _read_jsonl(root / "required_residue_checks.jsonl")
    )
    issues = tuple(
        _view_issue(item) for item in _read_jsonl(root / "view_issues.jsonl")
    )
    removed_component_ids = _string_tuple(
        prepared_record.get("removed_component_ids"),
        "removed_component_ids",
    )

    try:
        prepared = PreparedAnalysisView(
            analysis_view=analysis_view,
            source_name=_required_string(prepared_record, "source_name"),
            source_sha256=_required_string(prepared_record, "source_sha256"),
            source_inspection_manifest_sha256=_required_string(
                prepared_record,
                "source_inspection_manifest_sha256",
            ),
            assembly_manifest_sha256=_required_string(
                prepared_record,
                "assembly_manifest_sha256",
            ),
            reference_mapping_manifest_sha256=_required_string(
                prepared_record,
                "reference_mapping_manifest_sha256",
            ),
            specification_name=_required_string(
                prepared_record,
                "specification_name",
            ),
            specification_sha256=_required_string(
                prepared_record,
                "specification_sha256",
            ),
            model_number=_required_positive_int(prepared_record, "model_number"),
            chain_assignments=chain_assignments,
            exported_residues=exported_residues,
            altloc_selections=altloc_selections,
            required_residue_checks=required_checks,
            removed_component_ids=removed_component_ids,
            issues=issues,
            pdb_atom_count=_required_nonnegative_int(
                prepared_record,
                "pdb_atom_count",
            ),
            pdb_sha256=_optional_string(prepared_record.get("pdb_sha256")),
        )
    except (TypeError, ValueError, KeyError) as exc:
        raise AnalysisViewPreparationError(
            f"prepared analysis-view records violate the v8 schema: {exc}"
        ) from exc
    _require_record_identity(
        prepared_record,
        prepared.to_record(),
        "prepared_analysis_view",
    )
    summary = _required_object(manifest, "summary")
    if summary != prepared.summary():
        raise AnalysisViewPreparationError(
            "analysis-view manifest summary disagrees with canonical records"
        )
    _verify_manifest_relationships(prepared, source, pdb_manifest)

    pdb_text: str | None = None
    emitted = _required_bool(pdb_manifest, "emitted")
    if emitted:
        pdb_path = root / _PDB_NAME
        try:
            pdb_text = pdb_path.read_text(encoding="ascii")
        except (OSError, UnicodeError) as exc:
            raise AnalysisViewPreparationError(
                f"could not read prepared PDB: {pdb_path}"
            ) from exc
        if hashlib.sha256(pdb_text.encode("ascii")).hexdigest() != prepared.pdb_sha256:
            raise AnalysisViewPreparationError(
                "prepared PDB SHA-256 differs from the canonical view record"
            )
    elif (root / _PDB_NAME).exists():
        raise AnalysisViewPreparationError(
            "manifest declares no PDB, but prepared_view.pdb is present"
        )
    return PreparedViewArtifacts(
        specification=specification,
        prepared_view=prepared,
        pdb_text=pdb_text,
    )


def analysis_view_manifest_sha256(directory: str | Path) -> str:
    """Return the hash of a verified analysis-view manifest file."""

    path = Path(directory) / _MANIFEST
    if not path.is_file() or path.is_symlink():
        raise AnalysisViewPreparationError(
            f"missing or unsafe analysis-view manifest: {path}"
        )
    return _sha256_file(path)


def _chain_assignment(record: dict[str, Any]) -> FoldXChainAssignment:
    item = FoldXChainAssignment(
        assembly_component_id=_required_string(record, "assembly_component_id"),
        source_component_id=_required_string(record, "source_component_id"),
        source_asym_id=_required_string(record, "source_asym_id"),
        operator_ids=_string_tuple(record.get("operator_ids"), "operator_ids"),
        polymer_type=PolymerType(_required_string(record, "polymer_type")),
        foldx_chain_id=_required_string(record, "foldx_chain_id"),
        chain_order=_required_positive_int(record, "chain_order"),
    )
    _require_identifier(record, "chain_assignment_id", item.chain_assignment_id)
    return item


def _exported_residue(record: dict[str, Any]) -> ExportedResidue:
    item = ExportedResidue(
        assembly_component_id=_required_string(record, "assembly_component_id"),
        source_component_id=_required_string(record, "source_component_id"),
        observed_residue_id=_optional_string(record.get("observed_residue_id")),
        residue_name=_required_string(record, "residue_name"),
        foldx_chain_id=_required_string(record, "foldx_chain_id"),
        pdb_residue_number=_required_int(record, "pdb_residue_number"),
        insertion_code=_optional_string(record.get("insertion_code")),
        numbering_source=_required_string(record, "numbering_source"),
        protein_accession=_optional_accession(record.get("protein_accession")),
        reference_position=_optional_positive_int(record.get("reference_position")),
        reference_amino_acid=_optional_string(
            record.get("reference_amino_acid")
        ),
    )
    _require_identifier(record, "exported_residue_id", item.exported_residue_id)
    return item


def _altloc_selection(record: dict[str, Any]) -> AltlocSelection:
    item = AltlocSelection(
        assembly_component_id=_required_string(record, "assembly_component_id"),
        residue_key=_required_string(record, "residue_key"),
        candidate_altloc_ids=_string_tuple(
            record.get("candidate_altloc_ids"),
            "candidate_altloc_ids",
        ),
        selected_altloc_id=_optional_string(record.get("selected_altloc_id")),
        retained_atom_count=_required_positive_int(record, "retained_atom_count"),
        discarded_atom_count=_required_nonnegative_int(
            record,
            "discarded_atom_count",
        ),
        policy=AltlocPolicy(_required_string(record, "policy")),
    )
    _require_identifier(record, "selection_id", item.selection_id)
    return item


def _required_residue_check(record: dict[str, Any]) -> RequiredResidueCheck:
    return RequiredResidueCheck(
        requirement_id=_required_string(record, "requirement_id"),
        assembly_component_id=_required_string(record, "assembly_component_id"),
        status=QualityStatus(_required_string(record, "status")),
        message=_required_string(record, "message"),
        observed_residue_id=_optional_string(record.get("observed_residue_id")),
        exported_residue_id=_optional_string(record.get("exported_residue_id")),
        reference_identity_confirmed=_required_bool(
            record,
            "reference_identity_confirmed",
        ),
        backbone_complete=_optional_bool(record.get("backbone_complete")),
        sidechain_complete=_optional_bool(record.get("sidechain_complete")),
    )


def _view_issue(record: dict[str, Any]) -> ViewPreparationIssue:
    return ViewPreparationIssue(
        severity=StructureIssueSeverity(_required_string(record, "severity")),
        code=_required_string(record, "code"),
        message=_required_string(record, "message"),
        assembly_component_id=_optional_string(
            record.get("assembly_component_id")
        ),
        observed_residue_id=_optional_string(record.get("observed_residue_id")),
    )


def _verify_manifest_relationships(
    prepared: PreparedAnalysisView,
    source: dict[str, Any],
    pdb_manifest: dict[str, Any],
) -> None:
    expected_source = {
        "name": prepared.source_name,
        "sha256": prepared.source_sha256,
        "inspection_manifest_sha256": prepared.source_inspection_manifest_sha256,
        "assembly_manifest_sha256": prepared.assembly_manifest_sha256,
        "reference_mapping_manifest_sha256": (
            prepared.reference_mapping_manifest_sha256
        ),
        "specification_name": prepared.specification_name,
        "specification_sha256": prepared.specification_sha256,
    }
    if source != expected_source:
        raise AnalysisViewPreparationError(
            "analysis-view manifest source provenance disagrees with canonical records"
        )
    emitted = _required_bool(pdb_manifest, "emitted")
    expected_pdb = {
        "emitted": prepared.pdb_sha256 is not None,
        "file_name": _PDB_NAME if prepared.pdb_sha256 is not None else None,
        "sha256": prepared.pdb_sha256,
        "atom_count": prepared.pdb_atom_count,
    }
    if pdb_manifest != expected_pdb or emitted != expected_pdb["emitted"]:
        raise AnalysisViewPreparationError(
            "analysis-view manifest PDB metadata disagrees with canonical records"
        )


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise AnalysisViewPreparationError(
            "analysis-view manifest has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise AnalysisViewPreparationError(
            "analysis-view bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise AnalysisViewPreparationError(
            "analysis-view bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise AnalysisViewPreparationError(
                "invalid analysis-view hash registry entry"
            )
        if _sha256_file(root / name) != expected_hash:
            raise AnalysisViewPreparationError(
                f"analysis-view file failed SHA-256 verification: {name}"
            )


def _require_record_identity(
    observed: dict[str, Any],
    expected: dict[str, Any],
    label: str,
) -> None:
    if observed != expected:
        raise AnalysisViewPreparationError(
            f"serialized {label} does not match recomputed canonical record"
        )


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise AnalysisViewPreparationError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnalysisViewPreparationError(
            f"could not read JSON file: {path}"
        ) from exc
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError(
            f"JSON file must contain an object: {path}"
        )
    return value


def _read_jsonl(path: Path) -> Iterable[dict[str, Any]]:
    if not path.is_file() or path.is_symlink():
        raise AnalysisViewPreparationError(f"missing or unsafe JSONL file: {path}")
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                value = json.loads(line)
            except json.JSONDecodeError as exc:
                raise AnalysisViewPreparationError(
                    f"invalid JSONL record in {path.name} line {line_number}"
                ) from exc
            if not isinstance(value, dict):
                raise AnalysisViewPreparationError(
                    f"JSONL record in {path.name} line {line_number} is not an object"
                )
            yield value


def _required_object(record: dict[str, Any], key: str) -> dict[str, Any]:
    value = record.get(key)
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError(f"field {key!r} must be an object")
    return value


def _required_string(record: dict[str, Any], key: str) -> str:
    value = record.get(key)
    if not isinstance(value, str) or not value.strip():
        raise AnalysisViewPreparationError(
            f"field {key!r} must be a nonblank string"
        )
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise AnalysisViewPreparationError(
            "optional string field must be nonblank"
        )
    return value.strip()


def _required_int(record: dict[str, Any], key: str) -> int:
    value = record.get(key)
    if isinstance(value, bool) or not isinstance(value, int):
        raise AnalysisViewPreparationError(f"field {key!r} must be an integer")
    return value


def _required_positive_int(record: dict[str, Any], key: str) -> int:
    value = _required_int(record, key)
    if value <= 0:
        raise AnalysisViewPreparationError(
            f"field {key!r} must be a positive integer"
        )
    return value


def _required_nonnegative_int(record: dict[str, Any], key: str) -> int:
    value = _required_int(record, key)
    if value < 0:
        raise AnalysisViewPreparationError(
            f"field {key!r} must be a nonnegative integer"
        )
    return value


def _optional_positive_int(value: object) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise AnalysisViewPreparationError(
            "optional integer field must be positive"
        )
    return value


def _required_bool(record: dict[str, Any], key: str) -> bool:
    value = record.get(key)
    if not isinstance(value, bool):
        raise AnalysisViewPreparationError(f"field {key!r} must be boolean")
    return value


def _optional_bool(value: object) -> bool | None:
    if value is None:
        return None
    if not isinstance(value, bool):
        raise AnalysisViewPreparationError("optional boolean field must be boolean")
    return value


def _string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise AnalysisViewPreparationError(f"{field_name} must be a list")
    result: list[str] = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise AnalysisViewPreparationError(
                f"{field_name} must contain nonblank strings"
            )
        result.append(item.strip())
    return tuple(result)


def _optional_accession(value: object) -> SequenceAccession | None:
    if value is None:
        return None
    if not isinstance(value, dict):
        raise AnalysisViewPreparationError(
            "protein_accession must be an object or null"
        )
    accession = value.get("accession")
    version = value.get("version")
    if not isinstance(accession, str) or not accession.strip():
        raise AnalysisViewPreparationError(
            "protein_accession.accession must be nonblank"
        )
    if version is not None and (
        isinstance(version, bool) or not isinstance(version, int) or version <= 0
    ):
        raise AnalysisViewPreparationError(
            "protein_accession.version must be a positive integer or null"
        )
    return SequenceAccession(accession.strip(), version)


def _require_identifier(
    record: dict[str, Any],
    field_name: str,
    expected: str,
) -> None:
    observed = _required_string(record, field_name)
    if observed != expected:
        raise AnalysisViewPreparationError(
            f"serialized {field_name} does not match recomputed identifier"
        )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
