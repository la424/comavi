"""Atomic, reviewable output bundles for reference-sequence mapping."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Iterable

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .mapping_models import ReferenceMappingBundle


class MappingOutputExistsError(ValueError):
    """Raised when safe mapping-output replacement cannot be guaranteed."""


def write_reference_mapping(
    bundle: ReferenceMappingBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a reference-mapping bundle atomically."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise MappingOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        _validate_existing_bundle_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_jsonl(
            staging / "reference_sequences.jsonl",
            (item.to_record() for item in bundle.references),
        )
        _write_references_csv(staging / "reference_sequences.csv", bundle)
        _write_jsonl(
            staging / "component_reference_assignments.jsonl",
            (item.to_record() for item in bundle.assignments),
        )
        _write_assignments_csv(
            staging / "component_reference_assignments.csv", bundle
        )
        _write_jsonl(
            staging / "component_sequence_mappings.jsonl",
            (item.to_record() for item in bundle.component_mappings),
        )
        _write_component_mappings_csv(
            staging / "component_sequence_mappings.csv", bundle
        )
        _write_jsonl(
            staging / "residue_sequence_mappings.jsonl",
            (item.to_record() for item in bundle.residue_mappings),
        )
        _write_residue_mappings_csv(
            staging / "residue_sequence_mappings.csv", bundle
        )
        _write_jsonl(
            staging / "mapping_issues.jsonl",
            (item.to_record() for item in bundle.issues),
        )
        _write_issues_csv(staging / "mapping_issues.csv", bundle)
        _write_json(staging / "mapping_summary.json", bundle.summary())
        hashes = _hash_outputs(staging)
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "mapping_scope": "component_reference_mapping_v1",
            "summary": bundle.summary(),
            "source_inspection": {
                "directory_name": bundle.source_inspection_name,
                "manifest_sha256": bundle.source_inspection_manifest_sha256,
                "structure_id": bundle.structure_id,
            },
            "reference_fasta": {
                "name": bundle.reference_fasta_name,
                "sha256": bundle.reference_fasta_sha256,
            },
            "assignment_table": {
                "name": bundle.assignment_name,
                "sha256": bundle.assignment_sha256,
            },
            "aligner": {
                "name": bundle.aligner_name,
                "version": bundle.aligner_version,
                "scoring_scheme": bundle.scoring_scheme,
            },
            "limitations": [
                "A sequence mapping does not establish that an observed side chain "
                "is sufficiently resolved for FoldX.",
                "No genomic or transcript identity is inferred from a structure "
                "component.",
                "Ambiguous equal-score placements are blocked rather than resolved "
                "by an arbitrary tie-breaker.",
                "No biological-assembly coordinate expansion or FoldX command is "
                "performed by this mapping stage.",
            ],
            "output_sha256": hashes,
        }
        _write_json(staging / "reference_mapping_manifest.json", manifest)
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def _write_references_csv(path: Path, bundle: ReferenceMappingBundle) -> None:
    fields = [
        "reference_sequence_id",
        "record_id",
        "accession",
        "gene",
        "coordinate_start",
        "coordinate_end",
        "sequence_length",
        "canonical_fraction",
        "source_name",
        "source_sha256",
        "description",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.references:
            writer.writerow(
                {
                    "reference_sequence_id": item.reference_sequence_id,
                    "record_id": item.record_id,
                    "accession": item.accession.display,
                    "gene": item.gene or "",
                    "coordinate_start": item.coordinate_start,
                    "coordinate_end": item.coordinate_end,
                    "sequence_length": len(item.sequence),
                    "canonical_fraction": item.canonical_fraction,
                    "source_name": item.source_name,
                    "source_sha256": item.source_sha256,
                    "description": item.description or "",
                }
            )


def _write_assignments_csv(path: Path, bundle: ReferenceMappingBundle) -> None:
    fields = [
        "assignment_id",
        "component_id",
        "reference_record_id",
        "accession",
        "reference_start",
        "gene",
        "notes",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.assignments:
            writer.writerow(
                {
                    "assignment_id": item.assignment_id,
                    "component_id": item.component_id,
                    "reference_record_id": item.reference_record_id,
                    "accession": item.accession.display,
                    "reference_start": item.reference_start,
                    "gene": item.gene or "",
                    "notes": item.notes or "",
                }
            )


def _write_component_mappings_csv(
    path: Path, bundle: ReferenceMappingBundle
) -> None:
    fields = [
        "component_mapping_id",
        "structure_id",
        "component_id",
        "reference_sequence_id",
        "method",
        "status",
        "alignment_score",
        "structure_sequence_length",
        "reference_sequence_length",
        "mapped_structure_positions",
        "identical_positions",
        "mismatch_positions",
        "unaligned_structure_positions",
        "structure_coverage",
        "reference_coverage",
        "sequence_identity",
        "alignment_ambiguous",
        "scoring_scheme",
        "notes",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.component_mappings:
            writer.writerow(
                {
                    "component_mapping_id": item.component_mapping_id,
                    "structure_id": item.structure_id,
                    "component_id": item.component_id,
                    "reference_sequence_id": item.reference_sequence_id,
                    "method": item.method.value,
                    "status": item.status.value,
                    "alignment_score": item.alignment_score,
                    "structure_sequence_length": item.structure_sequence_length,
                    "reference_sequence_length": item.reference_sequence_length,
                    "mapped_structure_positions": item.mapped_structure_positions,
                    "identical_positions": item.identical_positions,
                    "mismatch_positions": item.mismatch_positions,
                    "unaligned_structure_positions": (
                        item.unaligned_structure_positions
                    ),
                    "structure_coverage": item.structure_coverage,
                    "reference_coverage": item.reference_coverage,
                    "sequence_identity": item.sequence_identity,
                    "alignment_ambiguous": str(
                        item.alignment_ambiguous
                    ).lower(),
                    "scoring_scheme": item.scoring_scheme,
                    "notes": ";".join(item.notes),
                }
            )


def _write_residue_mappings_csv(
    path: Path, bundle: ReferenceMappingBundle
) -> None:
    fields = [
        "residue_mapping_id",
        "structure_id",
        "component_id",
        "component_mapping_id",
        "reference_sequence_id",
        "protein_accession",
        "observed_residue_id",
        "source_asym_id",
        "label_seq_id",
        "author_seq_id",
        "insertion_code",
        "structure_sequence_position",
        "reference_position",
        "polymer_amino_acid",
        "observed_amino_acid",
        "reference_amino_acid",
        "method",
        "status",
        "reference_identity_confirmed",
        "notes",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.residue_mappings:
            writer.writerow(
                {
                    "residue_mapping_id": item.residue_mapping_id,
                    "structure_id": item.structure_id,
                    "component_id": item.component_id,
                    "component_mapping_id": item.component_mapping_id,
                    "reference_sequence_id": item.reference_sequence_id,
                    "protein_accession": item.protein_accession.display,
                    "observed_residue_id": item.observed_residue_id,
                    "source_asym_id": item.residue.source_asym_id,
                    "label_seq_id": item.residue.label_seq_id or "",
                    "author_seq_id": (
                        item.residue.author_seq_id
                        if item.residue.author_seq_id is not None
                        else ""
                    ),
                    "insertion_code": item.residue.insertion_code or "",
                    "structure_sequence_position": (
                        item.structure_sequence_position
                        if item.structure_sequence_position is not None
                        else ""
                    ),
                    "reference_position": (
                        item.reference_position
                        if item.reference_position is not None
                        else ""
                    ),
                    "polymer_amino_acid": item.polymer_amino_acid or "",
                    "observed_amino_acid": item.observed_amino_acid or "",
                    "reference_amino_acid": item.reference_amino_acid or "",
                    "method": item.method.value,
                    "status": item.status.value,
                    "reference_identity_confirmed": str(
                        item.reference_identity_confirmed
                    ).lower(),
                    "notes": ";".join(item.notes),
                }
            )


def _write_issues_csv(path: Path, bundle: ReferenceMappingBundle) -> None:
    fields = [
        "severity",
        "code",
        "message",
        "component_id",
        "reference_record_id",
        "observed_residue_id",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.issues:
            writer.writerow(item.to_record())


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _write_jsonl(path: Path, rows: Iterable[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True) + "\n")


def _hash_outputs(directory: Path) -> dict[str, str]:
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(directory.iterdir())
        if path.is_file()
    }


def _validate_existing_bundle_for_overwrite(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise MappingOutputExistsError(
            "--force only replaces a regular COMAVI reference-mapping directory"
        )
    manifest_path = target / "reference_mapping_manifest.json"
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise MappingOutputExistsError(
            "existing directory lacks a safe reference_mapping_manifest.json"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise MappingOutputExistsError(
            "existing reference-mapping manifest is unreadable"
        ) from exc
    if manifest.get("mapping_scope") != "component_reference_mapping_v1":
        raise MappingOutputExistsError(
            "existing directory is not a recognized COMAVI reference-mapping bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict):
        raise MappingOutputExistsError(
            "existing reference-mapping bundle has no output hash registry"
        )
    expected = set(hashes) | {"reference_mapping_manifest.json"}
    entries = list(target.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise MappingOutputExistsError(
            "refusing --force because the existing mapping bundle contains "
            "non-file or symbolic-link entries: " + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise MappingOutputExistsError(
            "refusing --force because mapping bundle contents differ from its "
            f"manifest; extra={sorted(actual - expected)}, "
            f"missing={sorted(expected - actual)}"
        )
    for path in entries:
        if path.name != "reference_mapping_manifest.json":
            expected_hash = hashes.get(path.name)
            if not isinstance(expected_hash, str):
                raise MappingOutputExistsError(
                    f"existing mapping bundle has no hash for {path.name}"
                )
            observed = hashlib.sha256(path.read_bytes()).hexdigest()
            if observed != expected_hash:
                raise MappingOutputExistsError(
                    f"existing mapping bundle file failed hash verification: "
                    f"{path.name}"
                )
