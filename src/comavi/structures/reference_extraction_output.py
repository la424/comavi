"""Atomic, hashed output for mmCIF-derived reference segments."""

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
from .errors import ReferenceExtractionOutputExistsError
from .reference_extraction_models import ReferenceExtractionBundle

_SCOPE = "mmcif_reference_segment_extraction_v1"
_MANIFEST = "reference_extraction_manifest.json"


def write_reference_extraction(
    bundle: ReferenceExtractionBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write FASTA, assignment CSV, review tables, and a hash manifest."""

    target = Path(output_directory)
    _prepare_target(target, overwrite=overwrite)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_fasta(staging / "reference_segments.fasta", bundle)
        _write_assignments(
            staging / "component_reference_assignments.csv", bundle
        )
        _write_jsonl(
            staging / "reference_segments.jsonl",
            (item.to_record() for item in bundle.segments),
        )
        _write_segments_csv(staging / "reference_segments.csv", bundle)
        _write_jsonl(
            staging / "reference_extraction_issues.jsonl",
            (item.to_record() for item in bundle.issues),
        )
        _write_issues_csv(staging / "reference_extraction_issues.csv", bundle)
        summary = bundle.summary()
        _write_json(staging / "reference_extraction_summary.json", summary)
        hashes = _hash_outputs(staging)
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "extraction_scope": _SCOPE,
            "summary": summary,
            "source_structure": {
                "name": bundle.source_name,
                "sha256": bundle.source_sha256,
                "structure_id": bundle.structure_id,
            },
            "source_inspection": {
                "directory_name": bundle.source_inspection_name,
                "manifest_sha256": bundle.source_inspection_manifest_sha256,
            },
            "parser": {
                "name": bundle.parser_name,
                "version": bundle.parser_version,
            },
            "selected_component_ids": list(bundle.selected_component_ids),
            "limitations": [
                "Extracted sequences reproduce mmCIF-declared reference segments; "
                "they are not a live query of the current accession record.",
                "A partial segment preserves its declared canonical coordinate "
                "start but does not establish the intended transcript or isoform.",
                "Components with multiple reference segments are blocked rather "
                "than concatenated across unmodeled or engineered gaps.",
                "Final manuscript analyses should confirm source variants against "
                "the intended versioned transcript and protein sequence.",
            ],
            "output_sha256": hashes,
        }
        _write_json(staging / _MANIFEST, manifest)
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def _prepare_target(target: Path, *, overwrite: bool) -> None:
    if not target.exists():
        return
    if not overwrite:
        raise ReferenceExtractionOutputExistsError(
            f"output directory already exists: {target}"
        )
    if target.is_symlink() or not target.is_dir():
        raise ReferenceExtractionOutputExistsError(
            f"refusing to replace non-directory or symlink: {target}"
        )
    manifest_path = target / _MANIFEST
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise ReferenceExtractionOutputExistsError(
            "refusing to replace an unrecognized reference-extraction directory"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ReferenceExtractionOutputExistsError(
            "existing reference-extraction manifest is unreadable"
        ) from exc
    if manifest.get("extraction_scope") != _SCOPE:
        raise ReferenceExtractionOutputExistsError(
            "existing directory is not a recognized reference-extraction bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise ReferenceExtractionOutputExistsError(
            "existing reference-extraction bundle has no hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    actual = {path.name for path in target.iterdir()}
    if actual != expected:
        raise ReferenceExtractionOutputExistsError(
            "existing reference-extraction bundle contents differ from manifest"
        )
    for name, expected_hash in hashes.items():
        path = target / str(name)
        if path.is_symlink() or not path.is_file():
            raise ReferenceExtractionOutputExistsError(
                f"existing bundle contains an unsafe entry: {name}"
            )
        if _sha256_file(path) != expected_hash:
            raise ReferenceExtractionOutputExistsError(
                f"existing bundle file failed SHA-256 verification: {name}"
            )


def _write_fasta(path: Path, bundle: ReferenceExtractionBundle) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for segment in bundle.segments:
            handle.write(
                f">{segment.record_id} start={segment.coordinate_start} "
                f"end={segment.coordinate_end} source={bundle.source_name}\n"
            )
            for start in range(0, len(segment.sequence), 60):
                handle.write(segment.sequence[start : start + 60] + "\n")


def _write_assignments(path: Path, bundle: ReferenceExtractionBundle) -> None:
    fields = [
        "component_id",
        "reference_id",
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
                    "component_id": item.component_id,
                    "reference_id": item.reference_record_id,
                    "accession": item.accession.display,
                    "reference_start": item.reference_start,
                    "gene": item.gene or "",
                    "notes": item.notes or "",
                }
            )


def _write_segments_csv(path: Path, bundle: ReferenceExtractionBundle) -> None:
    fields = [
        "segment_id",
        "component_id",
        "source_asym_id",
        "author_chain_ids",
        "struct_ref_id",
        "db_name",
        "accession",
        "record_id",
        "coordinate_start",
        "coordinate_end",
        "sequence_length",
        "gene",
        "description",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.segments:
            writer.writerow(
                {
                    "segment_id": item.segment_id,
                    "component_id": item.component_id,
                    "source_asym_id": item.source_asym_id,
                    "author_chain_ids": ";".join(item.author_chain_ids),
                    "struct_ref_id": item.struct_ref_id,
                    "db_name": item.db_name,
                    "accession": item.accession.display,
                    "record_id": item.record_id,
                    "coordinate_start": item.coordinate_start,
                    "coordinate_end": item.coordinate_end,
                    "sequence_length": len(item.sequence),
                    "gene": item.gene or "",
                    "description": item.description or "",
                }
            )


def _write_issues_csv(path: Path, bundle: ReferenceExtractionBundle) -> None:
    fields = ["severity", "code", "message", "component_id", "struct_ref_id"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.issues:
            writer.writerow(
                {
                    "severity": item.severity.value,
                    "code": item.code,
                    "message": item.message,
                    "component_id": item.component_id or "",
                    "struct_ref_id": item.struct_ref_id or "",
                }
            )


def _write_jsonl(path: Path, records: Iterable[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True, separators=(",", ":")))
            handle.write("\n")


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, sort_keys=True, indent=2) + "\n", encoding="utf-8"
    )


def _hash_outputs(directory: Path) -> dict[str, str]:
    return {
        path.name: _sha256_file(path)
        for path in sorted(directory.iterdir(), key=lambda item: item.name)
        if path.is_file()
    }


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
