"""Atomic, auditable annotation-provider output bundles."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path

from ..domain import AnnotationResult, AnnotationStatus
from ..domain.common import DomainValidationError
from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import AnnotationError, AnnotationOutputExistsError
from .models import (
    AnnotationBundle,
    AnnotationIssue,
    AnnotationIssueSeverity,
)

_SCOPE = "annotation_bundle_v1"
_MANIFEST = "annotation_manifest.json"


def write_annotation_bundle(
    bundle: AnnotationBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write one provider result atomically with complete hashes."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise AnnotationOutputExistsError(
                f"annotation output already exists: {target}; use --force"
            )
        load_annotation_manifest(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_json(staging / "annotation_bundle.json", bundle.to_record())
        _write_json(staging / "annotation_summary.json", bundle.summary())
        _write_jsonl(
            staging / "annotation_results.jsonl",
            [item.to_record() for item in bundle.results],
        )
        _write_results_csv(staging / "annotation_results.csv", bundle)
        _write_jsonl(
            staging / "annotation_issues.jsonl",
            [item.to_record() for item in bundle.issues],
        )
        _write_issues_csv(staging / "annotation_issues.csv", bundle)
        hashes = {
            path.name: _sha256_file(path)
            for path in sorted(staging.iterdir())
            if path.is_file()
        }
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "annotation_scope": _SCOPE,
                "bundle_id": bundle.bundle_id,
                "provider": bundle.provider,
                "provider_version": bundle.provider_version,
                "dataset_revision": bundle.dataset_revision,
                "input_manifest_sha256": bundle.input_manifest_sha256,
                "summary": bundle.summary(),
                "output_sha256": hashes,
            },
        )
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def load_annotation_manifest(
    output_directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> dict[str, object]:
    """Load and verify one provider output bundle."""

    root = Path(output_directory)
    if not root.is_dir() or root.is_symlink():
        raise AnnotationError(f"annotation bundle is missing or unsafe: {root}")
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("annotation_scope") != _SCOPE:
        raise AnnotationError("unrecognized annotation bundle scope")
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise AnnotationError("annotation manifest has no output hash registry")
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        item.name for item in entries if item.is_symlink() or not item.is_file()
    )
    if unsafe:
        raise AnnotationError(
            "annotation bundle contains unsafe entries: " + ", ".join(unsafe)
        )
    actual = {item.name for item in entries}
    if actual != expected:
        raise AnnotationError(
            "annotation bundle contents differ from the manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    if verify_hashes:
        for name, expected_hash in hashes.items():
            if not isinstance(name, str) or not isinstance(expected_hash, str):
                raise AnnotationError("invalid annotation hash registry entry")
            if _sha256_file(root / name) != expected_hash:
                raise AnnotationError(
                    f"annotation file failed SHA-256 verification: {name}"
                )
    summary = _read_json(root / "annotation_summary.json")
    bundle_record = _read_json(root / "annotation_bundle.json")
    try:
        bundle = _bundle_from_record(bundle_record)
    except (DomainValidationError, KeyError, TypeError, ValueError) as exc:
        raise AnnotationError(
            f"canonical annotation bundle is invalid: {exc}"
        ) from exc
    if bundle.to_record() != bundle_record:
        raise AnnotationError(
            "canonical annotation bundle failed semantic identity verification"
        )
    if summary != bundle.summary():
        raise AnnotationError(
            "annotation summary cannot be reproduced from the canonical bundle"
        )
    if manifest.get("summary") != summary:
        raise AnnotationError("annotation summary disagrees with its manifest")
    for field in (
        "bundle_id",
        "provider",
        "provider_version",
        "dataset_revision",
        "input_manifest_sha256",
    ):
        if manifest.get(field) != bundle_record.get(field):
            raise AnnotationError(
                f"annotation manifest disagrees with canonical bundle: {field}"
            )
    result_records = _read_jsonl(root / "annotation_results.jsonl")
    issue_records = _read_jsonl(root / "annotation_issues.jsonl")
    if result_records != [item.to_record() for item in bundle.results]:
        raise AnnotationError(
            "annotation result JSONL disagrees with the canonical bundle"
        )
    if issue_records != [item.to_record() for item in bundle.issues]:
        raise AnnotationError(
            "annotation issue JSONL disagrees with the canonical bundle"
        )
    _verify_csv(
        root / "annotation_results.csv",
        (
            "variant_id",
            "provider",
            "model",
            "score_name",
            "status",
            "dataset_revision",
            "numeric_value",
            "text_value",
            "tissue",
            "ontology_term",
            "track",
            "failure_reason",
        ),
        result_records,
    )
    _verify_csv(
        root / "annotation_issues.csv",
        ("severity", "code", "message", "variant_id", "model"),
        issue_records,
    )
    return manifest



def _bundle_from_record(record: dict[str, object]) -> AnnotationBundle:
    results_value = record.get("results")
    issues_value = record.get("issues")
    metadata_value = record.get("metadata")
    if not isinstance(results_value, list):
        raise TypeError("annotation bundle results must be a list")
    if not isinstance(issues_value, list):
        raise TypeError("annotation bundle issues must be a list")
    if not isinstance(metadata_value, list):
        raise TypeError("annotation bundle metadata must be a list")
    results = tuple(
        AnnotationResult(
            variant_id=str(item["variant_id"]),
            provider=str(item["provider"]),
            model=str(item["model"]),
            score_name=str(item["score_name"]),
            status=AnnotationStatus(str(item["status"])),
            dataset_revision=str(item["dataset_revision"]),
            numeric_value=item.get("numeric_value"),
            text_value=item.get("text_value"),
            tissue=item.get("tissue"),
            ontology_term=item.get("ontology_term"),
            track=item.get("track"),
            failure_reason=item.get("failure_reason"),
        )
        for item in results_value
        if isinstance(item, dict)
    )
    if len(results) != len(results_value):
        raise TypeError("annotation bundle result records must be objects")
    issues = tuple(
        AnnotationIssue(
            severity=AnnotationIssueSeverity(str(item["severity"])),
            code=str(item["code"]),
            message=str(item["message"]),
            variant_id=item.get("variant_id"),
            model=item.get("model"),
        )
        for item in issues_value
        if isinstance(item, dict)
    )
    if len(issues) != len(issues_value):
        raise TypeError("annotation bundle issue records must be objects")
    metadata: list[tuple[str, str]] = []
    for item in metadata_value:
        if not isinstance(item, list) or len(item) != 2:
            raise TypeError("annotation metadata entries must be two-item lists")
        metadata.append((str(item[0]), str(item[1])))
    bundle = AnnotationBundle(
        provider=str(record["provider"]),
        provider_version=str(record["provider_version"]),
        dataset_revision=str(record["dataset_revision"]),
        input_manifest_sha256=str(record["input_manifest_sha256"]),
        results=results,
        issues=issues,
        metadata=tuple(metadata),
    )
    if record.get("bundle_id") != bundle.bundle_id:
        raise ValueError("annotation bundle identifier is not reproducible")
    return bundle


def _read_jsonl(path: Path) -> list[dict[str, object]]:
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"missing or unsafe JSONL file: {path}")
    records: list[dict[str, object]] = []
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8").splitlines(),
        start=1,
    ):
        if not line.strip():
            continue
        try:
            value = json.loads(line)
        except json.JSONDecodeError as exc:
            raise AnnotationError(
                f"invalid annotation JSONL at {path}:{line_number}"
            ) from exc
        if not isinstance(value, dict):
            raise AnnotationError(
                f"annotation JSONL record must be an object at {path}:{line_number}"
            )
        records.append(value)
    return records


def _verify_csv(
    path: Path,
    fields: tuple[str, ...],
    records: list[dict[str, object]],
) -> None:
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"missing or unsafe CSV file: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != fields:
            raise AnnotationError(f"annotation CSV header is invalid: {path}")
        observed = list(reader)
    expected = [
        {field: "" if record.get(field) is None else str(record.get(field))
         for field in fields}
        for record in records
    ]
    if observed != expected:
        raise AnnotationError(
            f"annotation CSV disagrees with the canonical bundle: {path.name}"
        )

def _write_results_csv(path: Path, bundle: AnnotationBundle) -> None:
    fields = (
        "variant_id",
        "provider",
        "model",
        "score_name",
        "status",
        "dataset_revision",
        "numeric_value",
        "text_value",
        "tissue",
        "ontology_term",
        "track",
        "failure_reason",
    )
    _write_csv(
        path,
        fields,
        [item.to_record() for item in bundle.results],
    )


def _write_issues_csv(path: Path, bundle: AnnotationBundle) -> None:
    fields = ("severity", "code", "message", "variant_id", "model")
    _write_csv(
        path,
        fields,
        [item.to_record() for item in bundle.issues],
    )


def _write_csv(
    path: Path,
    fields: tuple[str, ...],
    records: list[dict[str, object]],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    field: "" if record.get(field) is None else record.get(field)
                    for field in fields
                }
            )


def _write_jsonl(path: Path, records: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True, separators=(",", ":")))
            handle.write("\n")


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _read_json(path: Path) -> dict[str, object]:
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnnotationError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise AnnotationError(f"JSON file must contain an object: {path}")
    return value


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
