"""Atomic, auditable output writer for normalized variant bundles."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .models import VariantInputBundle


class OutputExistsError(FileExistsError):
    """Raised when normalization output would overwrite an existing path."""


class UnsafeOverwriteError(OutputExistsError):
    """Raised when --force targets a path not created by this writer."""


def write_variant_bundle(
    bundle: VariantInputBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write canonical JSONL, review CSVs, issues, and a hashed manifest."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise OutputExistsError(
                "output directory already exists; pass overwrite=True to replace it: "
                f"{target}"
            )
        _validate_safe_overwrite_target(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.tmp-", dir=str(target.parent))
    )
    try:
        _write_jsonl(
            staging / "protein_substitutions.jsonl",
            (record.to_record() for record in bundle.protein_substitutions),
        )
        _write_jsonl(
            staging / "genomic_alleles.jsonl",
            (record.to_record() for record in bundle.genomic_alleles),
        )
        _write_jsonl(
            staging / "transcript_consequences.jsonl",
            (record.to_record() for record in bundle.transcript_consequences),
        )
        _write_jsonl(
            staging / "protein_consequences.jsonl",
            (record.to_record() for record in bundle.protein_consequences),
        )
        _write_jsonl(
            staging / "source_links.jsonl",
            (record.to_record() for record in bundle.source_links),
        )
        _write_jsonl(
            staging / "input_issues.jsonl",
            (record.to_record() for record in bundle.issues),
        )
        _write_review_csvs(bundle, staging)
        output_hashes = {
            path.name: _sha256(path)
            for path in sorted(staging.iterdir())
            if path.is_file()
        }
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "normalization_scope": {
                "minimal_vcf_representation": True,
                "reference_backed_left_alignment": False,
                "genomic_allele_reconstruction_from_protein_change": False,
                "sample_values_retained": False,
            },
            "summary": bundle.summary(),
            "metadata": dict(bundle.metadata),
            "output_sha256": output_hashes,
        }
        (staging / "normalization_manifest.json").write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
        return target
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise


def _validate_safe_overwrite_target(target: Path) -> None:
    if target.is_symlink():
        raise UnsafeOverwriteError("--force will not replace a symbolic link")
    if not target.is_dir():
        raise UnsafeOverwriteError(
            "--force will not replace a file; choose a new output directory"
        )
    entries = list(target.iterdir())
    if not entries:
        return
    manifest_path = target / "normalization_manifest.json"
    if not manifest_path.is_file():
        raise UnsafeOverwriteError(
            "--force will replace only an empty directory or a directory containing "
            "a COMAVI normalization_manifest.json"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise UnsafeOverwriteError(
            "existing normalization manifest is unreadable; refusing --force"
        ) from exc
    engine = str(manifest.get("engine_version", ""))
    scope = manifest.get("normalization_scope")
    summary = manifest.get("summary")
    output_hashes = manifest.get("output_sha256")
    if (
        not engine.startswith(("8.", "9."))
        or not isinstance(scope, dict)
        or not isinstance(summary, dict)
        or not isinstance(output_hashes, dict)
    ):
        raise UnsafeOverwriteError(
            "existing directory is not a recognized COMAVI v8 normalization bundle"
        )
    expected_names = set(output_hashes) | {"normalization_manifest.json"}
    observed_names = {entry.name for entry in entries}
    unexpected = sorted(observed_names - expected_names)
    if unexpected:
        raise UnsafeOverwriteError(
            "existing normalization directory contains untracked files; refusing "
            "--force: " + ", ".join(unexpected)
        )


def _write_jsonl(path: Path, records: Iterable[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True, separators=(",", ":")))
            handle.write("\n")


def _write_review_csvs(bundle: VariantInputBundle, directory: Path) -> None:
    _write_csv(
        directory / "protein_substitutions.csv",
        [
            {
                "variant_id": record.variant_id,
                "gene": record.gene,
                "protein_accession": (
                    record.protein_accession.display
                    if record.protein_accession is not None
                    else ""
                ),
                "ref_aa": record.reference_amino_acid,
                "position": record.protein_position,
                "alt_aa": record.alternate_amino_acid,
                "hgvsp_short": record.hgvsp_short,
                "submitted_label": record.submitted_label or "",
            }
            for record in bundle.protein_substitutions
        ],
        fieldnames=(
            "variant_id",
            "gene",
            "protein_accession",
            "ref_aa",
            "position",
            "alt_aa",
            "hgvsp_short",
            "submitted_label",
        ),
    )
    _write_csv(
        directory / "genomic_alleles.csv",
        [
            {
                "allele_id": record.allele_id,
                "genome_build": record.genome_build.value,
                "chromosome": record.chromosome,
                "position_1based": record.position_1based,
                "reference": record.reference,
                "alternate": record.alternate,
                "variant_kind": record.kind.value,
                "canonical_key": record.canonical_key,
            }
            for record in bundle.genomic_alleles
        ],
        fieldnames=(
            "allele_id",
            "genome_build",
            "chromosome",
            "position_1based",
            "reference",
            "alternate",
            "variant_kind",
            "canonical_key",
        ),
    )
    _write_csv(
        directory / "input_issues.csv",
        [record.to_record() for record in bundle.issues],
        fieldnames=(
            "severity",
            "code",
            "message",
            "source_name",
            "line_number",
            "field_name",
            "record_label",
        ),
    )


def _write_csv(
    path: Path,
    rows: list[dict[str, object]],
    *,
    fieldnames: tuple[str, ...],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
