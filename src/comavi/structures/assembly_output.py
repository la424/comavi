"""Atomic output bundles for biological-assembly realization."""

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
from .assembly_models import AssemblyRealizationBundle

_SCOPE = "biological_assembly_realization_v1"
_MANIFEST = "assembly_realization_manifest.json"


class AssemblyOutputExistsError(ValueError):
    """Raised when a realization bundle cannot be replaced safely."""


def write_assembly_realization(
    bundle: AssemblyRealizationBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a biological-assembly realization bundle atomically."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise AssemblyOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        _validate_existing_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_jsonl(
            staging / "operators.jsonl",
            (item.to_record() for item in bundle.operators),
        )
        _write_operators_csv(staging / "operators.csv", bundle)
        _write_jsonl(
            staging / "assembly_components.jsonl",
            (item.to_record() for item in bundle.components),
        )
        _write_components_csv(staging / "assembly_components.csv", bundle)
        _write_jsonl(
            staging / "assembly_issues.jsonl",
            (item.to_record() for item in bundle.issues),
        )
        _write_issues_csv(staging / "assembly_issues.csv", bundle)
        _write_json(staging / "assembly_summary.json", bundle.summary())
        _write_json(
            staging / "analysis_view_template.json",
            {
                "name": "replace_with_biological_view_name",
                "included_component_ids": [],
                "supported_axes": ["complex_folding"],
                "target_component_id": None,
                "partner_groups": [],
                "nucleic_acid_component_ids": [],
                "retained_nonpolymer_ids": [],
                "required_reference_residues": [],
                "altloc_policy": "highest_residue_occupancy",
                "require_all_protein_mappings": True,
                "notes": (
                    "Copy assembly_component_id values from assembly_components.csv. "
                    "COMAVI never infers all-versus-all partners."
                ),
            },
        )
        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "realization_scope": _SCOPE,
                "summary": bundle.summary(),
                "source": {
                    "name": bundle.source_name,
                    "sha256": bundle.source_sha256,
                    "inspection_manifest_sha256": (
                        bundle.source_inspection_manifest_sha256
                    ),
                },
                "parser": {
                    "name": bundle.parser_name,
                    "version": bundle.parser_version,
                },
                "limitations": [
                    "This stage realizes assembly component identities and Cartesian "
                    "operators but does not yet run FoldX.",
                    "Coordinates are transformed only when an explicit analysis view "
                    "is prepared.",
                    "Oligomeric-count metadata are advisory because archive conventions "
                    "may exclude ligands or use entry-specific definitions.",
                ],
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


def _write_operators_csv(path: Path, bundle: AssemblyRealizationBundle) -> None:
    fields = [
        "operator_id",
        "transform_id",
        "operator_type",
        "name",
        "symmetry_operation",
        "matrix_1_1",
        "matrix_1_2",
        "matrix_1_3",
        "vector_1",
        "matrix_2_1",
        "matrix_2_2",
        "matrix_2_3",
        "vector_2",
        "matrix_3_1",
        "matrix_3_2",
        "matrix_3_3",
        "vector_3",
        "is_identity",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.operators:
            row: dict[str, object] = {
                "operator_id": item.operator_id,
                "transform_id": item.transform_id,
                "operator_type": item.operator_type or "",
                "name": item.name or "",
                "symmetry_operation": item.symmetry_operation or "",
                "is_identity": str(item.is_identity).lower(),
            }
            for index in range(3):
                for column in range(3):
                    row[f"matrix_{index + 1}_{column + 1}"] = item.matrix[index][column]
                row[f"vector_{index + 1}"] = item.vector[index]
            writer.writerow(row)


def _write_components_csv(path: Path, bundle: AssemblyRealizationBundle) -> None:
    fields = [
        "assembly_component_id",
        "structure_id",
        "assembly_id",
        "source_component_id",
        "source_asym_id",
        "source_entity_id",
        "source_author_chain_id",
        "polymer_type",
        "label",
        "copy_index",
        "operator_ids_application_order",
        "is_identity_transform",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in bundle.components:
            writer.writerow(
                {
                    "assembly_component_id": item.assembly_component_id,
                    "structure_id": item.structure_id,
                    "assembly_id": item.assembly_id,
                    "source_component_id": item.source_component_id,
                    "source_asym_id": item.source_asym_id,
                    "source_entity_id": item.source_entity_id or "",
                    "source_author_chain_id": item.source_author_chain_id or "",
                    "polymer_type": item.polymer_type.value,
                    "label": item.label,
                    "copy_index": item.copy_index,
                    "operator_ids_application_order": ";".join(item.operator_ids),
                    "is_identity_transform": str(
                        item.is_identity_transform
                    ).lower(),
                }
            )


def _write_issues_csv(path: Path, bundle: AssemblyRealizationBundle) -> None:
    fields = [
        "severity",
        "code",
        "message",
        "source_asym_id",
        "operator_expression",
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


def _hash_outputs(root: Path) -> dict[str, str]:
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.iterdir())
        if path.is_file()
    }


def _validate_existing_for_overwrite(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise AssemblyOutputExistsError(
            "--force only replaces a regular assembly-realization directory"
        )
    manifest_path = target / _MANIFEST
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise AssemblyOutputExistsError(
            f"existing directory lacks a safe {_MANIFEST}"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AssemblyOutputExistsError(
            "existing assembly-realization manifest is unreadable"
        ) from exc
    if manifest.get("realization_scope") != _SCOPE:
        raise AssemblyOutputExistsError(
            "existing directory is not a recognized assembly-realization bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict):
        raise AssemblyOutputExistsError(
            "existing realization bundle has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(target.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise AssemblyOutputExistsError(
            "refusing --force because the realization bundle contains non-file "
            "or symbolic-link entries: " + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise AssemblyOutputExistsError(
            "refusing --force because realization contents differ from the manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for path in entries:
        if path.name == _MANIFEST:
            continue
        expected_hash = hashes.get(path.name)
        if not isinstance(expected_hash, str):
            raise AssemblyOutputExistsError(
                f"existing realization bundle has no hash for {path.name}"
            )
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected_hash:
            raise AssemblyOutputExistsError(
                f"existing realization file failed hash verification: {path.name}"
            )
