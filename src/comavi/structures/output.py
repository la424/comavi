"""Atomic, reviewable output bundles for structure inspection."""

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
from .models import StructureInspectionBundle


class StructureOutputExistsError(ValueError):
    """Raised when safe output replacement cannot be guaranteed."""


def write_structure_inspection(
    bundle: StructureInspectionBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a structure-inspection bundle atomically."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise StructureOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        _validate_existing_bundle_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_json(
            staging / "structure_source.json",
            bundle.structure_source.to_record(),
        )
        _write_jsonl(
            staging / "assemblies.jsonl",
            (item.to_record() for item in bundle.assemblies),
        )
        _write_assemblies_csv(staging / "assemblies.csv", bundle)
        _write_jsonl(
            staging / "components.jsonl",
            (item.to_record() for item in bundle.components),
        )
        _write_components_csv(staging / "components.csv", bundle)
        _write_jsonl(
            staging / "observed_residues.jsonl",
            (item.to_record() for item in bundle.residues),
        )
        _write_residues_csv(staging / "observed_residues.csv", bundle)
        _write_jsonl(
            staging / "structure_issues.jsonl",
            (item.to_record() for item in bundle.issues),
        )
        _write_issues_csv(staging / "structure_issues.csv", bundle)
        _write_json(staging / "preflight_summary.json", bundle.summary())
        hashes = _hash_outputs(staging)
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "inspection_scope": "mmcif_source_preflight_v1",
            "summary": bundle.summary(),
            "parser": {
                "name": bundle.parser_name,
                "version": bundle.parser_version,
            },
            "source": {
                "name": bundle.source_name,
                "sha256": bundle.source_sha256,
            },
            "limitations": [
                "Assembly operator metadata is parsed, but non-identity assembly "
                "coordinate transformations are not generated in PR-03.",
                "Reference-protein residue mapping is not inferred from structure "
                "coordinates alone.",
                "Global experimental resolution is not treated as local side-chain "
                "confidence.",
                "No FoldX command is invoked by structure inspection.",
            ],
            "output_sha256": hashes,
        }
        _write_json(staging / "structure_inspection_manifest.json", manifest)
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _write_jsonl(path: Path, rows: Iterable[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True) + "\n")


def _write_assemblies_csv(path: Path, bundle: StructureInspectionBundle) -> None:
    fields = [
        "assembly_id",
        "selected",
        "details",
        "method_details",
        "oligomeric_details",
        "oligomeric_count",
        "asym_ids",
        "operator_expressions",
        "requires_coordinate_expansion",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for assembly in bundle.assemblies:
            writer.writerow(
                {
                    "assembly_id": assembly.assembly_id,
                    "selected": str(
                        assembly.assembly_id == bundle.selected_assembly_id
                    ).lower(),
                    "details": assembly.details or "",
                    "method_details": assembly.method_details or "",
                    "oligomeric_details": assembly.oligomeric_details or "",
                    "oligomeric_count": assembly.oligomeric_count or "",
                    "asym_ids": ";".join(assembly.asym_ids),
                    "operator_expressions": ";".join(
                        item.operator_expression for item in assembly.generators
                    ),
                    "requires_coordinate_expansion": str(
                        assembly.requires_coordinate_expansion
                    ).lower(),
                }
            )


def _write_components_csv(path: Path, bundle: StructureInspectionBundle) -> None:
    fields = [
        "component_id",
        "structure_id",
        "source_asym_id",
        "author_chain_ids",
        "entity_id",
        "copy_index",
        "label",
        "polymer_type",
        "gene",
        "gene_aliases",
        "sequence_accession",
        "entity_description",
        "chemical_component_id",
        "nonpolymer_class",
        "sequence_length",
        "atom_count",
        "modeled_residue_count",
        "in_selected_assembly",
        "retention_default",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for inspected in bundle.components:
            component = inspected.component
            writer.writerow(
                {
                    "component_id": component.component_id,
                    "structure_id": component.structure_id,
                    "source_asym_id": component.source_asym_id,
                    "author_chain_ids": ";".join(inspected.author_chain_ids),
                    "entity_id": component.entity_id or "",
                    "copy_index": component.copy_index,
                    "label": component.label,
                    "polymer_type": component.polymer_type.value,
                    "gene": component.gene or "",
                    "gene_aliases": ";".join(inspected.gene_aliases),
                    "sequence_accession": (
                        component.sequence_accession.display
                        if component.sequence_accession is not None
                        else ""
                    ),
                    "entity_description": inspected.entity_description or "",
                    "chemical_component_id": inspected.chemical_component_id or "",
                    "nonpolymer_class": (
                        inspected.nonpolymer_class.value
                        if inspected.nonpolymer_class is not None
                        else ""
                    ),
                    "sequence_length": (
                        len(inspected.polymer_sequence)
                        if inspected.polymer_sequence is not None
                        else ""
                    ),
                    "atom_count": inspected.atom_count,
                    "modeled_residue_count": inspected.modeled_residue_count,
                    "in_selected_assembly": (
                        ""
                        if inspected.in_selected_assembly is None
                        else str(inspected.in_selected_assembly).lower()
                    ),
                    "retention_default": inspected.retention_default,
                }
            )


def _write_residues_csv(path: Path, bundle: StructureInspectionBundle) -> None:
    fields = [
        "residue_id",
        "component_id",
        "source_asym_id",
        "polymer_type",
        "residue_name",
        "one_letter_code",
        "label_seq_id",
        "author_seq_id",
        "insertion_code",
        "model_number",
        "atom_count",
        "atom_names",
        "altloc_ids",
        "mean_occupancy",
        "minimum_occupancy",
        "backbone_complete",
        "sidechain_complete",
        "quality_flags",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for residue in bundle.residues:
            writer.writerow(
                {
                    "residue_id": residue.residue_id,
                    "component_id": residue.component_id,
                    "source_asym_id": residue.source_asym_id,
                    "polymer_type": residue.polymer_type.value,
                    "residue_name": residue.residue_name,
                    "one_letter_code": residue.one_letter_code or "",
                    "label_seq_id": residue.label_seq_id or "",
                    "author_seq_id": (
                        residue.author_seq_id
                        if residue.author_seq_id is not None
                        else ""
                    ),
                    "insertion_code": residue.insertion_code or "",
                    "model_number": residue.model_number,
                    "atom_count": len(residue.atom_names),
                    "atom_names": ";".join(residue.atom_names),
                    "altloc_ids": ";".join(residue.altloc_ids),
                    "mean_occupancy": (
                        "" if residue.mean_occupancy is None else residue.mean_occupancy
                    ),
                    "minimum_occupancy": (
                        ""
                        if residue.minimum_occupancy is None
                        else residue.minimum_occupancy
                    ),
                    "backbone_complete": _optional_bool(residue.backbone_complete),
                    "sidechain_complete": _optional_bool(residue.sidechain_complete),
                    "quality_flags": ";".join(residue.quality_flags),
                }
            )


def _write_issues_csv(path: Path, bundle: StructureInspectionBundle) -> None:
    fields = [
        "severity",
        "code",
        "message",
        "source_name",
        "source_asym_id",
        "entity_id",
        "residue_label",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for issue in bundle.issues:
            writer.writerow(issue.to_record())


def _optional_bool(value: bool | None) -> str:
    return "" if value is None else str(value).lower()


def _hash_outputs(directory: Path) -> dict[str, str]:
    hashes: dict[str, str] = {}
    for path in sorted(directory.iterdir()):
        if not path.is_file():
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        hashes[path.name] = digest
    return hashes


def _validate_existing_bundle_for_overwrite(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise StructureOutputExistsError(
            "--force only replaces a regular COMAVI structure-inspection directory"
        )
    manifest_path = target / "structure_inspection_manifest.json"
    if not manifest_path.is_file():
        raise StructureOutputExistsError(
            "existing directory lacks structure_inspection_manifest.json"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise StructureOutputExistsError(
            "existing structure-inspection manifest is unreadable"
        ) from exc
    if manifest.get("inspection_scope") != "mmcif_source_preflight_v1":
        raise StructureOutputExistsError(
            "existing directory is not a recognized COMAVI structure bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict):
        raise StructureOutputExistsError("existing bundle has no output hash registry")
    expected = set(hashes) | {"structure_inspection_manifest.json"}
    actual = {path.name for path in target.iterdir() if path.is_file()}
    if actual != expected:
        extra = sorted(actual - expected)
        missing = sorted(expected - actual)
        raise StructureOutputExistsError(
            "refusing --force because bundle contents differ from its manifest; "
            f"extra={extra}, missing={missing}"
        )
    for path in target.iterdir():
        if path.is_symlink():
            raise StructureOutputExistsError(
                "refusing --force because the existing bundle contains a symlink"
            )
