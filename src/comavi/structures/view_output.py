"""Atomic, reviewable output bundles for deterministic analysis views."""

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
from .view_preparation import PreparedViewArtifacts

_SCOPE = "analysis_view_preparation_v1"
_MANIFEST = "analysis_view_manifest.json"
_PDB_NAME = "prepared_view.pdb"


class AnalysisViewOutputExistsError(ValueError):
    """Raised when a prepared-view bundle cannot be replaced safely."""


def write_prepared_analysis_view(
    artifacts: PreparedViewArtifacts,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a deterministic analysis-view bundle atomically.

    A blocked view intentionally contains no PDB file.  Its issues, chain map,
    residue checks, and provenance are still written for review.
    """

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise AnalysisViewOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        _validate_existing_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        prepared = artifacts.prepared_view
        _write_json(
            staging / "analysis_view_specification.json",
            _specification_input_record(artifacts),
        )
        _write_json(
            staging / "prepared_analysis_view.json",
            prepared.to_record(),
        )
        _write_json(staging / "view_summary.json", prepared.summary())

        _write_jsonl(
            staging / "chain_assignments.jsonl",
            (item.to_record() for item in prepared.chain_assignments),
        )
        _write_chain_assignments_csv(
            staging / "chain_assignments.csv", artifacts
        )
        _write_jsonl(
            staging / "exported_residues.jsonl",
            (item.to_record() for item in prepared.exported_residues),
        )
        _write_exported_residues_csv(
            staging / "exported_residues.csv", artifacts
        )
        _write_jsonl(
            staging / "altloc_selections.jsonl",
            (item.to_record() for item in prepared.altloc_selections),
        )
        _write_altloc_selections_csv(
            staging / "altloc_selections.csv", artifacts
        )
        _write_jsonl(
            staging / "required_residue_checks.jsonl",
            (item.to_record() for item in prepared.required_residue_checks),
        )
        _write_required_checks_csv(
            staging / "required_residue_checks.csv", artifacts
        )
        _write_jsonl(
            staging / "view_issues.jsonl",
            (item.to_record() for item in prepared.issues),
        )
        _write_issues_csv(staging / "view_issues.csv", artifacts)
        _write_removed_components_csv(
            staging / "removed_components.csv", artifacts
        )

        if artifacts.pdb_text is not None:
            pdb_bytes = artifacts.pdb_text.encode("ascii")
            observed_sha = hashlib.sha256(pdb_bytes).hexdigest()
            if observed_sha != prepared.pdb_sha256:
                raise ValueError(
                    "prepared PDB text does not match PreparedAnalysisView SHA-256"
                )
            (staging / _PDB_NAME).write_bytes(pdb_bytes)
        elif prepared.pdb_sha256 is not None or prepared.pdb_atom_count != 0:
            raise ValueError(
                "blocked view metadata is inconsistent with absent PDB text"
            )

        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "preparation_scope": _SCOPE,
                "summary": prepared.summary(),
                "source": {
                    "name": prepared.source_name,
                    "sha256": prepared.source_sha256,
                    "inspection_manifest_sha256": (
                        prepared.source_inspection_manifest_sha256
                    ),
                    "assembly_manifest_sha256": prepared.assembly_manifest_sha256,
                    "reference_mapping_manifest_sha256": (
                        prepared.reference_mapping_manifest_sha256
                    ),
                    "specification_name": prepared.specification_name,
                    "specification_sha256": prepared.specification_sha256,
                },
                "pdb": {
                    "emitted": artifacts.pdb_text is not None,
                    "file_name": _PDB_NAME if artifacts.pdb_text is not None else None,
                    "sha256": prepared.pdb_sha256,
                    "atom_count": prepared.pdb_atom_count,
                },
                "scientific_contract": {
                    "foldx_invoked": False,
                    "wild_type_identity_required_when_declared": True,
                    "partners_inferred_all_versus_all": False,
                    "blocked_view_emits_pdb": False,
                },
                "limitations": [
                    "This stage prepares coordinates but does not invoke FoldX.",
                    "Global cryo-EM resolution is provenance, not a residue-level "
                    "confidence substitute.",
                    "Retained ligands or ions still require FoldX parameter review.",
                    "Protein-DNA energetic interpretation remains outside this stage.",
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



def _specification_input_record(artifacts: PreparedViewArtifacts) -> dict[str, object]:
    """Serialize the normalized specification in the accepted input schema."""

    specification = artifacts.specification
    return {
        "name": specification.name,
        "included_component_ids": list(specification.included_component_ids),
        "supported_axes": sorted(
            item.value for item in specification.supported_axes
        ),
        "target_component_id": specification.target_component_id,
        "partner_groups": [
            {
                "label": item.label,
                "member_component_ids": list(item.member_component_ids),
            }
            for item in specification.partner_groups
        ],
        "nucleic_acid_component_ids": list(
            specification.nucleic_acid_component_ids
        ),
        "retained_nonpolymer_ids": list(
            specification.retained_nonpolymer_ids
        ),
        "required_reference_residues": [
            {
                "assembly_component_id": item.assembly_component_id,
                "protein_accession": item.protein_accession.display,
                "reference_position": item.reference_position,
                "expected_amino_acid": item.expected_amino_acid,
                "label": item.label,
            }
            for item in specification.required_reference_residues
        ],
        "altloc_policy": specification.altloc_policy.value,
        "require_all_protein_mappings": (
            specification.require_all_protein_mappings
        ),
        "notes": list(specification.notes),
    }

def _write_chain_assignments_csv(
    path: Path, artifacts: PreparedViewArtifacts
) -> None:
    fields = [
        "chain_assignment_id",
        "assembly_component_id",
        "source_component_id",
        "source_asym_id",
        "operator_ids_application_order",
        "polymer_type",
        "foldx_chain_id",
        "chain_order",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in artifacts.prepared_view.chain_assignments:
            writer.writerow(
                {
                    "chain_assignment_id": item.chain_assignment_id,
                    "assembly_component_id": item.assembly_component_id,
                    "source_component_id": item.source_component_id,
                    "source_asym_id": item.source_asym_id,
                    "operator_ids_application_order": ";".join(item.operator_ids),
                    "polymer_type": item.polymer_type.value,
                    "foldx_chain_id": item.foldx_chain_id,
                    "chain_order": item.chain_order,
                }
            )


def _write_exported_residues_csv(
    path: Path, artifacts: PreparedViewArtifacts
) -> None:
    fields = [
        "exported_residue_id",
        "assembly_component_id",
        "source_component_id",
        "observed_residue_id",
        "residue_name",
        "foldx_chain_id",
        "pdb_residue_number",
        "insertion_code",
        "numbering_source",
        "protein_accession",
        "reference_position",
        "reference_amino_acid",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in artifacts.prepared_view.exported_residues:
            writer.writerow(
                {
                    "exported_residue_id": item.exported_residue_id,
                    "assembly_component_id": item.assembly_component_id,
                    "source_component_id": item.source_component_id,
                    "observed_residue_id": item.observed_residue_id or "",
                    "residue_name": item.residue_name,
                    "foldx_chain_id": item.foldx_chain_id,
                    "pdb_residue_number": item.pdb_residue_number,
                    "insertion_code": item.insertion_code or "",
                    "numbering_source": item.numbering_source,
                    "protein_accession": (
                        item.protein_accession.display
                        if item.protein_accession is not None
                        else ""
                    ),
                    "reference_position": item.reference_position or "",
                    "reference_amino_acid": item.reference_amino_acid or "",
                }
            )


def _write_altloc_selections_csv(
    path: Path, artifacts: PreparedViewArtifacts
) -> None:
    fields = [
        "selection_id",
        "assembly_component_id",
        "residue_key",
        "candidate_altloc_ids",
        "selected_altloc_id",
        "retained_atom_count",
        "discarded_atom_count",
        "policy",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in artifacts.prepared_view.altloc_selections:
            writer.writerow(
                {
                    "selection_id": item.selection_id,
                    "assembly_component_id": item.assembly_component_id,
                    "residue_key": item.residue_key,
                    "candidate_altloc_ids": ";".join(item.candidate_altloc_ids),
                    "selected_altloc_id": item.selected_altloc_id or "",
                    "retained_atom_count": item.retained_atom_count,
                    "discarded_atom_count": item.discarded_atom_count,
                    "policy": item.policy.value,
                }
            )


def _write_required_checks_csv(
    path: Path, artifacts: PreparedViewArtifacts
) -> None:
    fields = [
        "requirement_id",
        "assembly_component_id",
        "status",
        "message",
        "observed_residue_id",
        "exported_residue_id",
        "reference_identity_confirmed",
        "backbone_complete",
        "sidechain_complete",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in artifacts.prepared_view.required_residue_checks:
            writer.writerow(
                {
                    "requirement_id": item.requirement_id,
                    "assembly_component_id": item.assembly_component_id,
                    "status": item.status.value,
                    "message": item.message,
                    "observed_residue_id": item.observed_residue_id or "",
                    "exported_residue_id": item.exported_residue_id or "",
                    "reference_identity_confirmed": str(
                        item.reference_identity_confirmed
                    ).lower(),
                    "backbone_complete": _optional_bool_cell(
                        item.backbone_complete
                    ),
                    "sidechain_complete": _optional_bool_cell(
                        item.sidechain_complete
                    ),
                }
            )


def _write_issues_csv(path: Path, artifacts: PreparedViewArtifacts) -> None:
    fields = [
        "severity",
        "code",
        "message",
        "assembly_component_id",
        "observed_residue_id",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for item in artifacts.prepared_view.issues:
            writer.writerow(item.to_record())


def _write_removed_components_csv(
    path: Path, artifacts: PreparedViewArtifacts
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["assembly_component_id"],
            lineterminator="\n",
        )
        writer.writeheader()
        for component_id in artifacts.prepared_view.removed_component_ids:
            writer.writerow({"assembly_component_id": component_id})


def _optional_bool_cell(value: bool | None) -> str:
    return "" if value is None else str(value).lower()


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
        path.name: _sha256_file(path)
        for path in sorted(root.iterdir())
        if path.is_file()
    }


def _validate_existing_for_overwrite(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise AnalysisViewOutputExistsError(
            "--force only replaces a regular analysis-view directory"
        )
    manifest_path = target / _MANIFEST
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise AnalysisViewOutputExistsError(
            f"existing directory lacks a safe {_MANIFEST}"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnalysisViewOutputExistsError(
            "existing analysis-view manifest is unreadable"
        ) from exc
    if manifest.get("preparation_scope") != _SCOPE:
        raise AnalysisViewOutputExistsError(
            "existing directory is not a recognized analysis-view bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict):
        raise AnalysisViewOutputExistsError(
            "existing analysis-view bundle has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(target.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise AnalysisViewOutputExistsError(
            "refusing --force because the analysis-view bundle contains non-file "
            "or symbolic-link entries: " + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise AnalysisViewOutputExistsError(
            "refusing --force because view contents differ from the manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for path in entries:
        if path.name == _MANIFEST:
            continue
        expected_hash = hashes.get(path.name)
        if not isinstance(expected_hash, str):
            raise AnalysisViewOutputExistsError(
                f"existing analysis-view bundle has no hash for {path.name}"
            )
        if _sha256_file(path) != expected_hash:
            raise AnalysisViewOutputExistsError(
                f"existing analysis-view file failed hash verification: {path.name}"
            )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
