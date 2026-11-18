"""Atomic output bundles for protein-DNA contact geometry."""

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
from .bundle_io import load_protein_dna_geometry
from .errors import ProteinDNAGeometryOutputExistsError
from .models import ProteinDNAGeometryBundle

_SCOPE = "protein_dna_contact_geometry_v1"
_MANIFEST = "protein_dna_geometry_manifest.json"


def write_protein_dna_geometry(
    bundle: ProteinDNAGeometryBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a deterministic, hashed geometry bundle atomically."""

    target = Path(output_directory)
    if target.is_symlink():
        raise ProteinDNAGeometryOutputExistsError(
            f"output path is a symbolic link and will not be replaced: {target}"
        )
    if target.exists():
        if not overwrite:
            raise ProteinDNAGeometryOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        load_protein_dna_geometry(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_json(staging / "protein_dna_geometry.json", bundle.result.to_record())
        _write_json(
            staging / "protein_dna_geometry_summary.json",
            bundle.result.summary(),
        )
        _write_jsonl(
            staging / "contact_pairs.jsonl",
            (item.to_record() for item in bundle.contact_pairs),
        )
        _write_contact_pairs_csv(staging / "contact_pairs.csv", bundle)
        _write_jsonl(
            staging / "residue_geometry.jsonl",
            (item.to_record() for item in bundle.residue_summaries),
        )
        _write_residues_csv(staging / "residue_geometry.csv", bundle)
        _write_jsonl(
            staging / "nucleotide_geometry.jsonl",
            (item.to_record() for item in bundle.nucleotide_summaries),
        )
        _write_nucleotides_csv(staging / "nucleotide_geometry.csv", bundle)
        _write_jsonl(
            staging / "geometry_issues.jsonl",
            (item.to_record() for item in bundle.result.issues),
        )
        _write_issues_csv(staging / "geometry_issues.csv", bundle)
        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "geometry_scope": _SCOPE,
                "summary": bundle.result.summary(),
                "source": {
                    "analysis_view_manifest_sha256": (
                        bundle.result.analysis_view_manifest_sha256
                    ),
                    "view_id": bundle.result.view_id,
                },
                "scientific_contract": {
                    "foldx_invoked": False,
                    "energetic_effect_estimated": False,
                    "target_component_explicit": True,
                    "nucleic_acid_components_explicit": True,
                    "hydrogen_bond_geometry_validated": False,
                    "salt_bridge_geometry_validated": False,
                    "wild_type_coordinates_only": True,
                    "mutant_coordinates_evaluated": False,
                },
                "limitations": [
                    "This stage reports heavy-atom geometry and does not estimate "
                    "binding free energy.",
                    "Polar-close and salt-bridge-compatible labels are distance- "
                    "and atom-type screens, not complete geometric or protonation "
                    "assignments.",
                    "Residues outside the nearby cutoff are reported with a lower "
                    "distance bound unless they were declared required residues.",
                    "Mutation-induced coordinate changes require a separately "
                    "validated mutant-coordinate workflow.",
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


def _write_contact_pairs_csv(path: Path, bundle: ProteinDNAGeometryBundle) -> None:
    fields = [
        "contact_pair_id",
        "target_component_id",
        "exported_residue_id",
        "protein_accession",
        "reference_position",
        "reference_amino_acid",
        "protein_chain_id",
        "protein_residue_number",
        "protein_insertion_code",
        "protein_residue_name",
        "protein_atom_name",
        "protein_element",
        "nucleic_acid_component_id",
        "nucleotide_id",
        "dna_chain_id",
        "dna_residue_number",
        "dna_insertion_code",
        "dna_residue_name",
        "dna_atom_name",
        "dna_element",
        "dna_region",
        "distance_angstrom",
        "polar_close_contact",
        "salt_bridge_compatible",
    ]
    _write_csv(path, fields, (item.to_record() for item in bundle.contact_pairs))


def _write_residues_csv(path: Path, bundle: ProteinDNAGeometryBundle) -> None:
    fields = [
        "residue_summary_id",
        "target_component_id",
        "exported_residue_id",
        "protein_accession",
        "reference_position",
        "reference_amino_acid",
        "protein_chain_id",
        "protein_residue_number",
        "protein_insertion_code",
        "protein_residue_name",
        "required_residue",
        "distance_status",
        "proximity_class",
        "minimum_distance_angstrom",
        "distance_lower_bound_angstrom",
        "nearest_nucleotide_id",
        "direct_atom_pair_count",
        "contacted_nucleotide_ids",
        "phosphate_pair_count",
        "sugar_pair_count",
        "base_pair_count",
        "unknown_region_pair_count",
        "polar_close_contact_count",
        "salt_bridge_compatible_count",
    ]
    rows = []
    for item in bundle.residue_summaries:
        row = item.to_record()
        row["contacted_nucleotide_ids"] = ";".join(item.contacted_nucleotide_ids)
        rows.append(row)
    _write_csv(path, fields, rows)


def _write_nucleotides_csv(path: Path, bundle: ProteinDNAGeometryBundle) -> None:
    fields = [
        "nucleotide_summary_id",
        "nucleic_acid_component_id",
        "nucleotide_id",
        "dna_chain_id",
        "dna_residue_number",
        "dna_insertion_code",
        "dna_residue_name",
        "minimum_distance_angstrom",
        "distance_lower_bound_angstrom",
        "direct_atom_pair_count",
        "contacted_exported_residue_ids",
        "phosphate_pair_count",
        "sugar_pair_count",
        "base_pair_count",
        "unknown_region_pair_count",
        "polar_close_contact_count",
        "salt_bridge_compatible_count",
    ]
    rows = []
    for item in bundle.nucleotide_summaries:
        row = item.to_record()
        row["contacted_exported_residue_ids"] = ";".join(
            item.contacted_exported_residue_ids
        )
        rows.append(row)
    _write_csv(path, fields, rows)


def _write_issues_csv(path: Path, bundle: ProteinDNAGeometryBundle) -> None:
    fields = ["severity", "code", "message", "exported_residue_id", "nucleotide_id"]
    _write_csv(path, fields, (item.to_record() for item in bundle.result.issues))


def _write_csv(
    path: Path,
    fields: list[str],
    rows: Iterable[dict[str, object]],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: _csv_value(row.get(field)) for field in fields})


def _csv_value(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return value


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def _write_jsonl(path: Path, records: Iterable[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True, allow_nan=False) + "\n")


def _hash_outputs(root: Path) -> dict[str, str]:
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.iterdir(), key=lambda item: item.name)
        if path.is_file()
    }
