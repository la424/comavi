"""Atomic, reviewable output for FoldX DNAContact capture verification."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any, Iterable

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXDNAContactOutputExistsError
from .foldx_contact_bundle_io import load_foldx_dnacontact_verification
from .foldx_contact_models import FoldXDNAContactCaptureBundle

_SCOPE = "foldx_dnacontact_membership_verification_v1"
_MANIFEST = "foldx_dnacontact_verification_manifest.json"


def write_foldx_dnacontact_verification(
    bundle: FoldXDNAContactCaptureBundle,
    output_directory: str | Path,
    *,
    capture_context: dict[str, Any],
    prepared_fxout: bytes,
    repaired_fxout: bytes,
    overwrite: bool = False,
) -> Path:
    """Write an atomic DNAContact verification bundle with full provenance."""

    target = Path(output_directory)
    if target.is_symlink():
        raise FoldXDNAContactOutputExistsError(
            f"output path is a symbolic link and will not be replaced: {target}"
        )
    if target.exists():
        if not overwrite:
            raise FoldXDNAContactOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        load_foldx_dnacontact_verification(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        result = bundle.result
        _write_json(
            staging / "foldx_dnacontact_verification.json",
            result.to_record(),
        )
        _write_json(
            staging / "foldx_dnacontact_verification_summary.json",
            result.summary(),
        )
        _write_json(staging / "capture_context.json", capture_context)
        (staging / "source_prepared_DNAContact.fxout").write_bytes(
            prepared_fxout
        )
        (staging / "source_repaired_DNAContact.fxout").write_bytes(
            repaired_fxout
        )
        _write_parsed_sections(staging, bundle)
        _write_mapped_residues(staging, bundle)
        _write_comparisons(staging, bundle)
        _write_sensitivities(staging, bundle)
        _write_json(
            staging / "repair_coordinate_summary.json",
            result.repair_summary.to_record(),
        )
        _write_required_evidence(staging, bundle)
        _write_issues(staging, bundle)
        (staging / "SCIENTIFIC_ADJUDICATION.md").write_text(
            _scientific_adjudication(bundle),
            encoding="utf-8",
        )
        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "verification_scope": _SCOPE,
                "summary": result.summary(),
                "source": {
                    "analysis_view_manifest_sha256": (
                        result.analysis_view_manifest_sha256
                    ),
                    "geometry_manifest_sha256": result.geometry_manifest_sha256,
                    "foldx_binary_name": result.foldx_binary_name,
                    "foldx_binary_sha256": result.foldx_binary_sha256,
                    "capture_id": result.capture_id,
                },
                "scientific_contract": {
                    "foldx_dnacontact_invoked": True,
                    "residue_membership_interpreted": True,
                    "residue_pairs_inferred": False,
                    "foldx_distances_reported": False,
                    "binding_energy_estimated": False,
                    "mutation_effect_estimated": False,
                    "isds_v1_modified": False,
                    "prepared_and_repaired_states_retained": True,
                    "primary_coordinate_state": "repaired",
                    "independent_geometry_comparator": True,
                },
                "limitations": [
                    "FoldX DNAContact rows are independent residue sets and are "
                    "not interpreted as protein-nucleotide pairs.",
                    "DNAContact does not provide residue-pair distances, binding "
                    "free energies, or mutation effects.",
                    "The repaired-coordinate result is primary only for "
                    "consistency with downstream FoldX workflows; the prepared "
                    "result remains visible as a sensitivity analysis.",
                    "The independent comparator is a declared heavy-atom distance "
                    "screen and does not define the undocumented FoldX contact "
                    "criterion.",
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


def _write_parsed_sections(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    rows: list[dict[str, object]] = []
    for output in bundle.result.parsed_outputs:
        for section in output.sections:
            row = {
                "coordinate_state": output.coordinate_state.value,
                "output_id": output.output_id,
                "source_file_name": output.source_file_name,
                "source_sha256": output.source_sha256,
                "section": section.section.value,
                "section_id": section.section_id,
                "dna_chain_group": section.dna_chain_group,
                "protein_chain_group": section.protein_chain_group,
                "dna_residue_count": len(section.dna_residues),
                "protein_residue_count": len(section.protein_residues),
                "dna_tokens": ";".join(item.token for item in section.dna_residues),
                "protein_tokens": ";".join(
                    item.token for item in section.protein_residues
                ),
            }
            rows.append(row)
    _write_jsonl(staging / "parsed_sections.jsonl", rows)
    _write_csv(
        staging / "parsed_sections.csv",
        [
            "coordinate_state",
            "output_id",
            "source_file_name",
            "source_sha256",
            "section",
            "section_id",
            "dna_chain_group",
            "protein_chain_group",
            "dna_residue_count",
            "protein_residue_count",
            "dna_tokens",
            "protein_tokens",
        ],
        rows,
    )


def _write_mapped_residues(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    rows = [item.to_record() for item in bundle.mapped_residues]
    _write_jsonl(staging / "mapped_residues.jsonl", rows)
    _write_csv(
        staging / "mapped_residues.csv",
        [
            "mapped_residue_id",
            "coordinate_state",
            "section",
            "polymer_kind",
            "token",
            "address_id",
            "chain_id",
            "residue_number",
            "insertion_code",
            "residue_symbol",
            "assembly_component_id",
            "exported_residue_id",
            "target_component",
            "required_residue",
            "protein_accession",
            "reference_position",
            "reference_amino_acid",
        ],
        rows,
    )


def _write_comparisons(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    rows = []
    for item in bundle.result.comparisons:
        row = item.to_record()
        row["foldx_only_ids"] = ";".join(item.foldx_only_ids)
        row["geometry_only_ids"] = ";".join(item.geometry_only_ids)
        rows.append(row)
    _write_jsonl(
        staging / "geometry_comparisons.jsonl",
        (item.to_record() for item in bundle.result.comparisons),
    )
    _write_csv(
        staging / "geometry_comparisons.csv",
        [
            "comparison_id",
            "coordinate_state",
            "scope",
            "foldx_residue_count",
            "geometry_residue_count",
            "intersection_count",
            "foldx_only_ids",
            "geometry_only_ids",
            "foldx_support_fraction",
            "geometry_coverage_fraction",
            "jaccard_fraction",
        ],
        rows,
    )


def _write_sensitivities(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    rows = []
    for item in bundle.result.coordinate_sensitivities:
        row = item.to_record()
        row["prepared_only_ids"] = ";".join(item.prepared_only_ids)
        row["repaired_only_ids"] = ";".join(item.repaired_only_ids)
        rows.append(row)
    _write_jsonl(
        staging / "coordinate_sensitivities.jsonl",
        (item.to_record() for item in bundle.result.coordinate_sensitivities),
    )
    _write_csv(
        staging / "coordinate_sensitivities.csv",
        [
            "sensitivity_id",
            "scope",
            "prepared_count",
            "repaired_count",
            "intersection_count",
            "prepared_only_ids",
            "repaired_only_ids",
            "jaccard_fraction",
        ],
        rows,
    )


def _write_required_evidence(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    records = [
        item.to_record() for item in bundle.result.required_residue_evidence
    ]
    _write_jsonl(staging / "required_residue_evidence.jsonl", records)
    _write_csv(
        staging / "required_residue_evidence.csv",
        [
            "evidence_id",
            "exported_residue_id",
            "assembly_component_id",
            "protein_accession",
            "reference_position",
            "reference_amino_acid",
            "chain_id",
            "residue_number",
            "insertion_code",
            "prepared_minimum_distance_angstrom",
            "repaired_minimum_distance_angstrom",
            "prepared_geometry_direct",
            "repaired_geometry_direct",
            "prepared_foldx_contact",
            "repaired_foldx_contact",
            "prepared_conclusion",
            "repaired_conclusion",
        ],
        records,
    )


def _write_issues(
    staging: Path,
    bundle: FoldXDNAContactCaptureBundle,
) -> None:
    records = [item.to_record() for item in bundle.result.issues]
    _write_jsonl(staging / "dnacontact_issues.jsonl", records)
    _write_csv(
        staging / "dnacontact_issues.csv",
        [
            "severity",
            "code",
            "message",
            "coordinate_state",
            "relative_path",
        ],
        records,
    )


def _scientific_adjudication(bundle: FoldXDNAContactCaptureBundle) -> str:
    result = bundle.result
    summary = result.summary()
    comparisons = {
        (item.coordinate_state.value, item.scope.value): item
        for item in result.comparisons
    }
    sensitivities = {
        item.scope.value: item for item in result.coordinate_sensitivities
    }
    target_prepared = comparisons[("prepared", "target_protein")]
    target_repaired = comparisons[("repaired", "target_protein")]
    target_sensitivity = sensitivities["target_protein"]
    required_rows = []
    for item in result.required_residue_evidence:
        required_rows.append(
            "| "
            f"{item.protein_accession} {item.reference_amino_acid}"
            f"{item.reference_position} | "
            f"{item.prepared_minimum_distance_angstrom:.4f} | "
            f"{item.repaired_minimum_distance_angstrom:.4f} | "
            f"{item.prepared_foldx_contact} | "
            f"{item.repaired_foldx_contact} |"
        )
    required_table = "\n".join(required_rows) or "| None | — | — | — | — |"
    return (
        "# FoldX DNAContact scientific adjudication\n\n"
        f"**Status:** `{summary['status']}`  \n"
        f"**Specification:** `{result.specification}`  \n"
        f"**Primary coordinate state:** "
        f"`{result.primary_coordinate_state.value}`\n\n"
        "## Interpretation boundary\n\n"
        "FoldX DNAContact output is retained as qualitative residue-set "
        "membership. The protein and DNA rows are independent sets: they are "
        "not interpreted as residue pairs. The command reports neither "
        "distances nor binding energy, and this analysis does not estimate a "
        "mutation effect or alter ISDS-v1.\n\n"
        "## Independent geometry cross-check\n\n"
        f"Prepared target: {target_prepared.foldx_residue_count} FoldX residues; "
        f"{target_prepared.intersection_count} are contained in the independent "
        f"{result.direct_contact_cutoff_angstrom:g} Å heavy-atom set.  \n"
        f"Repaired target: {target_repaired.foldx_residue_count} FoldX residues; "
        f"{target_repaired.intersection_count} are contained in the independent "
        f"{result.direct_contact_cutoff_angstrom:g} Å heavy-atom set.  \n"
        "Prepared-versus-repaired target-set Jaccard: "
        f"{target_sensitivity.jaccard_fraction}.\n\n"
        "All FoldX-reported residues in this capture were checked against the "
        "reviewed COMAVI view and independent coordinate geometry. Prepared and "
        "repaired results remain separate because RepairPDB materially changes "
        "the target-protein contact membership.\n\n"
        "## Required variant residues\n\n"
        "| Residue | Prepared minimum distance (Å) | Repaired minimum distance "
        "(Å) | Prepared FoldX contact | Repaired FoldX contact |\n"
        "|---|---:|---:|---|---|\n"
        f"{required_table}\n\n"
        "## Decision\n\n"
        "DNAContact is suitable here as an auxiliary, qualitative membership "
        "annotation. It is not suitable as a protein-nucleotide pair table, a "
        "distance source, an energetic axis, or a mutation-effect score. "
        "Repaired-coordinate membership is primary only because downstream "
        "FoldX calculations use repaired coordinates; prepared-coordinate "
        "membership remains a required sensitivity analysis.\n"
    )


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
