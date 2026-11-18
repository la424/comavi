"""Atomic output writer for FoldX protein-DNA AnalyseComplex verification."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Iterable, Mapping

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXDNAContactError, FoldXDNAContactOutputExistsError
from .foldx_complex_models import FoldXComplexCaptureBundle

_SCOPE = "foldx_protein_dna_complex_verification_v1"
_MANIFEST = "foldx_protein_dna_complex_manifest.json"


def write_foldx_complex_verification(
    bundle: FoldXComplexCaptureBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write an atomic, self-verifying wild-type protein-DNA bundle."""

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
        from .foldx_complex_bundle_io import load_foldx_complex_verification

        load_foldx_complex_verification(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        result = bundle.result
        _write_json(staging / "foldx_protein_dna_complex.json", result.to_record())
        _write_json(
            staging / "foldx_protein_dna_complex_summary.json",
            result.summary(),
        )
        _write_json(staging / "capture_context.json", bundle.capture_context)
        _write_runs(staging, bundle)
        _write_grouping_comparisons(staging, bundle)
        _write_coordinate_sensitivity(staging, bundle)
        _write_interface_tokens(staging, bundle)
        _write_issues(staging, bundle)
        _write_retained_files(staging, bundle.retained_files)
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
                    "foldx_binary_name": result.foldx_binary_name,
                    "foldx_binary_sha256": result.foldx_binary_sha256,
                    "capture_id": result.capture_id,
                },
                "scientific_contract": {
                    "wild_type_analysecomplex_executed": True,
                    "automatic_dna_grouping_cross_checked": True,
                    "explicit_reviewed_groups_primary": True,
                    "prepared_and_repaired_states_retained": True,
                    "repaired_coordinates_primary": True,
                    "wild_type_interaction_energy_extracted": True,
                    "mutation_effect_estimated": False,
                    "protein_dna_axis_validated": False,
                    "isds_v1_modified": False,
                },
                "limitations": [
                    "The verification establishes a wild-type FoldX 5.1 output "
                    "contract for one reviewed protein-DNA assembly.",
                    "Prepared and repaired values are coordinate-state dependent; "
                    "the repaired state is primary for downstream FoldX consistency.",
                    "No mutant-minus-wild-type protein-DNA binding effect is "
                    "calculated or interpreted.",
                    "A wild-type interaction energy is not a pathogenicity score and "
                    "is not included in ISDS-v1.",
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


def _write_runs(staging: Path, bundle: FoldXComplexCaptureBundle) -> None:
    rows = []
    term_rows = []
    for run in bundle.result.runs:
        record = run.to_record()
        record["energy_terms"] = ";".join(
            f"{item.name}={item.value:.12g}" for item in run.energy_terms
        )
        record["interface_residue_tokens"] = ";".join(
            run.interface_residue_tokens
        )
        rows.append(record)
        for term in run.energy_terms:
            term_rows.append(
                {
                    "run_id": run.run_id,
                    "coordinate_state": run.coordinate_state.value,
                    "grouping_mode": run.grouping_mode.value,
                    "term_name": term.name,
                    "term_value": term.value,
                }
            )
    _write_jsonl(
        staging / "complex_runs.jsonl",
        (item.to_record() for item in bundle.result.runs),
    )
    _write_csv(
        staging / "complex_runs.csv",
        [
            "run_id",
            "coordinate_state",
            "grouping_mode",
            "source_pdb_name",
            "source_pdb_sha256",
            "protein_chain_group",
            "dna_chain_group",
            "reported_group1",
            "reported_group2",
            "intraclashes_protein",
            "intraclashes_dna",
            "stability_protein",
            "stability_dna",
            "interaction_energy",
            "number_of_residues",
            "interface_residue_count",
            "interface_residues_clashing",
            "interface_residues_vdw_clashing",
            "interface_residues_bb_clashing",
            "energy_terms",
            "interface_residue_tokens",
        ],
        rows,
    )
    _write_jsonl(staging / "energy_terms.jsonl", term_rows)
    _write_csv(
        staging / "energy_terms.csv",
        [
            "run_id",
            "coordinate_state",
            "grouping_mode",
            "term_name",
            "term_value",
        ],
        term_rows,
    )


def _write_grouping_comparisons(
    staging: Path,
    bundle: FoldXComplexCaptureBundle,
) -> None:
    records = [item.to_record() for item in bundle.result.grouping_comparisons]
    _write_jsonl(staging / "grouping_comparisons.jsonl", records)
    _write_csv(
        staging / "grouping_comparisons.csv",
        [
            "comparison_id",
            "coordinate_state",
            "automatic_run_id",
            "explicit_run_id",
            "interaction_energy_absolute_difference",
            "maximum_energy_term_absolute_difference",
            "maximum_group_stability_absolute_difference",
            "maximum_intraclashes_absolute_difference",
            "interface_sets_equal",
            "within_tolerance",
        ],
        records,
    )


def _write_coordinate_sensitivity(
    staging: Path,
    bundle: FoldXComplexCaptureBundle,
) -> None:
    sensitivity = bundle.result.coordinate_sensitivity
    _write_json(staging / "coordinate_sensitivity.json", sensitivity.to_record())
    rows = [
        {
            "term_name": item.name,
            "repaired_minus_prepared": item.value,
        }
        for item in sensitivity.energy_term_changes
    ]
    _write_csv(
        staging / "coordinate_energy_term_changes.csv",
        ["term_name", "repaired_minus_prepared"],
        rows,
    )
    _write_jsonl(staging / "coordinate_energy_term_changes.jsonl", rows)


def _write_interface_tokens(
    staging: Path,
    bundle: FoldXComplexCaptureBundle,
) -> None:
    rows = []
    for run in bundle.result.runs:
        for token in run.interface_residue_tokens:
            chain = token[1]
            rows.append(
                {
                    "run_id": run.run_id,
                    "coordinate_state": run.coordinate_state.value,
                    "grouping_mode": run.grouping_mode.value,
                    "token": token,
                    "chain_id": chain,
                    "polymer_group": (
                        "protein"
                        if chain in run.protein_chain_group
                        else "dna"
                    ),
                    "target_component": (
                        chain == bundle.result.target_foldx_chain_id
                    ),
                }
            )
    _write_jsonl(staging / "interface_residues.jsonl", rows)
    _write_csv(
        staging / "interface_residues.csv",
        [
            "run_id",
            "coordinate_state",
            "grouping_mode",
            "token",
            "chain_id",
            "polymer_group",
            "target_component",
        ],
        rows,
    )


def _write_issues(staging: Path, bundle: FoldXComplexCaptureBundle) -> None:
    records = [item.to_record() for item in bundle.result.issues]
    _write_jsonl(staging / "complex_issues.jsonl", records)
    _write_csv(
        staging / "complex_issues.csv",
        ["severity", "code", "message", "coordinate_state", "run_id"],
        records,
    )


def _write_retained_files(
    staging: Path,
    retained_files: tuple[tuple[str, bytes], ...],
) -> None:
    source = staging / "source_capture"
    for relative, data in retained_files:
        path = source / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)


def _scientific_adjudication(bundle: FoldXComplexCaptureBundle) -> str:
    result = bundle.result
    summary = result.summary()
    sensitivity = result.coordinate_sensitivity
    lines = [
        "# FoldX protein-DNA AnalyseComplex adjudication",
        "",
        f"- Status: **{result.status.value}**",
        f"- Specification: `{result.specification}`",
        f"- FoldX executable SHA-256: `{result.foldx_binary_sha256}`",
        f"- Reviewed protein chains: `{result.protein_chain_group}`",
        f"- Reviewed DNA chains: `{result.dna_chain_group}`",
        "",
        "## Output-contract result",
        "",
        (
            "FoldX automatic `complexWithDNA=true` grouping and the explicit "
            "reviewed chain split produced equivalent wild-type outputs in both "
            "coordinate states."
            if summary["automatic_explicit_equivalent"]
            else "Automatic and explicit group-selection outputs disagreed."
        ),
        "",
        "## Coordinate-state sensitivity",
        "",
        (
            f"The explicit-group interaction energy changed from "
            f"**{sensitivity.prepared_interaction_energy:.6f}** kcal/mol on the "
            f"prepared coordinates to **{sensitivity.repaired_interaction_energy:.6f}** "
            f"kcal/mol after `RepairPDB` (repaired minus prepared: "
            f"**{sensitivity.interaction_energy_change:.6f}** kcal/mol)."
        ),
        (
            f"The complete interface-residue set changed from "
            f"{sensitivity.prepared_interface_residue_count} to "
            f"{sensitivity.repaired_interface_residue_count} residues, with "
            f"Jaccard similarity {sensitivity.interface_jaccard:.4f}."
        ),
        (
            f"The target-component interface Jaccard similarity was "
            f"{sensitivity.target_interface_jaccard:.4f}."
            if sensitivity.target_interface_jaccard is not None
            else "No target-component interface comparison was available."
        ),
        "",
        "## Scientific decision",
        "",
        "- Use explicit reviewed protein/DNA chain groups in COMAVI outputs.",
        "- Retain automatic `complexWithDNA` grouping only as a cross-check.",
        "- Interpret this view as the complete retained protein ensemble versus "
        "DNA; it is not an isolated target-subunit binding energy.",
        "- Treat repaired coordinates as primary for downstream FoldX consistency.",
        "- Always retain the prepared-coordinate result as a sensitivity analysis.",
        "- Do not interpret either wild-type interaction energy as a mutation effect.",
        "- Do not add this value to ISDS-v1.",
        "- Require mutant-minus-wild-type controls and a dedicated validation set "
        "before enabling `DNA-axis-beta1` energetics.",
        "",
        "## Issues",
        "",
    ]
    for issue in result.issues:
        lines.append(
            f"- **{issue.severity.value} / {issue.code}:** {issue.message}"
        )
    lines.append("")
    return "\n".join(lines)


def _hash_outputs(root: Path) -> dict[str, str]:
    return {
        path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.rglob("*"))
        if path.is_file() and path.name != _MANIFEST
    }


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _write_jsonl(path: Path, records: Iterable[Mapping[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")


def _write_csv(
    path: Path,
    fieldnames: list[str],
    records: Iterable[Mapping[str, object]],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for record in records:
            writer.writerow(record)
