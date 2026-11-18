#!/usr/bin/env python3
"""Run the reviewed experimental-structure 6LTJ BAF pilot.

Five ARP-module missense variants are executed through the real protein-only
FoldX adapter. Three ATPase-region variants retain the validated wild-type DNA
geometry evidence and are deliberately not assigned unvalidated mutant
protein-DNA energies.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

from comavi.domain import AnalysisAxis
from comavi.foldx import load_foldx_execution_manifest, run_foldx_protein
from comavi.structures import load_prepared_analysis_view
from comavi.version import ENGINE_VERSION, SCHEMA_VERSION

_SCOPE = "baf_chd_6ltj_protein_pilot_v1"
_MANIFEST = "baf_6ltj_pilot_manifest.json"
_REQUIRED_COLUMNS = (
    "variant_id",
    "gene",
    "protein_accession",
    "reference_amino_acid",
    "protein_position",
    "alternate_amino_acid",
    "variant_type",
    "primary_view",
    "source_asym_id",
    "structural_question",
    "status",
)
_DEFAULT_VARIANTS = Path(__file__).resolve().parent / "variants" / "6ltj_pilot.csv"


class BAF6LTJPilotError(ValueError):
    """Raised when the curated BAF pilot cannot be executed safely."""


def run_6ltj_pilot(
    study_directory: str | Path,
    runtime_directory: str | Path,
    binary: str | Path,
    output_directory: str | Path,
    *,
    variants_path: str | Path = _DEFAULT_VARIANTS,
    number_of_runs: int = 5,
    timeout_seconds: float = 1800.0,
    overwrite: bool = False,
) -> Path:
    """Run all supported 6LTJ pilot variants and write one atomic study bundle."""

    if not 2 <= number_of_runs <= 100:
        raise BAF6LTJPilotError("number_of_runs must be between 2 and 100")
    study = Path(study_directory)
    study_manifest = _load_verified_study(study)
    variants_file = Path(variants_path)
    variants = _load_variants(variants_file)
    target = Path(output_directory)
    if target.is_symlink():
        raise BAF6LTJPilotError(f"pilot output path is a symbolic link: {target}")
    if target.exists():
        if not overwrite:
            raise BAF6LTJPilotError(
                f"pilot output already exists: {target}; use --force"
            )
        load_6ltj_pilot_manifest(target)

    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        specification_dir = staging / "run_specifications"
        run_root = staging / "foldx_runs"
        specification_dir.mkdir()
        run_root.mkdir()
        variant_rows: list[dict[str, object]] = []
        result_rows: list[dict[str, object]] = []
        execution_summaries: list[dict[str, object]] = []
        geometry = _required_geometry(study)

        for variant in variants:
            position = int(variant["protein_position"])
            if variant["primary_view"] == "cbaf_atpase_nucleosome_smarca4":
                record = geometry.get(str(position))
                if record is None:
                    raise BAF6LTJPilotError(
                        f"DNA geometry is missing required position {position}"
                    )
                variant_rows.append(
                    _geometry_only_row(variant, record)
                )
                continue

            view_directory = study / "views" / variant["primary_view"]
            view = load_prepared_analysis_view(view_directory)
            requirement = _resolve_requirement(view, variant)
            partner_group_ids = tuple(
                item.partner_group_id
                for item in view.specification.partner_groups
            )
            if not partner_group_ids:
                raise BAF6LTJPilotError(
                    f"ARP view {variant['primary_view']} has no explicit partners"
                )
            specification = {
                "name": f"6LTJ_{variant['variant_id']}",
                "variant_id": variant["variant_id"],
                "system_id": "PDB_6LTJ_cBAF_ARP",
                "requirement_id": requirement.requirement_id,
                "alternate_amino_acid": variant["alternate_amino_acid"],
                "folding_axis": AnalysisAxis.COMPLEX_FOLDING.value,
                "partner_group_ids": list(partner_group_ids),
                "number_of_runs": number_of_runs,
                "run_stability_crosscheck": True,
                "temperature_kelvin": 298.0,
                "ph": 7.0,
                "ionic_strength": 0.05,
                "move_neighbours": True,
            }
            spec_path = specification_dir / f"{variant['variant_id']}.json"
            _write_json(spec_path, specification)
            run_directory = run_root / variant["variant_id"]
            outcome = run_foldx_protein(
                prepared_view_directory=view_directory,
                runtime_directory=runtime_directory,
                binary=binary,
                specification_path=spec_path,
                output_directory=run_directory,
                timeout_seconds=timeout_seconds,
            )
            summary = dict(outcome.summary)
            execution_summaries.append(summary)
            variant_rows.append(
                {
                    **variant,
                    "analysis_mode": "experimental_structure_foldx_protein",
                    "foldx_status": summary["status"],
                    "number_of_runs": number_of_runs,
                    "dna_geometry_class": "",
                    "minimum_dna_distance_angstrom": "",
                    "mutant_dna_energy_status": "not_requested",
                    "interpretation_boundary": (
                        "Protein folding and explicit protein-interface evidence; "
                        "not a pathogenicity classification"
                    ),
                }
            )
            result_rows.extend(
                _read_structural_results(run_directory, variant)
            )

        expected_foldx = sum(
            row["analysis_mode"] == "experimental_structure_foldx_protein"
            for row in variant_rows
        )
        successful_foldx = sum(
            row["foldx_status"] == "success"
            for row in variant_rows
            if row["analysis_mode"] == "experimental_structure_foldx_protein"
        )
        geometry_only = sum(
            row["analysis_mode"] == "validated_wildtype_dna_geometry_only"
            for row in variant_rows
        )
        complete = (
            len(variant_rows) == len(variants) == 8
            and expected_foldx == successful_foldx == 5
            and geometry_only == 3
        )
        summary = {
            "engine_version": ENGINE_VERSION,
            "study_accession": "6LTJ",
            "status": "complete" if complete else "review_required",
            "variant_count": len(variant_rows),
            "foldx_variant_count": expected_foldx,
            "successful_foldx_variant_count": successful_foldx,
            "geometry_only_variant_count": geometry_only,
            "structural_result_count": len(result_rows),
            "number_of_runs_per_foldx_variant": number_of_runs,
            "scientific_contract": {
                "frozen_v7_modified": False,
                "isds_v1_modified": False,
                "mutant_protein_dna_energy_estimated": False,
                "atpase_variants_geometry_only": True,
                "all_protein_partner_groups_explicit": True,
                "pathogenicity_classification_emitted": False,
            },
        }
        _write_csv(staging / "pilot_variants.csv", variant_rows)
        _write_csv(staging / "structural_results.csv", result_rows)
        _write_json(staging / "execution_summaries.json", execution_summaries)
        _write_json(staging / "pilot_summary.json", summary)
        (staging / "report.html").write_text(
            _render_report(summary, variant_rows, result_rows),
            encoding="utf-8",
        )
        hashes = _hash_tree(staging)
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "pilot_scope": _SCOPE,
            "source_study_manifest_sha256": _sha256_file(
                study / "baf_6ltj_study_manifest.json"
            ),
            "source_study_scope": study_manifest["study_scope"],
            "variants_name": variants_file.name,
            "variants_sha256": _sha256_file(variants_file),
            "binary_sha256": _sha256_file(Path(binary)),
            "summary": summary,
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


def _load_verified_study(root: Path) -> dict[str, Any]:
    manifest_path = root / "baf_6ltj_study_manifest.json"
    if not root.is_dir() or root.is_symlink() or not manifest_path.is_file():
        raise BAF6LTJPilotError(f"invalid 6LTJ study bundle: {root}")
    manifest = _read_json(manifest_path)
    if manifest.get("study_scope") != "baf_chd_6ltj_preflight_v1":
        raise BAF6LTJPilotError("unrecognized 6LTJ study scope")
    _verify_hash_registry(root, manifest, "output_sha256", manifest_path.name)
    summary = _read_json(root / "baf_6ltj_study_summary.json")
    if manifest.get("summary") != summary or summary.get("study_status") != "complete":
        raise BAF6LTJPilotError("6LTJ study summary is incomplete or inconsistent")
    return manifest


def _load_variants(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJPilotError(f"pilot variant CSV is missing or unsafe: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != _REQUIRED_COLUMNS:
            raise BAF6LTJPilotError("pilot variant CSV header differs from the schema")
        rows = [
            {key: str(value).strip() for key, value in row.items()}
            for row in reader
        ]
    identifiers = [row["variant_id"] for row in rows]
    if len(rows) != 8 or len(set(identifiers)) != len(identifiers):
        raise BAF6LTJPilotError(
            "the curated 6LTJ pilot requires exactly eight unique variants"
        )
    for row in rows:
        if row["variant_type"] != "missense":
            raise BAF6LTJPilotError("6LTJ pilot contains a non-missense variant")
        try:
            position = int(row["protein_position"])
        except ValueError as exc:
            raise BAF6LTJPilotError("invalid protein position in pilot CSV") from exc
        if position <= 0 or len(row["reference_amino_acid"]) != 1 or len(
            row["alternate_amino_acid"]
        ) != 1:
            raise BAF6LTJPilotError("invalid protein substitution in pilot CSV")
    return rows


def _resolve_requirement(view: Any, variant: dict[str, str]) -> Any:
    matches = [
        item
        for item in view.specification.required_reference_residues
        if item.protein_accession.display == variant["protein_accession"]
        and item.reference_position == int(variant["protein_position"])
        and item.expected_amino_acid == variant["reference_amino_acid"]
    ]
    if len(matches) != 1:
        raise BAF6LTJPilotError(
            f"variant {variant['variant_id']} did not resolve to one reviewed "
            "required residue"
        )
    return matches[0]


def _required_geometry(study: Path) -> dict[str, dict[str, Any]]:
    summary = _read_json(study / "baf_6ltj_study_summary.json")
    value = summary.get("required_dna_geometry")
    if not isinstance(value, dict):
        raise BAF6LTJPilotError("6LTJ study has no required DNA geometry records")
    return {
        str(key): dict(record)
        for key, record in value.items()
        if isinstance(record, dict)
    }


def _geometry_only_row(
    variant: dict[str, str],
    geometry: dict[str, Any],
) -> dict[str, object]:
    return {
        **variant,
        "analysis_mode": "validated_wildtype_dna_geometry_only",
        "foldx_status": "not_run_by_design",
        "number_of_runs": 0,
        "dna_geometry_class": geometry["proximity_class"],
        "minimum_dna_distance_angstrom": geometry[
            "minimum_distance_angstrom"
        ],
        "mutant_dna_energy_status": "scientific_validation_required",
        "interpretation_boundary": (
            "Wild-type DNA proximity only; no mutant DNA-binding energy and no "
            "pathogenicity classification"
        ),
    }


def _read_structural_results(
    run_directory: Path,
    variant: dict[str, str],
) -> list[dict[str, object]]:
    path = run_directory / "structural_results.csv"
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise BAF6LTJPilotError(
            f"FoldX run produced no structural results: {variant['variant_id']}"
        )
    return [
        {
            "submitted_variant_id": variant["variant_id"],
            "gene": variant["gene"],
            "protein_change": (
                f"{variant['reference_amino_acid']}"
                f"{variant['protein_position']}"
                f"{variant['alternate_amino_acid']}"
            ),
            **row,
        }
        for row in rows
    ]


def _render_report(
    summary: dict[str, object],
    variants: list[dict[str, object]],
    results: list[dict[str, object]],
) -> str:
    def cells(values: list[object]) -> str:
        return "".join(f"<td>{html.escape(str(value))}</td>" for value in values)

    variant_rows = "\n".join(
        "<tr>"
        + cells(
            [
                row["variant_id"],
                row["gene"],
                f"{row['reference_amino_acid']}{row['protein_position']}"
                f"{row['alternate_amino_acid']}",
                row["analysis_mode"],
                row["foldx_status"],
                row["dna_geometry_class"],
                row["minimum_dna_distance_angstrom"],
            ]
        )
        + "</tr>"
        for row in variants
    )
    result_rows = "\n".join(
        "<tr>"
        + cells(
            [
                row.get("submitted_variant_id", ""),
                row.get("axis", ""),
                row.get("metric_name", ""),
                row.get("partner_group_id", ""),
                row.get("status", ""),
                row.get("value", ""),
                row.get("dispersion", ""),
            ]
        )
        + "</tr>"
        for row in results
    )
    status = html.escape(str(summary["status"]))
    engine = html.escape(ENGINE_VERSION)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>COMAVI 6LTJ BAF pilot</title>
<style>
body {{
  font-family: system-ui, sans-serif;
  max-width: 1200px;
  margin: 2rem auto;
  padding: 0 1rem;
  color: #182230;
}}
h1, h2 {{ color: #123b5d; }}
table {{ border-collapse: collapse; width: 100%; margin: 1rem 0 2rem; }}
th {{ background: #e9f2f7; text-align: left; }}
th, td {{
  padding: .55rem;
  border-bottom: 1px solid #ccd6dd;
  vertical-align: top;
}}
.notice {{
  background: #fff4d6;
  border-left: 5px solid #c98200;
  padding: 1rem;
}}
code {{ background: #f2f4f5; padding: .1rem .3rem; }}
</style>
</head>
<body>
<h1>COMAVI 6LTJ BAF pilot</h1>
<p>Status: <strong>{status}</strong>; engine <code>{engine}</code>.</p>
<div class="notice">
<strong>Interpretation boundary.</strong>
The five ARP-module variants have protein folding/interface FoldX evidence.
The three ATPase variants retain validated wild-type DNA geometry only.
No mutant protein-DNA energy, ISDS modification, or pathogenicity
classification is emitted.
</div>
<h2>Variant coverage</h2>
<table>
<thead><tr>
<th>Variant</th><th>Gene</th><th>Change</th><th>Mode</th>
<th>FoldX status</th><th>DNA class</th><th>DNA distance (Å)</th>
</tr></thead>
<tbody>{variant_rows}</tbody>
</table>
<h2>Protein structural results</h2>
<table>
<thead><tr>
<th>Variant</th><th>Axis</th><th>Metric</th><th>Partner</th>
<th>Status</th><th>Value</th><th>Dispersion</th>
</tr></thead>
<tbody>{result_rows}</tbody>
</table>
</body>
</html>
"""


def load_6ltj_pilot_manifest(root: str | Path) -> dict[str, Any]:
    """Verify hashes and cross-file scientific identities for one pilot bundle."""

    directory = Path(root)
    manifest = _read_json(directory / _MANIFEST)
    if manifest.get("pilot_scope") != _SCOPE:
        raise BAF6LTJPilotError("unrecognized 6LTJ pilot scope")
    _verify_hash_registry(directory, manifest, "output_sha256", _MANIFEST)
    summary = _read_json(directory / "pilot_summary.json")
    if manifest.get("summary") != summary:
        raise BAF6LTJPilotError("pilot summary disagrees with its manifest")
    variants = _read_csv(directory / "pilot_variants.csv")
    results = _read_csv(directory / "structural_results.csv")
    executions = _read_json_list(directory / "execution_summaries.json")
    if len(variants) != summary.get("variant_count"):
        raise BAF6LTJPilotError("pilot variant count is not reproducible")
    if len(results) != summary.get("structural_result_count"):
        raise BAF6LTJPilotError("pilot structural result count is not reproducible")
    foldx_rows = [
        row
        for row in variants
        if row.get("analysis_mode") == "experimental_structure_foldx_protein"
    ]
    if len(foldx_rows) != summary.get("foldx_variant_count"):
        raise BAF6LTJPilotError("pilot FoldX variant count is not reproducible")
    if len(executions) != len(foldx_rows):
        raise BAF6LTJPilotError("pilot execution summary count is inconsistent")
    execution_by_variant = {str(item.get("variant_id")): item for item in executions}
    if len(execution_by_variant) != len(executions):
        raise BAF6LTJPilotError("pilot execution summaries contain duplicates")
    for row in foldx_rows:
        variant_id = str(row["variant_id"])
        run_manifest = load_foldx_execution_manifest(
            directory / "foldx_runs" / variant_id
        )
        run_summary = run_manifest.get("summary")
        if not isinstance(run_summary, dict):
            raise BAF6LTJPilotError("nested FoldX run has no valid summary")
        if run_summary != execution_by_variant.get(variant_id):
            raise BAF6LTJPilotError(
                f"nested FoldX summary disagrees for {variant_id}"
            )
        if row.get("foldx_status") != run_summary.get("status"):
            raise BAF6LTJPilotError(
                f"pilot variant status disagrees for {variant_id}"
            )
    return manifest


def _verify_hash_registry(
    root: Path,
    manifest: dict[str, Any],
    field: str,
    manifest_name: str,
) -> None:
    hashes = manifest.get(field)
    if not isinstance(hashes, dict) or not hashes:
        raise BAF6LTJPilotError("bundle has no valid output hash registry")
    expected = set(hashes) | {manifest_name}
    actual = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and not path.is_symlink()
    }
    unsafe = [path for path in root.rglob("*") if path.is_symlink()]
    if unsafe or actual != expected:
        raise BAF6LTJPilotError("bundle contents differ from the hash registry")
    for relative, expected_sha in hashes.items():
        if _sha256_file(root / relative) != expected_sha:
            raise BAF6LTJPilotError(f"bundle file is modified: {relative}")


def _hash_tree(root: Path) -> dict[str, str]:
    return {
        path.relative_to(root).as_posix(): _sha256_file(path)
        for path in sorted(root.rglob("*"))
        if path.is_file() and not path.is_symlink() and path.name != _MANIFEST
    }



def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJPilotError(f"missing or unsafe CSV file: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle)]


def _read_json_list(path: Path) -> list[dict[str, Any]]:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJPilotError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJPilotError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, list) or not all(
        isinstance(item, dict) for item in value
    ):
        raise BAF6LTJPilotError(f"JSON file must contain an object list: {path}")
    return [dict(item) for item in value]

def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJPilotError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJPilotError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise BAF6LTJPilotError(f"JSON file must contain an object: {path}")
    return value


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the reviewed eight-variant PDB 6LTJ BAF pilot"
    )
    parser.add_argument("--study", required=True)
    parser.add_argument("--runtime", required=True)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--variants", default=str(_DEFAULT_VARIANTS))
    parser.add_argument("--out", required=True)
    parser.add_argument("--number-of-runs", type=int, default=5)
    parser.add_argument("--timeout", type=float, default=1800.0)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--json", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    try:
        output = run_6ltj_pilot(
            args.study,
            args.runtime,
            args.binary,
            args.out,
            variants_path=args.variants,
            number_of_runs=args.number_of_runs,
            timeout_seconds=args.timeout,
            overwrite=args.force,
        )
    except (BAF6LTJPilotError, ValueError, OSError) as exc:
        print(f"COMAVI 6LTJ pilot failed: {exc}", file=sys.stderr)
        return 2
    summary = _read_json(output / "pilot_summary.json")
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Completed COMAVI 6LTJ BAF pilot: {output}")
    return 0 if summary.get("status") == "complete" else 3


if __name__ == "__main__":
    raise SystemExit(main())
