#!/usr/bin/env python3
"""Verify the pinned real FoldX DNAContact capture for PDB 6LTJ."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

from comavi.dna import (
    load_foldx_dnacontact_verification,
    verify_foldx_dnacontact_capture,
)

_DEFAULT_EXPECTED = (
    Path(__file__).resolve().parents[2]
    / "validation"
    / "foldx"
    / "dna"
    / "6ltj_dnacontact_v1"
    / "expected_result.json"
)


class BAF6LTJDNAContactError(ValueError):
    """Raised when the pinned 6LTJ DNAContact result changes unexpectedly."""


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="Captured DNAContact ZIP")
    parser.add_argument(
        "--study",
        type=Path,
        required=True,
        help="Prepared 6LTJ study directory from prepare_6ltj.py",
    )
    parser.add_argument(
        "--expected",
        type=Path,
        default=_DEFAULT_EXPECTED,
        help="Pinned expected-result JSON",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--json", action="store_true")
    return parser


def verify_study(
    capture: Path,
    study: Path,
    expected_path: Path,
    output: Path,
    *,
    force: bool = False,
) -> dict[str, Any]:
    """Run the core verifier and enforce the pinned 6LTJ golden result."""

    expected = _read_json(expected_path)
    observed_capture_sha = _sha256_file(capture)
    if observed_capture_sha != expected.get("capture_zip_sha256"):
        raise BAF6LTJDNAContactError(
            "capture ZIP SHA-256 does not match the pinned 6LTJ record"
        )
    if output.is_symlink():
        raise BAF6LTJDNAContactError(
            f"output path is a symbolic link: {output}"
        )
    if output.exists():
        if not force:
            raise BAF6LTJDNAContactError(
                f"output already exists: {output}; use --force to replace"
            )
        load_foldx_dnacontact_verification(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    staging_parent = Path(
        tempfile.mkdtemp(prefix=f".{output.name}.study-staging-", dir=output.parent)
    )
    staging = staging_parent / "verification"
    try:
        outcome = verify_foldx_dnacontact_capture(
            capture,
            prepared_view_directory=(
                study / "views" / "cbaf_atpase_nucleosome_smarca4"
            ),
            geometry_directory=study / "dna_geometry",
            output_directory=staging,
        )
        _validate_expected(staging, expected)
        if output.exists():
            shutil.rmtree(output)
        os.replace(staging, output)
        return outcome.summary | {
            "capture_zip_sha256": observed_capture_sha,
            "output_directory": str(output),
            "golden_validation": "pass",
        }
    except Exception:
        shutil.rmtree(staging_parent, ignore_errors=True)
        raise
    finally:
        if staging_parent.exists():
            shutil.rmtree(staging_parent, ignore_errors=True)


def _validate_expected(output: Path, expected: dict[str, Any]) -> None:
    manifest = load_foldx_dnacontact_verification(output)
    summary = manifest["summary"]
    result = _read_json(output / "foldx_dnacontact_verification.json")
    for field in ("status", "specification", "primary_coordinate_state"):
        if summary.get(field) != expected.get(field):
            raise BAF6LTJDNAContactError(
                f"6LTJ DNAContact {field} changed from the pinned result"
            )
    source = manifest.get("source", {})
    for field in (
        "analysis_view_manifest_sha256",
        "geometry_manifest_sha256",
        "foldx_binary_sha256",
    ):
        if source.get(field) != expected.get(field):
            raise BAF6LTJDNAContactError(
                f"6LTJ DNAContact {field} changed from the pinned result"
            )
    if result.get("direct_contact_cutoff_angstrom") != expected.get(
        "direct_contact_cutoff_angstrom"
    ):
        raise BAF6LTJDNAContactError(
            "6LTJ DNAContact direct-contact cutoff changed"
        )

    mapped = _read_jsonl(output / "mapped_residues.jsonl")
    observed_sets: dict[str, list[str]] = {}
    for state in ("prepared", "repaired"):
        labels = {
            f"{item['protein_accession']}:"
            f"{item['reference_amino_acid']}{item['reference_position']}"
            for item in mapped
            if item.get("coordinate_state") == state
            and item.get("section") == "all_contacts"
            and item.get("polymer_kind") == "protein"
            and item.get("target_component") is True
        }
        observed_sets[state] = sorted(labels)
        if set(observed_sets[state]) != set(
            expected["target_contact_sets"][state]
        ):
            raise BAF6LTJDNAContactError(
                f"6LTJ target {state} DNAContact set changed"
            )
    sensitivity = next(
        item
        for item in result["coordinate_sensitivities"]
        if item["scope"] == "target_protein"
    )
    _assert_close(
        sensitivity["jaccard_fraction"],
        expected["target_contact_sets"]["prepared_repaired_jaccard"],
        "target prepared/repaired Jaccard",
    )

    observed_required = {}
    for item in result["required_residue_evidence"]:
        key = (
            f"{item['protein_accession']}:"
            f"{item['reference_amino_acid']}{item['reference_position']}"
        )
        observed_required[key] = item
    if set(observed_required) != set(expected["required_residues"]):
        raise BAF6LTJDNAContactError(
            "6LTJ required-residue identities changed"
        )
    for key, pinned in expected["required_residues"].items():
        observed = observed_required[key]
        for field in (
            "prepared_foldx_contact",
            "repaired_foldx_contact",
        ):
            if observed[field] is not pinned[field]:
                raise BAF6LTJDNAContactError(
                    f"6LTJ required residue {key} changed {field}"
                )
        for field in (
            "prepared_minimum_distance_angstrom",
            "repaired_minimum_distance_angstrom",
        ):
            _assert_close(
                observed[field],
                pinned[field],
                f"{key} {field}",
            )


def _assert_close(observed: object, expected: object, label: str) -> None:
    if not isinstance(observed, (int, float)) or not isinstance(
        expected, (int, float)
    ):
        raise BAF6LTJDNAContactError(f"{label} is not numeric")
    if abs(float(observed) - float(expected)) > 1e-9:
        raise BAF6LTJDNAContactError(f"{label} changed from the pinned result")


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJDNAContactError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise BAF6LTJDNAContactError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path) -> list[dict[str, Any]]:
    records = []
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise BAF6LTJDNAContactError(f"could not read JSONL file: {path}") from exc
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        try:
            value = json.loads(line)
        except json.JSONDecodeError as exc:
            raise BAF6LTJDNAContactError(
                f"invalid JSONL at {path}:{line_number}"
            ) from exc
        if not isinstance(value, dict):
            raise BAF6LTJDNAContactError(
                f"JSONL record must be an object at {path}:{line_number}"
            )
        records.append(value)
    return records


def _sha256_file(path: Path) -> str:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJDNAContactError(f"expected regular file: {path}")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    args = _parser().parse_args()
    try:
        summary = verify_study(
            args.capture,
            args.study,
            args.expected,
            args.out,
            force=args.force,
        )
    except (BAF6LTJDNAContactError, ValueError, OSError) as exc:
        print(f"6LTJ DNAContact verification failed: {exc}")
        return 2
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            "6LTJ DNAContact golden verification: "
            f"{summary['golden_validation']}"
        )
        print(f"Status: {summary['status']}")
        print(f"Output: {summary['output_directory']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
