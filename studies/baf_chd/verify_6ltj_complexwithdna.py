#!/usr/bin/env python3
"""Verify the pinned real FoldX protein-DNA capture for PDB 6LTJ."""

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
    load_foldx_complex_verification,
    verify_foldx_complex_capture,
)

_DEFAULT_EXPECTED = (
    Path(__file__).resolve().parents[2]
    / "validation"
    / "foldx"
    / "dna"
    / "6ltj_complexwithdna_v1"
    / "expected_result.json"
)


class BAF6LTJComplexWithDNAError(ValueError):
    """Raised when the pinned 6LTJ protein-DNA result changes."""


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="Captured complexWithDNA ZIP")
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
        raise BAF6LTJComplexWithDNAError(
            "capture ZIP SHA-256 does not match the pinned 6LTJ record"
        )
    if output.is_symlink():
        raise BAF6LTJComplexWithDNAError(
            f"output path is a symbolic link: {output}"
        )
    if output.exists():
        if not force:
            raise BAF6LTJComplexWithDNAError(
                f"output already exists: {output}; use --force to replace"
            )
        load_foldx_complex_verification(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    staging_parent = Path(
        tempfile.mkdtemp(prefix=f".{output.name}.study-staging-", dir=output.parent)
    )
    staging = staging_parent / "verification"
    try:
        outcome = verify_foldx_complex_capture(
            capture,
            prepared_view_directory=(
                study / "views" / "cbaf_atpase_nucleosome_smarca4"
            ),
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
    manifest = load_foldx_complex_verification(output)
    summary = manifest["summary"]
    result = _read_json(output / "foldx_protein_dna_complex.json")
    source = manifest.get("source", {})

    for field in (
        "status",
        "specification",
        "automatic_explicit_equivalent",
        "protein_chain_group",
        "dna_chain_group",
        "target_foldx_chain_id",
        "prepared_interface_residue_count",
        "repaired_interface_residue_count",
    ):
        if summary.get(field) != expected.get(field):
            raise BAF6LTJComplexWithDNAError(
                f"6LTJ protein-DNA {field} changed from the pinned result"
            )
    for field in (
        "analysis_view_manifest_sha256",
        "foldx_binary_sha256",
    ):
        if source.get(field) != expected.get(field):
            raise BAF6LTJComplexWithDNAError(
                f"6LTJ protein-DNA {field} changed from the pinned result"
            )
    for field in (
        "prepared_interaction_energy",
        "repaired_interaction_energy",
        "interface_jaccard",
        "target_interface_jaccard",
    ):
        _assert_close(summary.get(field), expected.get(field), field)

    sensitivity = result.get("coordinate_sensitivity", {})
    for field in (
        "prepared_target_interface_tokens",
        "repaired_target_interface_tokens",
    ):
        if sensitivity.get(field) != expected.get(field):
            raise BAF6LTJComplexWithDNAError(
                f"6LTJ protein-DNA {field} changed from the pinned result"
            )
    observed_codes = {item["code"] for item in result.get("issues", [])}
    required_codes = set(expected.get("required_issue_codes", []))
    if observed_codes != required_codes:
        raise BAF6LTJComplexWithDNAError(
            "6LTJ protein-DNA issue codes changed from the pinned result"
        )


def _assert_close(observed: object, expected: object, label: str) -> None:
    if not isinstance(observed, (int, float)) or not isinstance(
        expected, (int, float)
    ):
        raise BAF6LTJComplexWithDNAError(f"{label} is not numeric")
    if abs(float(observed) - float(expected)) > 1e-9:
        raise BAF6LTJComplexWithDNAError(
            f"{label} changed from the pinned result"
        )


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJComplexWithDNAError(
            f"could not read JSON file: {path}"
        ) from exc
    if not isinstance(value, dict):
        raise BAF6LTJComplexWithDNAError(
            f"JSON file must contain an object: {path}"
        )
    return value


def _sha256_file(path: Path) -> str:
    if not path.is_file() or path.is_symlink():
        raise BAF6LTJComplexWithDNAError(f"expected regular file: {path}")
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
    except (BAF6LTJComplexWithDNAError, ValueError, OSError) as exc:
        raise SystemExit(f"6LTJ protein-DNA verification failed: {exc}") from exc
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print("6LTJ protein-DNA golden verification: pass")
        print(
            "Interaction energy: "
            f"prepared={summary['prepared_interaction_energy']}, "
            f"repaired={summary['repaired_interaction_energy']}"
        )
        print(f"Output: {summary['output_directory']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
