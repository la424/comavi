"""Verification helpers for FoldX DNAContact comparison bundles."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

from .errors import FoldXDNAContactError

_SCOPE = "foldx_dnacontact_membership_verification_v1"
_MANIFEST = "foldx_dnacontact_verification_manifest.json"
_RESULT = "foldx_dnacontact_verification.json"
_SUMMARY = "foldx_dnacontact_verification_summary.json"
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def load_foldx_dnacontact_verification(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> dict[str, Any]:
    """Verify a written DNAContact comparison bundle and return its manifest.

    The loader deliberately returns the canonical manifest rather than rebuilding
    every nested domain record.  The complete file set, all byte hashes, the
    serialized result identifier, summary, source identities, and scientific
    contract are nevertheless checked before the manifest is accepted.
    """

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXDNAContactError(
            f"DNAContact verification bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("verification_scope") != _SCOPE:
        raise FoldXDNAContactError(
            "unrecognized DNAContact verification bundle scope"
        )
    if verify_hashes:
        _verify_files(root, manifest)

    result = _read_json(root / _RESULT)
    summary = _read_json(root / _SUMMARY)
    manifest_summary = manifest.get("summary")
    if not isinstance(manifest_summary, dict):
        raise FoldXDNAContactError(
            "DNAContact verification manifest has no summary object"
        )
    if summary != manifest_summary:
        raise FoldXDNAContactError(
            "DNAContact verification summary disagrees with the manifest"
        )
    if result.get("result_id") != summary.get("result_id"):
        raise FoldXDNAContactError(
            "DNAContact verification result identity disagrees with its summary"
        )
    if result.get("capture_id") != summary.get("capture_id"):
        raise FoldXDNAContactError(
            "DNAContact verification capture identity disagrees with its summary"
        )
    if result.get("specification") != summary.get("specification"):
        raise FoldXDNAContactError(
            "DNAContact verification specification disagrees with its summary"
        )
    if result.get("primary_coordinate_state") != "repaired":
        raise FoldXDNAContactError(
            "DNAContact verification must retain repaired coordinates as primary"
        )

    source = manifest.get("source")
    if not isinstance(source, dict):
        raise FoldXDNAContactError(
            "DNAContact verification manifest has no source object"
        )
    for field in (
        "analysis_view_manifest_sha256",
        "geometry_manifest_sha256",
        "foldx_binary_sha256",
    ):
        value = source.get(field)
        if not isinstance(value, str) or not _SHA256_RE.fullmatch(value):
            raise FoldXDNAContactError(
                f"DNAContact verification source has invalid {field}"
            )
    if result.get("analysis_view_manifest_sha256") != source.get(
        "analysis_view_manifest_sha256"
    ):
        raise FoldXDNAContactError(
            "DNAContact verification view manifest identity is inconsistent"
        )
    if result.get("geometry_manifest_sha256") != source.get(
        "geometry_manifest_sha256"
    ):
        raise FoldXDNAContactError(
            "DNAContact verification geometry manifest identity is inconsistent"
        )
    if result.get("foldx_binary_sha256") != source.get("foldx_binary_sha256"):
        raise FoldXDNAContactError(
            "DNAContact verification FoldX binary identity is inconsistent"
        )

    _verify_scientific_contract(manifest)
    _verify_semantic_records(root, manifest, result, summary)
    return manifest


def foldx_dnacontact_manifest_sha256(directory: str | Path) -> str:
    """Return the SHA-256 of a verified DNAContact verification manifest."""

    root = Path(directory)
    load_foldx_dnacontact_verification(root)
    return hashlib.sha256((root / _MANIFEST).read_bytes()).hexdigest()



def _verify_semantic_records(
    root: Path,
    manifest: dict[str, Any],
    result: dict[str, Any],
    summary: dict[str, Any],
) -> None:
    if result.get("engine_version") != manifest.get("engine_version"):
        raise FoldXDNAContactError(
            "DNAContact engine version disagrees with the manifest"
        )
    if result.get("schema_version") != manifest.get("schema_version"):
        raise FoldXDNAContactError(
            "DNAContact schema version disagrees with the manifest"
        )
    direct_fields = (
        "view_id",
        "target_component_id",
        "foldx_binary_sha256",
        "mapped_residue_count",
        "primary_coordinate_state",
        "specification",
    )
    for field in direct_fields:
        if result.get(field) != summary.get(field):
            raise FoldXDNAContactError(
                f"DNAContact result {field} disagrees with its summary"
            )

    parsed_outputs = result.get("parsed_outputs")
    if not isinstance(parsed_outputs, list) or len(parsed_outputs) != 2:
        raise FoldXDNAContactError(
            "DNAContact result must contain prepared and repaired outputs"
        )
    if [item.get("coordinate_state") for item in parsed_outputs] != [
        "prepared",
        "repaired",
    ]:
        raise FoldXDNAContactError(
            "DNAContact parsed outputs are missing or out of order"
        )
    expected_fxout = {
        "prepared": "source_prepared_DNAContact.fxout",
        "repaired": "source_repaired_DNAContact.fxout",
    }
    for parsed in parsed_outputs:
        state = parsed["coordinate_state"]
        observed = hashlib.sha256(
            (root / expected_fxout[state]).read_bytes()
        ).hexdigest()
        if parsed.get("source_sha256") != observed:
            raise FoldXDNAContactError(
                f"DNAContact {state} source hash disagrees with the retained output"
            )
        sections = parsed.get("sections")
        if not isinstance(sections, list) or len(sections) != 5:
            raise FoldXDNAContactError(
                f"DNAContact {state} output must contain five contact sections"
            )

    mapped = _read_jsonl(root / "mapped_residues.jsonl")
    if len(mapped) != result.get("mapped_residue_count"):
        raise FoldXDNAContactError(
            "DNAContact mapped-residue row count disagrees with the result"
        )
    mapped_ids = [item.get("mapped_residue_id") for item in mapped]
    if any(not isinstance(item, str) or not item for item in mapped_ids):
        raise FoldXDNAContactError(
            "DNAContact mapped residues contain an invalid identifier"
        )
    if len(mapped_ids) != len(set(mapped_ids)):
        raise FoldXDNAContactError(
            "DNAContact mapped residues contain duplicate identifiers"
        )
    target_counts = {}
    for state in ("prepared", "repaired"):
        target_counts[state] = len(
            {
                item.get("exported_residue_id")
                for item in mapped
                if item.get("coordinate_state") == state
                and item.get("section") == "all_contacts"
                and item.get("polymer_kind") == "protein"
                and item.get("target_component") is True
            }
        )
    if target_counts["prepared"] != summary.get(
        "target_prepared_contact_count"
    ):
        raise FoldXDNAContactError(
            "prepared target-contact count disagrees with mapped residues"
        )
    if target_counts["repaired"] != summary.get(
        "target_repaired_contact_count"
    ):
        raise FoldXDNAContactError(
            "repaired target-contact count disagrees with mapped residues"
        )

    _require_jsonl_matches(
        root / "geometry_comparisons.jsonl",
        result.get("comparisons"),
        "geometry comparisons",
    )
    sensitivities = _require_jsonl_matches(
        root / "coordinate_sensitivities.jsonl",
        result.get("coordinate_sensitivities"),
        "coordinate sensitivities",
    )
    target = next(
        (item for item in sensitivities if item.get("scope") == "target_protein"),
        None,
    )
    if target is None or target.get("jaccard_fraction") != summary.get(
        "target_raw_repaired_jaccard"
    ):
        raise FoldXDNAContactError(
            "target coordinate sensitivity disagrees with the summary"
        )
    required = _require_jsonl_matches(
        root / "required_residue_evidence.jsonl",
        result.get("required_residue_evidence"),
        "required-residue evidence",
    )
    if len(required) != summary.get("required_residue_count"):
        raise FoldXDNAContactError(
            "required-residue count disagrees with the summary"
        )
    issues = _require_jsonl_matches(
        root / "dnacontact_issues.jsonl",
        result.get("issues"),
        "DNAContact issues",
    )
    issue_counts = {
        severity: sum(item.get("severity") == severity for item in issues)
        for severity in ("error", "warning", "info")
    }
    for severity, field in (
        ("error", "error_count"),
        ("warning", "warning_count"),
        ("info", "info_count"),
    ):
        if issue_counts[severity] != summary.get(field):
            raise FoldXDNAContactError(
                f"DNAContact {severity} count disagrees with the summary"
            )
    repair = _read_json(root / "repair_coordinate_summary.json")
    if repair != result.get("repair_summary"):
        raise FoldXDNAContactError(
            "repair-coordinate summary disagrees with the canonical result"
        )
    context = _read_json(root / "capture_context.json")
    foldx = context.get("foldx")
    if not isinstance(foldx, dict):
        raise FoldXDNAContactError(
            "retained capture context has no FoldX object"
        )
    if foldx.get("binary_name") != result.get("foldx_binary_name"):
        raise FoldXDNAContactError(
            "retained capture FoldX binary name disagrees with the result"
        )
    if foldx.get("sha256") != result.get("foldx_binary_sha256"):
        raise FoldXDNAContactError(
            "retained capture FoldX binary hash disagrees with the result"
        )


def _require_jsonl_matches(
    path: Path,
    expected: object,
    label: str,
) -> list[dict[str, Any]]:
    records = _read_jsonl(path)
    if not isinstance(expected, list) or records != expected:
        raise FoldXDNAContactError(
            f"DNAContact {label} disagree with the canonical result"
        )
    return records


def _read_jsonl(path: Path) -> list[dict[str, Any]]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise FoldXDNAContactError(f"could not read JSONL file: {path}") from exc
    records: list[dict[str, Any]] = []
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        try:
            value = json.loads(line)
        except json.JSONDecodeError as exc:
            raise FoldXDNAContactError(
                f"invalid JSONL at {path}:{line_number}"
            ) from exc
        if not isinstance(value, dict):
            raise FoldXDNAContactError(
                f"JSONL record must be an object at {path}:{line_number}"
            )
        records.append(value)
    return records

def _verify_scientific_contract(manifest: dict[str, Any]) -> None:
    contract = manifest.get("scientific_contract")
    if not isinstance(contract, dict):
        raise FoldXDNAContactError(
            "DNAContact verification manifest has no scientific contract"
        )
    expected = {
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
    }
    for field, expected_value in expected.items():
        if contract.get(field) != expected_value:
            raise FoldXDNAContactError(
                f"DNAContact scientific contract has unexpected {field}"
            )


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise FoldXDNAContactError(
            "DNAContact verification manifest has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise FoldXDNAContactError(
            "DNAContact verification bundle contains unsafe entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise FoldXDNAContactError(
            "DNAContact verification contents differ from the manifest; "
            f"extra={sorted(actual - expected)}, "
            f"missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or Path(name).name != name:
            raise FoldXDNAContactError(
                "DNAContact output hash registry has an unsafe file name"
            )
        if name in {".", "..", _MANIFEST}:
            raise FoldXDNAContactError(
                "DNAContact output hash registry has a reserved file name"
            )
        if not isinstance(expected_hash, str) or not _SHA256_RE.fullmatch(
            expected_hash
        ):
            raise FoldXDNAContactError(
                "DNAContact output hash registry has an invalid SHA-256"
            )
        observed = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if observed != expected_hash:
            raise FoldXDNAContactError(
                f"DNAContact verification SHA-256 mismatch for {name}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXDNAContactError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"JSON file must contain an object: {path}")
    return value
