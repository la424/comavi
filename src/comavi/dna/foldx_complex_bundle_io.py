"""Verification helpers for FoldX protein-DNA AnalyseComplex bundles."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

from ..domain.common import DomainValidationError
from ..version import (
    ENGINE_VERSION,
    FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION,
    SCHEMA_VERSION,
)
from .errors import FoldXDNAContactError
from .foldx_complex_models import (
    FoldXComplexCaptureResult,
    FoldXComplexCoordinateSensitivity,
    FoldXComplexCoordinateState,
    FoldXComplexEnergyTerm,
    FoldXComplexGroupingComparison,
    FoldXComplexIssue,
    FoldXComplexVerificationStatus,
    FoldXProteinDNAComplexRun,
)
from .foldx_complex_semantics import (
    compare_grouping_modes,
    coordinate_sensitivity,
    derive_issues,
)

_SCOPE = "foldx_protein_dna_complex_verification_v1"
_MANIFEST = "foldx_protein_dna_complex_manifest.json"
_RESULT = "foldx_protein_dna_complex.json"
_SUMMARY = "foldx_protein_dna_complex_summary.json"
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def load_foldx_complex_verification(
    directory: str | Path,
    *,
    verify_hashes: bool = True,
) -> dict[str, Any]:
    """Verify a written protein-DNA AnalyseComplex bundle."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise FoldXDNAContactError(
            f"protein-DNA verification bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("verification_scope") != _SCOPE:
        raise FoldXDNAContactError(
            "unrecognized protein-DNA AnalyseComplex verification scope"
        )
    if manifest.get("engine_version") != ENGINE_VERSION:
        raise FoldXDNAContactError(
            "protein-DNA manifest engine version is not supported"
        )
    if manifest.get("schema_version") != SCHEMA_VERSION:
        raise FoldXDNAContactError(
            "protein-DNA manifest schema version is not supported"
        )
    if verify_hashes:
        _verify_files(root, manifest)

    result = _read_json(root / _RESULT)
    summary = _read_json(root / _SUMMARY)
    manifest_summary = manifest.get("summary")
    if not isinstance(manifest_summary, dict) or manifest_summary != summary:
        raise FoldXDNAContactError(
            "protein-DNA verification summary disagrees with the manifest"
        )
    for field in (
        "result_id",
        "capture_id",
        "status",
        "specification",
        "view_id",
        "target_component_id",
        "target_foldx_chain_id",
        "foldx_binary_sha256",
        "protein_chain_group",
        "dna_chain_group",
    ):
        if result.get(field) != summary.get(field):
            raise FoldXDNAContactError(
                f"protein-DNA result {field} disagrees with its summary"
            )

    source = manifest.get("source")
    if not isinstance(source, dict):
        raise FoldXDNAContactError("protein-DNA manifest has no source object")
    for field in (
        "analysis_view_manifest_sha256",
        "foldx_binary_sha256",
    ):
        value = source.get(field)
        if not isinstance(value, str) or not _SHA256_RE.fullmatch(value):
            raise FoldXDNAContactError(
                f"protein-DNA manifest has invalid source {field}"
            )
    if result.get("analysis_view_manifest_sha256") != source.get(
        "analysis_view_manifest_sha256"
    ):
        raise FoldXDNAContactError(
            "analysis-view manifest identity is inconsistent"
        )
    if result.get("foldx_binary_sha256") != source.get("foldx_binary_sha256"):
        raise FoldXDNAContactError("FoldX binary identity is inconsistent")
    if result.get("capture_id") != source.get("capture_id"):
        raise FoldXDNAContactError("capture identity is inconsistent")

    _verify_contract(manifest)
    _verify_semantics(root, result, summary)
    return manifest


def foldx_complex_manifest_sha256(directory: str | Path) -> str:
    """Return the SHA-256 of a verified protein-DNA manifest."""

    root = Path(directory)
    load_foldx_complex_verification(root)
    return hashlib.sha256((root / _MANIFEST).read_bytes()).hexdigest()


def _verify_contract(manifest: dict[str, Any]) -> None:
    contract = manifest.get("scientific_contract")
    if not isinstance(contract, dict):
        raise FoldXDNAContactError("protein-DNA manifest has no scientific contract")
    expected = {
        "wild_type_analysecomplex_executed": True,
        "automatic_dna_grouping_cross_checked": True,
        "explicit_reviewed_groups_primary": True,
        "prepared_and_repaired_states_retained": True,
        "repaired_coordinates_primary": True,
        "wild_type_interaction_energy_extracted": True,
        "mutation_effect_estimated": False,
        "protein_dna_axis_validated": False,
        "isds_v1_modified": False,
    }
    for field, value in expected.items():
        if contract.get(field) is not value:
            raise FoldXDNAContactError(
                f"protein-DNA scientific contract has unexpected {field}"
            )


def _verify_semantics(
    root: Path,
    result: dict[str, Any],
    summary: dict[str, Any],
) -> None:
    model = _result_model(result)
    if model.summary() != summary:
        raise FoldXDNAContactError(
            "protein-DNA summary cannot be reproduced from the result model"
        )
    runs = result.get("runs")
    if not isinstance(runs, list) or len(runs) != 4:
        raise FoldXDNAContactError("protein-DNA result must contain four runs")
    observed = {
        (item.get("coordinate_state"), item.get("grouping_mode")) for item in runs
    }
    expected = {
        (state, mode)
        for state in ("prepared", "repaired")
        for mode in ("automatic_dna", "explicit")
    }
    if observed != expected:
        raise FoldXDNAContactError(
            "protein-DNA runs do not cover the required state/grouping matrix"
        )
    coordinate_hashes = {
        "prepared": hashlib.sha256(
            (root / "source_capture" / "coordinates" / "prepared_view.pdb").read_bytes()
        ).hexdigest(),
        "repaired": hashlib.sha256(
            (root / "source_capture" / "coordinates" / "repaired_view.pdb").read_bytes()
        ).hexdigest(),
    }
    for run in runs:
        state = run.get("coordinate_state")
        if run.get("source_pdb_sha256") != coordinate_hashes.get(state):
            raise FoldXDNAContactError(
                "retained coordinate hash disagrees with a protein-DNA run"
            )

    run_ids = [item.get("run_id") for item in runs]
    if any(not isinstance(item, str) or not item for item in run_ids):
        raise FoldXDNAContactError("protein-DNA run has an invalid identifier")
    if len(run_ids) != len(set(run_ids)):
        raise FoldXDNAContactError("protein-DNA run identifiers are duplicated")

    recomputed_comparisons = tuple(
        compare_grouping_modes(model.runs, state)
        for state in FoldXComplexCoordinateState
    )
    if tuple(item.to_record() for item in recomputed_comparisons) != tuple(
        item.to_record() for item in model.grouping_comparisons
    ):
        raise FoldXDNAContactError(
            "grouping comparisons cannot be reproduced from the captured runs"
        )
    recomputed_sensitivity = coordinate_sensitivity(
        model.runs,
        target_chain=model.target_foldx_chain_id,
    )
    if (
        recomputed_sensitivity.to_record()
        != model.coordinate_sensitivity.to_record()
    ):
        raise FoldXDNAContactError(
            "coordinate sensitivity cannot be reproduced from the captured runs"
        )
    recomputed_issues = derive_issues(
        recomputed_comparisons,
        recomputed_sensitivity,
        protein_chain_group=model.protein_chain_group,
        target_chain=model.target_foldx_chain_id,
    )
    if tuple(item.to_record() for item in recomputed_issues) != tuple(
        item.to_record() for item in model.issues
    ):
        raise FoldXDNAContactError(
            "protein-DNA findings cannot be reproduced from the captured runs"
        )

    comparisons = result.get("grouping_comparisons")
    if not isinstance(comparisons, list) or len(comparisons) != 2:
        raise FoldXDNAContactError(
            "protein-DNA result must contain two grouping comparisons"
        )
    automatic_equivalent = all(
        item.get("within_tolerance") is True for item in comparisons
    )
    if automatic_equivalent != summary.get("automatic_explicit_equivalent"):
        raise FoldXDNAContactError(
            "grouping-comparison result disagrees with the summary"
        )

    sensitivity = result.get("coordinate_sensitivity")
    if not isinstance(sensitivity, dict):
        raise FoldXDNAContactError(
            "protein-DNA result has no coordinate-sensitivity record"
        )
    for source_field, summary_field in (
        ("prepared_interaction_energy", "prepared_interaction_energy"),
        ("repaired_interaction_energy", "repaired_interaction_energy"),
        ("interaction_energy_change", "interaction_energy_change"),
        ("interaction_energy_sign_changed", "interaction_energy_sign_changed"),
        ("prepared_interface_residue_count", "prepared_interface_residue_count"),
        ("repaired_interface_residue_count", "repaired_interface_residue_count"),
        ("interface_jaccard", "interface_jaccard"),
        ("target_interface_jaccard", "target_interface_jaccard"),
    ):
        if sensitivity.get(source_field) != summary.get(summary_field):
            raise FoldXDNAContactError(
                f"coordinate sensitivity {source_field} disagrees with the summary"
            )

    issues = result.get("issues")
    if not isinstance(issues, list):
        raise FoldXDNAContactError("protein-DNA result issues are invalid")
    counts = {
        severity: sum(item.get("severity") == severity for item in issues)
        for severity in ("error", "warning", "info")
    }
    for severity in counts:
        if counts[severity] != summary.get(f"{severity}_count"):
            raise FoldXDNAContactError(
                f"protein-DNA {severity} count disagrees with the summary"
            )
    expected_status = (
        "failed" if counts["error"] else (
            "review_required" if counts["warning"] else "complete"
        )
    )
    if result.get("status") != expected_status:
        raise FoldXDNAContactError(
            "protein-DNA status disagrees with issue severities"
        )

    _require_jsonl_matches(root / "complex_runs.jsonl", runs, "complex runs")
    _require_jsonl_matches(
        root / "grouping_comparisons.jsonl",
        comparisons,
        "grouping comparisons",
    )
    _require_json_matches(
        root / "coordinate_sensitivity.json",
        sensitivity,
        "coordinate sensitivity",
    )
    _require_jsonl_matches(
        root / "complex_issues.jsonl",
        issues,
        "protein-DNA issues",
    )

    interface_rows = _read_jsonl(root / "interface_residues.jsonl")
    expected_interface_rows = []
    expected_energy_rows = []
    for run in model.runs:
        for token in run.interface_residue_tokens:
            chain = token[1]
            expected_interface_rows.append(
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
                        chain == model.target_foldx_chain_id
                    ),
                }
            )
        for term in run.energy_terms:
            expected_energy_rows.append(
                {
                    "run_id": run.run_id,
                    "coordinate_state": run.coordinate_state.value,
                    "grouping_mode": run.grouping_mode.value,
                    "term_name": term.name,
                    "term_value": term.value,
                }
            )
    if interface_rows != expected_interface_rows:
        raise FoldXDNAContactError(
            "interface-residue records cannot be reproduced from the runs"
        )
    if _read_jsonl(root / "energy_terms.jsonl") != expected_energy_rows:
        raise FoldXDNAContactError(
            "energy-term records cannot be reproduced from the runs"
        )
    expected_changes = [
        {
            "term_name": item.name,
            "repaired_minus_prepared": item.value,
        }
        for item in model.coordinate_sensitivity.energy_term_changes
    ]
    if (
        _read_jsonl(root / "coordinate_energy_term_changes.jsonl")
        != expected_changes
    ):
        raise FoldXDNAContactError(
            "coordinate energy-term changes cannot be reproduced"
        )


def _result_model(result: dict[str, Any]) -> FoldXComplexCaptureResult:
    try:
        runs = tuple(_run_model(item) for item in _record_list(result, "runs"))
        comparisons = tuple(
            _comparison_model(item)
            for item in _record_list(result, "grouping_comparisons")
        )
        sensitivity = _sensitivity_model(
            _record_object(result, "coordinate_sensitivity")
        )
        issues = tuple(
            _issue_model(item) for item in _record_list(result, "issues")
        )
        model = FoldXComplexCaptureResult(
            capture_id=_required_string(result, "capture_id"),
            analysis_view_manifest_sha256=_required_string(
                result,
                "analysis_view_manifest_sha256",
            ),
            view_id=_required_string(result, "view_id"),
            target_component_id=_required_string(
                result,
                "target_component_id",
            ),
            target_foldx_chain_id=_required_string(
                result,
                "target_foldx_chain_id",
            ),
            foldx_binary_name=_required_string(
                result,
                "foldx_binary_name",
            ),
            foldx_binary_sha256=_required_string(
                result,
                "foldx_binary_sha256",
            ),
            protein_chain_group=_required_string(
                result,
                "protein_chain_group",
            ),
            dna_chain_group=_required_string(result, "dna_chain_group"),
            runs=runs,
            grouping_comparisons=comparisons,
            coordinate_sensitivity=sensitivity,
            issues=issues,
            status=_required_string(result, "status"),
            specification=_required_string(result, "specification"),
            engine_version=_required_string(result, "engine_version"),
            schema_version=_required_integer(result, "schema_version"),
        )
    except (DomainValidationError, KeyError, TypeError, ValueError) as exc:
        raise FoldXDNAContactError(
            "protein-DNA result violates its domain model"
        ) from exc
    if model.specification != FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION:
        raise FoldXDNAContactError(
            "protein-DNA result specification is not supported"
        )
    if model.engine_version != ENGINE_VERSION:
        raise FoldXDNAContactError(
            "protein-DNA result engine version is not supported"
        )
    if model.schema_version != SCHEMA_VERSION:
        raise FoldXDNAContactError(
            "protein-DNA result schema version is not supported"
        )
    if model.to_record() != result:
        raise FoldXDNAContactError(
            "protein-DNA result cannot be reproduced from its source fields"
        )
    return model


def _run_model(record: dict[str, Any]) -> FoldXProteinDNAComplexRun:
    terms = tuple(
        _energy_term_model(item)
        for item in _record_list(record, "energy_terms")
    )
    model = FoldXProteinDNAComplexRun(
        coordinate_state=_required_string(record, "coordinate_state"),
        grouping_mode=_required_string(record, "grouping_mode"),
        source_pdb_name=_required_string(record, "source_pdb_name"),
        source_pdb_sha256=_required_string(record, "source_pdb_sha256"),
        summary_sha256=_required_string(record, "summary_sha256"),
        interaction_sha256=_required_string(record, "interaction_sha256"),
        individual_energies_sha256=_required_string(
            record,
            "individual_energies_sha256",
        ),
        interface_residues_sha256=_required_string(
            record,
            "interface_residues_sha256",
        ),
        protein_chain_group=_required_string(record, "protein_chain_group"),
        dna_chain_group=_required_string(record, "dna_chain_group"),
        reported_group1=_required_string(record, "reported_group1"),
        reported_group2=_required_string(record, "reported_group2"),
        intraclashes_protein=_required_number(record, "intraclashes_protein"),
        intraclashes_dna=_required_number(record, "intraclashes_dna"),
        stability_protein=_required_number(record, "stability_protein"),
        stability_dna=_required_number(record, "stability_dna"),
        interaction_energy=_required_number(record, "interaction_energy"),
        energy_terms=terms,
        number_of_residues=_required_integer(record, "number_of_residues"),
        interface_residue_count=_required_integer(
            record,
            "interface_residue_count",
        ),
        interface_residue_tokens=tuple(
            _required_string_value(item, "interface_residue_token")
            for item in _value_list(record, "interface_residue_tokens")
        ),
        interface_residues_clashing=_required_integer(
            record,
            "interface_residues_clashing",
        ),
        interface_residues_vdw_clashing=_required_integer(
            record,
            "interface_residues_vdw_clashing",
        ),
        interface_residues_bb_clashing=_required_integer(
            record,
            "interface_residues_bb_clashing",
        ),
    )
    _require_model_record(model.to_record(), record, "FoldX run")
    return model


def _comparison_model(
    record: dict[str, Any],
) -> FoldXComplexGroupingComparison:
    model = FoldXComplexGroupingComparison(
        coordinate_state=_required_string(record, "coordinate_state"),
        automatic_run_id=_required_string(record, "automatic_run_id"),
        explicit_run_id=_required_string(record, "explicit_run_id"),
        interaction_energy_absolute_difference=_required_number(
            record,
            "interaction_energy_absolute_difference",
        ),
        maximum_energy_term_absolute_difference=_required_number(
            record,
            "maximum_energy_term_absolute_difference",
        ),
        maximum_group_stability_absolute_difference=_required_number(
            record,
            "maximum_group_stability_absolute_difference",
        ),
        maximum_intraclashes_absolute_difference=_required_number(
            record,
            "maximum_intraclashes_absolute_difference",
        ),
        interface_sets_equal=_required_boolean(
            record,
            "interface_sets_equal",
        ),
        within_tolerance=_required_boolean(record, "within_tolerance"),
    )
    _require_model_record(model.to_record(), record, "grouping comparison")
    return model


def _sensitivity_model(
    record: dict[str, Any],
) -> FoldXComplexCoordinateSensitivity:
    changes = tuple(
        _energy_term_model(item)
        for item in _record_list(record, "energy_term_changes")
    )
    target_jaccard = record.get("target_interface_jaccard")
    if target_jaccard is not None:
        target_jaccard = _required_number(record, "target_interface_jaccard")
    model = FoldXComplexCoordinateSensitivity(
        prepared_run_id=_required_string(record, "prepared_run_id"),
        repaired_run_id=_required_string(record, "repaired_run_id"),
        prepared_interaction_energy=_required_number(
            record,
            "prepared_interaction_energy",
        ),
        repaired_interaction_energy=_required_number(
            record,
            "repaired_interaction_energy",
        ),
        interaction_energy_change=_required_number(
            record,
            "interaction_energy_change",
        ),
        interaction_energy_sign_changed=_required_boolean(
            record,
            "interaction_energy_sign_changed",
        ),
        prepared_interface_residue_count=_required_integer(
            record,
            "prepared_interface_residue_count",
        ),
        repaired_interface_residue_count=_required_integer(
            record,
            "repaired_interface_residue_count",
        ),
        interface_intersection_count=_required_integer(
            record,
            "interface_intersection_count",
        ),
        interface_prepared_only_count=_required_integer(
            record,
            "interface_prepared_only_count",
        ),
        interface_repaired_only_count=_required_integer(
            record,
            "interface_repaired_only_count",
        ),
        interface_jaccard=_required_number(record, "interface_jaccard"),
        protein_interface_jaccard=_required_number(
            record,
            "protein_interface_jaccard",
        ),
        dna_interface_jaccard=_required_number(
            record,
            "dna_interface_jaccard",
        ),
        target_interface_jaccard=target_jaccard,
        prepared_target_interface_tokens=tuple(
            _required_string_value(item, "prepared_target_interface_token")
            for item in _value_list(
                record,
                "prepared_target_interface_tokens",
            )
        ),
        repaired_target_interface_tokens=tuple(
            _required_string_value(item, "repaired_target_interface_token")
            for item in _value_list(
                record,
                "repaired_target_interface_tokens",
            )
        ),
        energy_term_changes=changes,
    )
    _require_model_record(model.to_record(), record, "coordinate sensitivity")
    return model


def _issue_model(record: dict[str, Any]) -> FoldXComplexIssue:
    state = record.get("coordinate_state")
    run_id = record.get("run_id")
    model = FoldXComplexIssue(
        severity=_required_string(record, "severity"),
        code=_required_string(record, "code"),
        message=_required_string(record, "message"),
        coordinate_state=(
            _required_string_value(state, "coordinate_state")
            if state is not None
            else None
        ),
        run_id=(
            _required_string_value(run_id, "run_id")
            if run_id is not None
            else None
        ),
    )
    _require_model_record(model.to_record(), record, "protein-DNA issue")
    return model


def _energy_term_model(record: dict[str, Any]) -> FoldXComplexEnergyTerm:
    model = FoldXComplexEnergyTerm(
        name=_required_string(record, "name"),
        value=_required_number(record, "value"),
    )
    _require_model_record(model.to_record(), record, "energy term")
    return model


def _require_model_record(
    observed: dict[str, Any],
    expected: dict[str, Any],
    label: str,
) -> None:
    if observed != expected:
        raise FoldXDNAContactError(
            f"{label} cannot be reproduced from its source fields"
        )


def _value_list(parent: dict[str, Any], field: str) -> list[Any]:
    value = parent.get(field)
    if not isinstance(value, list):
        raise FoldXDNAContactError(f"protein-DNA result has invalid {field}")
    return value


def _record_list(
    parent: dict[str, Any],
    field: str,
) -> list[dict[str, Any]]:
    value = parent.get(field)
    if not isinstance(value, list):
        raise FoldXDNAContactError(f"protein-DNA result has invalid {field}")
    if not all(isinstance(item, dict) for item in value):
        raise FoldXDNAContactError(
            f"protein-DNA result {field} must contain objects"
        )
    return value


def _record_object(
    parent: dict[str, Any],
    field: str,
) -> dict[str, Any]:
    value = parent.get(field)
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"protein-DNA result has invalid {field}")
    return value


def _required_string(parent: dict[str, Any], field: str) -> str:
    return _required_string_value(parent.get(field), field)


def _required_string_value(value: object, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise FoldXDNAContactError(
            f"protein-DNA result has invalid {field}"
        )
    return value


def _required_number(parent: dict[str, Any], field: str) -> float:
    value = parent.get(field)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise FoldXDNAContactError(
            f"protein-DNA result has invalid {field}"
        )
    return float(value)


def _required_integer(parent: dict[str, Any], field: str) -> int:
    value = parent.get(field)
    if isinstance(value, bool) or not isinstance(value, int):
        raise FoldXDNAContactError(
            f"protein-DNA result has invalid {field}"
        )
    return value


def _required_boolean(parent: dict[str, Any], field: str) -> bool:
    value = parent.get(field)
    if not isinstance(value, bool):
        raise FoldXDNAContactError(
            f"protein-DNA result has invalid {field}"
        )
    return value


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise FoldXDNAContactError("protein-DNA manifest has no output hashes")
    registered = set(hashes)
    actual = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and path.name != _MANIFEST
    }
    if registered != actual:
        raise FoldXDNAContactError(
            "protein-DNA verification file set differs from the manifest"
        )
    for relative, expected in hashes.items():
        if not isinstance(expected, str) or not _SHA256_RE.fullmatch(expected):
            raise FoldXDNAContactError(
                f"invalid hash in protein-DNA manifest: {relative}"
            )
        path = root / relative
        if path.is_symlink() or not path.is_file():
            raise FoldXDNAContactError(
                f"missing or unsafe protein-DNA output: {relative}"
            )
        observed = hashlib.sha256(path.read_bytes()).hexdigest()
        if observed != expected:
            raise FoldXDNAContactError(
                f"protein-DNA output hash mismatch: {relative}"
            )


def _require_json_matches(path: Path, expected: object, label: str) -> None:
    observed = _read_json(path)
    if observed != expected:
        raise FoldXDNAContactError(f"{label} records disagree with the result")


def _require_jsonl_matches(path: Path, expected: object, label: str) -> None:
    observed = _read_jsonl(path)
    if observed != expected:
        raise FoldXDNAContactError(f"{label} records disagree with the result")


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise FoldXDNAContactError(f"could not read JSON: {path}") from exc
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"JSON object expected: {path}")
    return value


def _read_jsonl(path: Path) -> list[dict[str, Any]]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeError) as exc:
        raise FoldXDNAContactError(f"could not read JSONL: {path}") from exc
    records: list[dict[str, Any]] = []
    for line in lines:
        if not line.strip():
            continue
        try:
            value = json.loads(line)
        except json.JSONDecodeError as exc:
            raise FoldXDNAContactError(f"malformed JSONL: {path}") from exc
        if not isinstance(value, dict):
            raise FoldXDNAContactError(f"JSONL object expected: {path}")
        records.append(value)
    return records
