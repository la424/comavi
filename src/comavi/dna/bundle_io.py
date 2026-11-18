"""Verification and loading for protein-DNA geometry bundles."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

from ..domain import DomainValidationError
from ..structures.models import StructureIssueSeverity
from .errors import ProteinDNAGeometryError
from .models import (
    DNAAtomRegion,
    NucleotideContactSummary,
    ProteinDNAContactPair,
    ProteinDNAGeometryBundle,
    ProteinDNAGeometryIssue,
    ProteinDNAGeometryParameters,
    ProteinDNAGeometryResult,
    ResidueContactSummary,
    ResidueDistanceStatus,
    ResidueProximityClass,
)

_SCOPE = "protein_dna_contact_geometry_v1"
_MANIFEST = "protein_dna_geometry_manifest.json"
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def load_protein_dna_geometry(directory: str | Path) -> ProteinDNAGeometryBundle:
    """Load and hash-verify a complete protein-DNA geometry bundle."""

    root = Path(directory)
    if not root.is_dir() or root.is_symlink():
        raise ProteinDNAGeometryError(
            f"protein-DNA geometry bundle is not a regular directory: {root}"
        )
    manifest = _read_json(root / _MANIFEST)
    if manifest.get("geometry_scope") != _SCOPE:
        raise ProteinDNAGeometryError("unrecognized protein-DNA geometry scope")
    _verify_files(root, manifest)
    try:
        result_record = _read_json(root / "protein_dna_geometry.json")
        parameters_record = _required_object(result_record, "parameters")
        issues = tuple(
            ProteinDNAGeometryIssue(
                severity=StructureIssueSeverity(_required_string(item, "severity")),
                code=_required_string(item, "code"),
                message=_required_string(item, "message"),
                exported_residue_id=_optional_string(item.get("exported_residue_id")),
                nucleotide_id=_optional_string(item.get("nucleotide_id")),
            )
            for item in _read_jsonl(root / "geometry_issues.jsonl")
        )
        result = ProteinDNAGeometryResult(
            geometry_id=_required_string(result_record, "geometry_id"),
            engine_version=_required_string(result_record, "engine_version"),
            schema_version=_required_positive_int(result_record, "schema_version"),
            specification=_required_string(result_record, "specification"),
            analysis_view_manifest_sha256=_required_string(
                result_record, "analysis_view_manifest_sha256"
            ),
            view_id=_required_string(result_record, "view_id"),
            target_component_id=_required_string(result_record, "target_component_id"),
            nucleic_acid_component_ids=_string_tuple(
                result_record.get("nucleic_acid_component_ids"),
                "nucleic_acid_component_ids",
            ),
            parameters=ProteinDNAGeometryParameters(
                direct_contact_cutoff_angstrom=_required_number(
                    parameters_record, "direct_contact_cutoff_angstrom"
                ),
                nearby_cutoff_angstrom=_required_number(
                    parameters_record, "nearby_cutoff_angstrom"
                ),
                polar_close_contact_cutoff_angstrom=_required_number(
                    parameters_record, "polar_close_contact_cutoff_angstrom"
                ),
                salt_bridge_compatible_cutoff_angstrom=_required_number(
                    parameters_record, "salt_bridge_compatible_cutoff_angstrom"
                ),
                include_hydrogens=_required_bool(
                    parameters_record,
                    "include_hydrogens",
                ),
            ),
            contact_pair_count=_required_nonnegative_int(
                result_record, "contact_pair_count"
            ),
            residue_summary_count=_required_nonnegative_int(
                result_record, "residue_summary_count"
            ),
            nucleotide_summary_count=_required_nonnegative_int(
                result_record, "nucleotide_summary_count"
            ),
            required_residue_count=_required_nonnegative_int(
                result_record, "required_residue_count"
            ),
            issues=issues,
        )
        contact_pairs = tuple(
            _contact_pair(item) for item in _read_jsonl(root / "contact_pairs.jsonl")
        )
        residue_summaries = tuple(
            _residue_summary(item)
            for item in _read_jsonl(root / "residue_geometry.jsonl")
        )
        nucleotide_summaries = tuple(
            _nucleotide_summary(item)
            for item in _read_jsonl(root / "nucleotide_geometry.jsonl")
        )
        bundle = ProteinDNAGeometryBundle(
            result=result,
            contact_pairs=contact_pairs,
            residue_summaries=residue_summaries,
            nucleotide_summaries=nucleotide_summaries,
        )
    except DomainValidationError as exc:
        raise ProteinDNAGeometryError(
            f"protein-DNA geometry records violate the scientific schema: {exc}"
        ) from exc
    if manifest.get("summary") != result.summary():
        raise ProteinDNAGeometryError(
            "geometry manifest summary disagrees with canonical records"
        )
    if manifest.get("engine_version") != result.engine_version:
        raise ProteinDNAGeometryError(
            "geometry manifest engine_version disagrees with canonical records"
        )
    if manifest.get("schema_version") != result.schema_version:
        raise ProteinDNAGeometryError(
            "geometry manifest schema_version disagrees with canonical records"
        )
    source = _required_object(manifest, "source")
    if source.get("analysis_view_manifest_sha256") != (
        result.analysis_view_manifest_sha256
    ):
        raise ProteinDNAGeometryError(
            "geometry manifest source hash disagrees with canonical records"
        )
    if source.get("view_id") != result.view_id:
        raise ProteinDNAGeometryError(
            "geometry manifest view_id disagrees with canonical records"
        )
    contract = _required_object(manifest, "scientific_contract")
    required_contract = {
        "foldx_invoked": False,
        "energetic_effect_estimated": False,
        "target_component_explicit": True,
        "nucleic_acid_components_explicit": True,
        "hydrogen_bond_geometry_validated": False,
        "salt_bridge_geometry_validated": False,
        "wild_type_coordinates_only": True,
        "mutant_coordinates_evaluated": False,
    }
    if contract != required_contract:
        raise ProteinDNAGeometryError(
            "geometry manifest scientific contract is incomplete or altered"
        )
    return bundle


def _contact_pair(record: dict[str, Any]) -> ProteinDNAContactPair:
    item = ProteinDNAContactPair(
        target_component_id=_required_string(record, "target_component_id"),
        exported_residue_id=_required_string(record, "exported_residue_id"),
        protein_chain_id=_required_string(record, "protein_chain_id"),
        protein_residue_number=_required_int(record, "protein_residue_number"),
        protein_insertion_code=_optional_string(record.get("protein_insertion_code")),
        protein_residue_name=_required_string(record, "protein_residue_name"),
        protein_atom_name=_required_string(record, "protein_atom_name"),
        protein_element=_required_string(record, "protein_element"),
        protein_accession=_optional_string(record.get("protein_accession")),
        reference_position=_optional_positive_int(record.get("reference_position")),
        reference_amino_acid=_optional_string(record.get("reference_amino_acid")),
        nucleic_acid_component_id=_required_string(
            record, "nucleic_acid_component_id"
        ),
        nucleotide_id=_required_string(record, "nucleotide_id"),
        dna_chain_id=_required_string(record, "dna_chain_id"),
        dna_residue_number=_required_int(record, "dna_residue_number"),
        dna_insertion_code=_optional_string(record.get("dna_insertion_code")),
        dna_residue_name=_required_string(record, "dna_residue_name"),
        dna_atom_name=_required_string(record, "dna_atom_name"),
        dna_element=_required_string(record, "dna_element"),
        dna_region=DNAAtomRegion(_required_string(record, "dna_region")),
        distance_angstrom=_required_number(record, "distance_angstrom"),
        polar_close_contact=_required_bool(record, "polar_close_contact"),
        salt_bridge_compatible=_required_bool(record, "salt_bridge_compatible"),
    )
    _require_identifier(record, "contact_pair_id", item.contact_pair_id)
    return item


def _residue_summary(record: dict[str, Any]) -> ResidueContactSummary:
    item = ResidueContactSummary(
        target_component_id=_required_string(record, "target_component_id"),
        exported_residue_id=_required_string(record, "exported_residue_id"),
        protein_chain_id=_required_string(record, "protein_chain_id"),
        protein_residue_number=_required_int(record, "protein_residue_number"),
        protein_insertion_code=_optional_string(record.get("protein_insertion_code")),
        protein_residue_name=_required_string(record, "protein_residue_name"),
        protein_accession=_optional_string(record.get("protein_accession")),
        reference_position=_optional_positive_int(record.get("reference_position")),
        reference_amino_acid=_optional_string(record.get("reference_amino_acid")),
        required_residue=_required_bool(record, "required_residue"),
        distance_status=ResidueDistanceStatus(
            _required_string(record, "distance_status")
        ),
        proximity_class=ResidueProximityClass(
            _required_string(record, "proximity_class")
        ),
        minimum_distance_angstrom=_optional_number(
            record.get("minimum_distance_angstrom")
        ),
        distance_lower_bound_angstrom=_optional_number(
            record.get("distance_lower_bound_angstrom")
        ),
        nearest_nucleotide_id=_optional_string(record.get("nearest_nucleotide_id")),
        direct_atom_pair_count=_required_nonnegative_int(
            record, "direct_atom_pair_count"
        ),
        contacted_nucleotide_ids=_string_tuple(
            record.get("contacted_nucleotide_ids"), "contacted_nucleotide_ids"
        ),
        phosphate_pair_count=_required_nonnegative_int(
            record, "phosphate_pair_count"
        ),
        sugar_pair_count=_required_nonnegative_int(record, "sugar_pair_count"),
        base_pair_count=_required_nonnegative_int(record, "base_pair_count"),
        unknown_region_pair_count=_required_nonnegative_int(
            record, "unknown_region_pair_count"
        ),
        polar_close_contact_count=_required_nonnegative_int(
            record, "polar_close_contact_count"
        ),
        salt_bridge_compatible_count=_required_nonnegative_int(
            record, "salt_bridge_compatible_count"
        ),
    )
    _require_identifier(record, "residue_summary_id", item.residue_summary_id)
    return item


def _nucleotide_summary(record: dict[str, Any]) -> NucleotideContactSummary:
    item = NucleotideContactSummary(
        nucleic_acid_component_id=_required_string(
            record, "nucleic_acid_component_id"
        ),
        nucleotide_id=_required_string(record, "nucleotide_id"),
        dna_chain_id=_required_string(record, "dna_chain_id"),
        dna_residue_number=_required_int(record, "dna_residue_number"),
        dna_insertion_code=_optional_string(record.get("dna_insertion_code")),
        dna_residue_name=_required_string(record, "dna_residue_name"),
        minimum_distance_angstrom=_optional_number(
            record.get("minimum_distance_angstrom")
        ),
        distance_lower_bound_angstrom=_optional_number(
            record.get("distance_lower_bound_angstrom")
        ),
        direct_atom_pair_count=_required_nonnegative_int(
            record, "direct_atom_pair_count"
        ),
        contacted_exported_residue_ids=_string_tuple(
            record.get("contacted_exported_residue_ids"),
            "contacted_exported_residue_ids",
        ),
        phosphate_pair_count=_required_nonnegative_int(
            record, "phosphate_pair_count"
        ),
        sugar_pair_count=_required_nonnegative_int(record, "sugar_pair_count"),
        base_pair_count=_required_nonnegative_int(record, "base_pair_count"),
        unknown_region_pair_count=_required_nonnegative_int(
            record, "unknown_region_pair_count"
        ),
        polar_close_contact_count=_required_nonnegative_int(
            record, "polar_close_contact_count"
        ),
        salt_bridge_compatible_count=_required_nonnegative_int(
            record, "salt_bridge_compatible_count"
        ),
    )
    _require_identifier(record, "nucleotide_summary_id", item.nucleotide_summary_id)
    return item


def _verify_files(root: Path, manifest: dict[str, Any]) -> None:
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise ProteinDNAGeometryError("geometry manifest has no output hash registry")
    expected = set(hashes) | {_MANIFEST}
    entries = list(root.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise ProteinDNAGeometryError(
            "geometry bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise ProteinDNAGeometryError(
            "geometry bundle contents differ from its manifest; "
            f"extra={sorted(actual - expected)}, missing={sorted(expected - actual)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise ProteinDNAGeometryError("geometry output hash registry is malformed")
        if Path(name).name != name or name in {".", "..", _MANIFEST}:
            raise ProteinDNAGeometryError(
                "geometry output hash registry contains an unsafe file name"
            )
        if not _SHA256_RE.fullmatch(expected_hash):
            raise ProteinDNAGeometryError(
                "geometry output hash registry contains an invalid SHA-256"
            )
        observed = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if observed != expected_hash:
            raise ProteinDNAGeometryError(
                f"geometry output SHA-256 mismatch for {name}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ProteinDNAGeometryError(f"could not read JSON file {path}") from exc
    if not isinstance(value, dict):
        raise ProteinDNAGeometryError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path) -> list[dict[str, Any]]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise ProteinDNAGeometryError(f"could not read JSONL file {path}") from exc
    records: list[dict[str, Any]] = []
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        try:
            record = json.loads(line)
        except json.JSONDecodeError as exc:
            raise ProteinDNAGeometryError(
                f"invalid JSONL at {path}:{line_number}"
            ) from exc
        if not isinstance(record, dict):
            raise ProteinDNAGeometryError(
                f"JSONL record must be an object at {path}:{line_number}"
            )
        records.append(record)
    return records


def _required_object(record: dict[str, Any], field: str) -> dict[str, Any]:
    value = record.get(field)
    if not isinstance(value, dict):
        raise ProteinDNAGeometryError(f"{field} must be an object")
    return value


def _required_string(record: dict[str, Any], field: str) -> str:
    value = record.get(field)
    if not isinstance(value, str) or not value.strip():
        raise ProteinDNAGeometryError(f"{field} must be a nonempty string")
    return value.strip()


def _optional_string(value: object) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ProteinDNAGeometryError("optional string must be nonempty when present")
    return value.strip()


def _required_int(record: dict[str, Any], field: str) -> int:
    value = record.get(field)
    if isinstance(value, bool) or not isinstance(value, int):
        raise ProteinDNAGeometryError(f"{field} must be an integer")
    return value


def _required_positive_int(record: dict[str, Any], field: str) -> int:
    value = _required_int(record, field)
    if value <= 0:
        raise ProteinDNAGeometryError(f"{field} must be positive")
    return value


def _required_nonnegative_int(record: dict[str, Any], field: str) -> int:
    value = _required_int(record, field)
    if value < 0:
        raise ProteinDNAGeometryError(f"{field} cannot be negative")
    return value


def _optional_positive_int(value: object) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise ProteinDNAGeometryError("optional integer must be positive")
    return value


def _required_number(record: dict[str, Any], field: str) -> float:
    value = record.get(field)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ProteinDNAGeometryError(f"{field} must be numeric")
    return float(value)


def _optional_number(value: object) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ProteinDNAGeometryError("optional number must be numeric")
    return float(value)


def _required_bool(record: dict[str, Any], field: str) -> bool:
    value = record.get(field)
    if not isinstance(value, bool):
        raise ProteinDNAGeometryError(f"{field} must be boolean")
    return value


def _string_tuple(value: object, field: str) -> tuple[str, ...]:
    if not isinstance(value, list):
        raise ProteinDNAGeometryError(f"{field} must be a list")
    result = []
    for item in value:
        if not isinstance(item, str) or not item.strip():
            raise ProteinDNAGeometryError(f"{field} entries must be nonempty strings")
        result.append(item.strip())
    return tuple(result)


def _require_identifier(record: dict[str, Any], field: str, expected: str) -> None:
    if _required_string(record, field) != expected:
        raise ProteinDNAGeometryError(f"{field} disagrees with canonical identity")
