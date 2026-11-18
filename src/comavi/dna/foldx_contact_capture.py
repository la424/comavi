"""Verification of captured FoldX DNAContact runs.

The workflow verifies capture integrity, parses the FoldX residue-set output,
maps every reported residue back to a reviewed COMAVI analysis view, compares
membership with an independent heavy-atom geometry screen, and records how
RepairPDB changes both coordinates and contact membership.

No residue-pair mapping, mutation effect, binding energy, or ISDS contribution
is inferred from DNAContact output.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import shlex
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any

from ..domain import PolymerType
from ..domain.common import stable_identifier
from ..structures import (
    analysis_view_manifest_sha256,
    load_prepared_analysis_view,
)
from ..structures.models import StructureIssueSeverity
from ..structures.view_models import PreparedAnalysisView
from ..version import (
    ENGINE_VERSION,
    FOLDX_DNA_CONTACT_SPECIFICATION,
    SCHEMA_VERSION,
)
from .bundle_io import load_protein_dna_geometry
from .errors import (
    FoldXDNAContactError,
    FoldXDNAContactOutputExistsError,
)
from .foldx_contact_coordinates import (
    CoordinateContactEvidence,
    analyze_coordinate_contact_sets,
    exported_residue_symbol,
    summarize_repair_coordinate_changes,
)
from .foldx_contact_models import (
    FoldXContactCoordinateSensitivity,
    FoldXContactMappedResidue,
    FoldXDNAContactCaptureBundle,
    FoldXDNAContactCaptureResult,
    FoldXDNAContactCoordinateState,
    FoldXDNAContactIssue,
    FoldXDNAContactScope,
    FoldXDNAContactVerificationOutcome,
    FoldXGeometrySetComparison,
    ParsedFoldXDNAContactOutput,
    RequiredResidueContactEvidence,
    contact_conclusion,
)
from .foldx_contact_output import write_foldx_dnacontact_verification
from .foldx_contact_parser import parse_foldx_dnacontact_file

_CAPTURE_SCOPE = "comavi_6ltj_dnacontact_output_capture_v1"
_SHA_LINE = re.compile(r"^([0-9a-fA-F]{64})\s+\*?(.+?)\s*$")
_EXPECTED_DIRECTORIES = (
    "raw_dnacontact",
    "repair",
    "repaired_dnacontact",
)


@dataclass(frozen=True, slots=True)
class _CaptureAnalysis:
    bundle: FoldXDNAContactCaptureBundle
    capture_context: dict[str, Any]
    prepared_fxout: bytes
    repaired_fxout: bytes


def verify_foldx_dnacontact_capture(
    capture: str | Path,
    *,
    prepared_view_directory: str | Path,
    geometry_directory: str | Path,
    output_directory: str | Path,
    overwrite: bool = False,
) -> FoldXDNAContactVerificationOutcome:
    """Verify a DNAContact capture and write an atomic comparison bundle."""

    source = Path(capture).expanduser().resolve()
    if not source.exists() or source.is_symlink():
        raise FoldXDNAContactError(
            f"DNAContact capture is missing or unsafe: {source}"
        )
    with tempfile.TemporaryDirectory(prefix="comavi-dnacontact-capture-") as tmp:
        root = _materialize_capture(source, Path(tmp))
        analysis = _analyze_capture_root(
            root,
            prepared_view_directory=prepared_view_directory,
            geometry_directory=geometry_directory,
        )
        output = write_foldx_dnacontact_verification(
            analysis.bundle,
            output_directory,
            capture_context=analysis.capture_context,
            prepared_fxout=analysis.prepared_fxout,
            repaired_fxout=analysis.repaired_fxout,
            overwrite=overwrite,
        )
    return FoldXDNAContactVerificationOutcome(
        output_directory=str(output),
        summary=analysis.bundle.result.summary(),
    )


def _materialize_capture(source: Path, temporary: Path) -> Path:
    if source.is_dir():
        return _locate_capture_root(source)
    if source.suffix.lower() != ".zip":
        raise FoldXDNAContactError(
            "DNAContact capture must be a directory or .zip archive"
        )
    extraction = temporary / "extracted"
    extraction.mkdir()
    try:
        with zipfile.ZipFile(source) as archive:
            _validate_zip_members(archive)
            archive.extractall(extraction)
    except (OSError, zipfile.BadZipFile) as exc:
        raise FoldXDNAContactError(
            f"could not read DNAContact capture archive: {source.name}"
        ) from exc
    return _locate_capture_root(extraction)


def _validate_zip_members(archive: zipfile.ZipFile) -> None:
    for item in archive.infolist():
        path = PurePosixPath(item.filename)
        if path.is_absolute() or ".." in path.parts:
            raise FoldXDNAContactError(
                f"unsafe path in DNAContact capture archive: {item.filename}"
            )
        mode = (item.external_attr >> 16) & 0o170000
        if mode == 0o120000:
            raise FoldXDNAContactError(
                "symbolic links are not allowed in DNAContact captures: "
                f"{item.filename}"
            )


def _locate_capture_root(root: Path) -> Path:
    candidates = [root]
    candidates.extend(path for path in root.iterdir() if path.is_dir())
    valid = []
    for candidate in candidates:
        if not (candidate / "CAPTURE_CONTEXT.json").is_file():
            continue
        if not (candidate / "SHA256SUMS.txt").is_file():
            continue
        if all((candidate / name).is_dir() for name in _EXPECTED_DIRECTORIES):
            valid.append(candidate)
    if len(valid) != 1:
        raise FoldXDNAContactError(
            "DNAContact capture must contain exactly one context root"
        )
    return valid[0]


def _analyze_capture_root(
    root: Path,
    *,
    prepared_view_directory: str | Path,
    geometry_directory: str | Path,
) -> _CaptureAnalysis:
    checksum_count = _verify_checksum_registry(root)
    context = _read_json(root / "CAPTURE_CONTEXT.json")
    _validate_capture_context(context)

    prepared_artifacts = load_prepared_analysis_view(prepared_view_directory)
    prepared = prepared_artifacts.prepared_view
    if prepared_artifacts.pdb_text is None or prepared.has_errors:
        raise FoldXDNAContactError(
            "DNAContact verification requires an unblocked prepared view"
        )
    geometry_bundle = load_protein_dna_geometry(geometry_directory)
    view_manifest_sha = analysis_view_manifest_sha256(prepared_view_directory)
    geometry_manifest_path = (
        Path(geometry_directory) / "protein_dna_geometry_manifest.json"
    )
    geometry_manifest_sha = _sha256_file(geometry_manifest_path)
    if geometry_bundle.result.analysis_view_manifest_sha256 != view_manifest_sha:
        raise FoldXDNAContactError(
            "geometry bundle does not derive from the supplied analysis view"
        )
    if geometry_bundle.result.view_id != prepared.analysis_view.view_id:
        raise FoldXDNAContactError(
            "geometry bundle view identity disagrees with the supplied view"
        )
    if (
        geometry_bundle.result.target_component_id
        != prepared.analysis_view.target_component_id
    ):
        raise FoldXDNAContactError(
            "geometry target component disagrees with the supplied view"
        )

    context_view = _required_object(context, "input_view")
    context_view_name = _required_string(context_view, "file_name")
    context_view_sha = _required_sha256(context_view, "sha256")
    if context_view_name != "prepared_view.pdb":
        raise FoldXDNAContactError(
            "capture input_view file name must be prepared_view.pdb"
        )
    if prepared.pdb_sha256 != context_view_sha:
        raise FoldXDNAContactError(
            "capture input-view SHA-256 disagrees with the reviewed analysis view"
        )

    raw_directory = root / "raw_dnacontact"
    repair_directory = root / "repair"
    repaired_directory = root / "repaired_dnacontact"
    raw_pdb = raw_directory / "prepared_view.pdb"
    repair_input = repair_directory / "prepared_view.pdb"
    repair_output = repair_directory / "prepared_view_Repair.pdb"
    repaired_pdb = repaired_directory / "repaired_view.pdb"
    for candidate in (raw_pdb, repair_input, repair_output, repaired_pdb):
        if not candidate.is_file() or candidate.is_symlink():
            raise FoldXDNAContactError(
                f"DNAContact capture is missing required coordinate file: "
                f"{candidate.relative_to(root)}"
            )
    if _sha256_file(raw_pdb) != context_view_sha:
        raise FoldXDNAContactError(
            "raw DNAContact coordinate hash disagrees with capture context"
        )
    if _sha256_file(repair_input) != context_view_sha:
        raise FoldXDNAContactError(
            "RepairPDB input hash disagrees with capture context"
        )
    if _sha256_file(repair_output) != _sha256_file(repaired_pdb):
        raise FoldXDNAContactError(
            "repaired DNAContact input is not the captured RepairPDB output"
        )

    _validate_run_directory(
        raw_directory,
        expected_command="DNAContact",
        expected_pdb="prepared_view.pdb",
    )
    _validate_run_directory(
        repair_directory,
        expected_command="RepairPDB",
        expected_pdb="prepared_view.pdb",
        require_repair_settings=True,
    )
    _validate_run_directory(
        repaired_directory,
        expected_command="DNAContact",
        expected_pdb="repaired_view.pdb",
    )

    raw_fxout = _unique_file(raw_directory, "DC_*.fxout")
    repaired_fxout = _unique_file(repaired_directory, "DC_*.fxout")
    raw_output = parse_foldx_dnacontact_file(
        raw_fxout,
        coordinate_state=FoldXDNAContactCoordinateState.PREPARED,
    )
    repaired_output = parse_foldx_dnacontact_file(
        repaired_fxout,
        coordinate_state=FoldXDNAContactCoordinateState.REPAIRED,
    )
    if Path(raw_output.structure_reference).name != "prepared_view.pdb":
        raise FoldXDNAContactError(
            "raw DNAContact output references an unexpected coordinate file"
        )
    if Path(repaired_output.structure_reference).name != "repaired_view.pdb":
        raise FoldXDNAContactError(
            "repaired DNAContact output references an unexpected coordinate file"
        )

    mapped = _map_outputs_to_view(
        (raw_output, repaired_output),
        prepared=prepared,
    )
    cutoff = geometry_bundle.result.parameters.direct_contact_cutoff_angstrom
    prepared_geometry = analyze_coordinate_contact_sets(
        raw_pdb,
        prepared=prepared,
        direct_cutoff_angstrom=cutoff,
    )
    repaired_geometry = analyze_coordinate_contact_sets(
        repaired_pdb,
        prepared=prepared,
        direct_cutoff_angstrom=cutoff,
    )
    if prepared_geometry.coordinate_sha256 != context_view_sha:
        raise FoldXDNAContactError(
            "independent prepared-coordinate analysis used the wrong input hash"
        )
    geometry_direct_ids = {
        item.exported_residue_id
        for item in geometry_bundle.residue_summaries
        if item.direct_atom_pair_count > 0
    }
    if geometry_direct_ids != set(prepared_geometry.target_residue_ids):
        raise FoldXDNAContactError(
            "recomputed prepared-coordinate target geometry disagrees with the "
            "verified geometry bundle"
        )

    foldx_sets = _foldx_contact_sets(mapped)
    geometry_sets = {
        FoldXDNAContactCoordinateState.PREPARED: _geometry_scopes(
            prepared_geometry
        ),
        FoldXDNAContactCoordinateState.REPAIRED: _geometry_scopes(
            repaired_geometry
        ),
    }
    comparisons = tuple(
        _compare_sets(
            state,
            scope,
            foldx_sets[state][scope],
            geometry_sets[state][scope],
        )
        for state in FoldXDNAContactCoordinateState
        for scope in FoldXDNAContactScope
    )
    sensitivities = tuple(
        _coordinate_sensitivity(
            scope,
            foldx_sets[FoldXDNAContactCoordinateState.PREPARED][scope],
            foldx_sets[FoldXDNAContactCoordinateState.REPAIRED][scope],
        )
        for scope in FoldXDNAContactScope
    )
    repair_summary = summarize_repair_coordinate_changes(
        prepared_geometry,
        repaired_geometry,
    )
    required_evidence = _required_residue_evidence(
        prepared,
        prepared_geometry,
        repaired_geometry,
        foldx_sets,
    )
    issues = _build_issues(
        comparisons,
        sensitivities,
        repair_summary,
        required_evidence,
    )

    foldx_context = _required_object(context, "foldx")
    binary_name = _required_string(foldx_context, "binary_name")
    binary_sha = _required_sha256(foldx_context, "sha256")
    capture_scope = _required_string(context, "capture_scope")
    capture_context_sha = _sha256_file(root / "CAPTURE_CONTEXT.json")
    capture_id = stable_identifier(
        "fxdccap",
        capture_scope,
        capture_context_sha,
        binary_sha,
        context_view_sha,
        _sha256_file(repair_output),
    )
    result = FoldXDNAContactCaptureResult(
        capture_id=capture_id,
        engine_version=ENGINE_VERSION,
        schema_version=SCHEMA_VERSION,
        specification=FOLDX_DNA_CONTACT_SPECIFICATION,
        capture_scope=capture_scope,
        foldx_binary_name=binary_name,
        foldx_binary_sha256=binary_sha,
        analysis_view_manifest_sha256=view_manifest_sha,
        geometry_manifest_sha256=geometry_manifest_sha,
        view_id=prepared.analysis_view.view_id,
        target_component_id=prepared.analysis_view.target_component_id or "",
        direct_contact_cutoff_angstrom=cutoff,
        primary_coordinate_state=FoldXDNAContactCoordinateState.REPAIRED,
        parsed_outputs=(raw_output, repaired_output),
        mapped_residue_count=len(mapped),
        comparisons=comparisons,
        coordinate_sensitivities=sensitivities,
        repair_summary=repair_summary,
        required_residue_evidence=required_evidence,
        issues=issues,
        checksum_count=checksum_count,
    )
    bundle = FoldXDNAContactCaptureBundle(
        result=result,
        mapped_residues=mapped,
    )
    return _CaptureAnalysis(
        bundle=bundle,
        capture_context=context,
        prepared_fxout=raw_fxout.read_bytes(),
        repaired_fxout=repaired_fxout.read_bytes(),
    )


def _verify_checksum_registry(root: Path) -> int:
    registry = root / "SHA256SUMS.txt"
    try:
        lines = registry.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise FoldXDNAContactError("could not read capture checksum registry") from exc
    expected: dict[str, str] = {}
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        match = _SHA_LINE.fullmatch(line)
        if match is None:
            raise FoldXDNAContactError(
                f"malformed checksum line {line_number} in SHA256SUMS.txt"
            )
        digest = match.group(1).lower()
        relative = match.group(2).strip()
        if relative.startswith("./"):
            relative = relative[2:]
        path = PurePosixPath(relative)
        if path.is_absolute() or ".." in path.parts or not relative:
            raise FoldXDNAContactError(
                f"unsafe checksum path at line {line_number}: {relative!r}"
            )
        if relative == "SHA256SUMS.txt":
            raise FoldXDNAContactError(
                "SHA256SUMS.txt must not register itself"
            )
        if relative in expected:
            raise FoldXDNAContactError(
                f"duplicate checksum path: {relative}"
            )
        expected[relative] = digest
    actual_files = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and not path.is_symlink() and path != registry
    }
    unsafe = [
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_symlink() or (not path.is_file() and not path.is_dir())
    ]
    if unsafe:
        raise FoldXDNAContactError(
            "capture contains unsafe filesystem entries: " + ", ".join(unsafe)
        )
    if actual_files != set(expected):
        raise FoldXDNAContactError(
            "capture contents differ from SHA256SUMS.txt; "
            f"extra={sorted(actual_files - set(expected))}, "
            f"missing={sorted(set(expected) - actual_files)}"
        )
    for relative, expected_hash in expected.items():
        if _sha256_file(root / relative) != expected_hash:
            raise FoldXDNAContactError(
                f"capture file failed SHA-256 verification: {relative}"
            )
    return len(expected)


def _validate_capture_context(context: dict[str, Any]) -> None:
    if context.get("capture_scope") != _CAPTURE_SCOPE:
        raise FoldXDNAContactError(
            "unrecognized DNAContact capture scope"
        )
    scientific = _required_object(context, "scientific_contract")
    expected = {
        "complex_with_dna_executed": False,
        "contacts_interpreted": False,
        "dna_energetics_estimated": False,
        "isds_v1_modified": False,
        "output_capture_only": True,
    }
    for field, value in expected.items():
        if scientific.get(field) is not value:
            raise FoldXDNAContactError(
                f"capture scientific contract has unexpected {field}"
            )
    foldx = _required_object(context, "foldx")
    _required_string(foldx, "binary_name")
    _required_sha256(foldx, "sha256")
    input_view = _required_object(context, "input_view")
    _required_string(input_view, "file_name")
    _required_sha256(input_view, "sha256")


def _validate_run_directory(
    directory: Path,
    *,
    expected_command: str,
    expected_pdb: str,
    require_repair_settings: bool = False,
) -> None:
    command_path = directory / "command.sh.txt"
    return_code_path = directory / "return_code.txt"
    stdout_path = directory / "stdout.txt"
    stderr_path = directory / "stderr.txt"
    for path in (command_path, return_code_path, stdout_path, stderr_path):
        if not path.is_file() or path.is_symlink():
            raise FoldXDNAContactError(
                f"capture run is missing required file: {path.name}"
            )
    try:
        command_tokens = shlex.split(command_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise FoldXDNAContactError(
            f"could not parse captured command in {directory.name}"
        ) from exc
    if not command_tokens:
        raise FoldXDNAContactError(
            f"captured command is empty in {directory.name}"
        )
    options = _command_options(command_tokens[1:])
    if options.get("command") != expected_command:
        raise FoldXDNAContactError(
            f"captured {directory.name} command expected {expected_command}; "
            f"received {options.get('command')!r}"
        )
    if options.get("pdb") != expected_pdb:
        raise FoldXDNAContactError(
            f"captured {directory.name} command references the wrong PDB"
        )
    if require_repair_settings:
        expected_settings = {
            "temperature": 298.0,
            "pH": 7.0,
            "ionStrength": 0.05,
            "water": "-IGNORE",
        }
        for key, expected in expected_settings.items():
            observed = options.get(key)
            if isinstance(expected, float):
                try:
                    number = float(observed) if observed is not None else math.nan
                except ValueError as exc:
                    raise FoldXDNAContactError(
                        f"RepairPDB option --{key} is not numeric"
                    ) from exc
                if not math.isclose(number, expected, rel_tol=0, abs_tol=1e-9):
                    raise FoldXDNAContactError(
                        f"RepairPDB option --{key} differs from the pinned setting"
                    )
            elif observed != expected:
                raise FoldXDNAContactError(
                    f"RepairPDB option --{key} differs from the pinned setting"
                )
    try:
        return_code = int(return_code_path.read_text(encoding="utf-8").strip())
    except (OSError, ValueError) as exc:
        raise FoldXDNAContactError(
            f"invalid return code in {directory.name}"
        ) from exc
    if return_code != 0:
        raise FoldXDNAContactError(
            f"captured FoldX command failed in {directory.name}: {return_code}"
        )
    if stderr_path.read_text(encoding="utf-8").strip():
        raise FoldXDNAContactError(
            f"captured FoldX command wrote stderr in {directory.name}"
        )
    stdout = stdout_path.read_text(encoding="utf-8", errors="replace")
    if "Your file run OK" not in stdout:
        raise FoldXDNAContactError(
            f"captured FoldX stdout lacks success marker in {directory.name}"
        )


def _command_options(tokens: list[str]) -> dict[str, str]:
    options: dict[str, str] = {}
    for token in tokens:
        if not token.startswith("--") or "=" not in token:
            raise FoldXDNAContactError(
                f"unsupported captured FoldX argument syntax: {token!r}"
            )
        key, value = token[2:].split("=", 1)
        if not key or key in options:
            raise FoldXDNAContactError(
                f"duplicate or empty captured FoldX option: {token!r}"
            )
        options[key] = value
    return options


def _unique_file(directory: Path, pattern: str) -> Path:
    candidates = sorted(directory.glob(pattern))
    if len(candidates) != 1:
        raise FoldXDNAContactError(
            f"expected exactly one {pattern} file in {directory.name}; "
            f"found {len(candidates)}"
        )
    path = candidates[0]
    if not path.is_file() or path.is_symlink():
        raise FoldXDNAContactError(f"unsafe captured output file: {path.name}")
    return path


def _map_outputs_to_view(
    outputs: tuple[ParsedFoldXDNAContactOutput, ...],
    *,
    prepared: PreparedAnalysisView,
) -> tuple[FoldXContactMappedResidue, ...]:
    assignment_by_chain = {
        item.foldx_chain_id: item for item in prepared.chain_assignments
    }
    exported_by_address = {
        (item.foldx_chain_id, item.pdb_residue_number, item.insertion_code): item
        for item in prepared.exported_residues
    }
    if len(exported_by_address) != len(prepared.exported_residues):
        raise FoldXDNAContactError(
            "prepared view has duplicate exported residue addresses"
        )
    required_ids = {
        item.exported_residue_id
        for item in prepared.required_residue_checks
        if item.exported_residue_id is not None
    }
    target_id = prepared.analysis_view.target_component_id
    mapped: list[FoldXContactMappedResidue] = []
    for output in outputs:
        for section in output.sections:
            for address in section.protein_residues:
                exported = exported_by_address.get(
                    (
                        address.chain_id,
                        address.residue_number,
                        address.insertion_code,
                    )
                )
                if exported is None:
                    raise FoldXDNAContactError(
                        f"FoldX protein token {address.token} does not map to the view"
                    )
                assignment = assignment_by_chain[address.chain_id]
                if assignment.polymer_type is not PolymerType.PROTEIN:
                    raise FoldXDNAContactError(
                        f"FoldX protein token {address.token} maps to a nonprotein"
                    )
                symbol = exported_residue_symbol(exported, assignment.polymer_type)
                if symbol != address.amino_acid:
                    raise FoldXDNAContactError(
                        f"FoldX protein token {address.token} disagrees with view "
                        f"identity {symbol}"
                    )
                mapped.append(
                    FoldXContactMappedResidue(
                        coordinate_state=output.coordinate_state,
                        section=section.section,
                        polymer_kind="protein",
                        token=address.token,
                        address_id=address.address_id,
                        chain_id=address.chain_id,
                        residue_number=address.residue_number,
                        insertion_code=address.insertion_code,
                        residue_symbol=address.amino_acid,
                        assembly_component_id=exported.assembly_component_id,
                        exported_residue_id=exported.exported_residue_id,
                        target_component=(
                            exported.assembly_component_id == target_id
                        ),
                        required_residue=(
                            exported.exported_residue_id in required_ids
                        ),
                        protein_accession=(
                            exported.protein_accession.display
                            if exported.protein_accession is not None
                            else None
                        ),
                        reference_position=exported.reference_position,
                        reference_amino_acid=exported.reference_amino_acid,
                    )
                )
            for address in section.dna_residues:
                exported = exported_by_address.get(
                    (
                        address.chain_id,
                        address.residue_number,
                        address.insertion_code,
                    )
                )
                if exported is None:
                    raise FoldXDNAContactError(
                        f"FoldX DNA token {address.token} does not map to the view"
                    )
                assignment = assignment_by_chain[address.chain_id]
                if assignment.polymer_type not in {
                    PolymerType.DNA,
                    PolymerType.DNA_RNA_HYBRID,
                }:
                    raise FoldXDNAContactError(
                        f"FoldX DNA token {address.token} maps to a non-DNA chain"
                    )
                symbol = exported_residue_symbol(exported, assignment.polymer_type)
                if symbol != address.base:
                    raise FoldXDNAContactError(
                        f"FoldX DNA token {address.token} disagrees with view "
                        f"identity {symbol}"
                    )
                mapped.append(
                    FoldXContactMappedResidue(
                        coordinate_state=output.coordinate_state,
                        section=section.section,
                        polymer_kind="dna",
                        token=address.token,
                        address_id=address.address_id,
                        chain_id=address.chain_id,
                        residue_number=address.residue_number,
                        insertion_code=address.insertion_code,
                        residue_symbol=address.base,
                        assembly_component_id=exported.assembly_component_id,
                        exported_residue_id=exported.exported_residue_id,
                        target_component=False,
                        required_residue=False,
                    )
                )
    return tuple(mapped)


def _foldx_contact_sets(
    mapped: tuple[FoldXContactMappedResidue, ...],
) -> dict[
    FoldXDNAContactCoordinateState,
    dict[FoldXDNAContactScope, set[str]],
]:
    result = {
        state: {scope: set() for scope in FoldXDNAContactScope}
        for state in FoldXDNAContactCoordinateState
    }
    for item in mapped:
        if item.section.value != "all_contacts":
            continue
        if item.polymer_kind == "dna":
            result[item.coordinate_state][FoldXDNAContactScope.DNA].add(
                item.exported_residue_id
            )
        else:
            result[item.coordinate_state][FoldXDNAContactScope.ALL_PROTEIN].add(
                item.exported_residue_id
            )
            if item.target_component:
                result[item.coordinate_state][
                    FoldXDNAContactScope.TARGET_PROTEIN
                ].add(item.exported_residue_id)
    return result


def _geometry_scopes(
    evidence: CoordinateContactEvidence,
) -> dict[FoldXDNAContactScope, set[str]]:
    return {
        FoldXDNAContactScope.ALL_PROTEIN: set(evidence.protein_residue_ids),
        FoldXDNAContactScope.TARGET_PROTEIN: set(evidence.target_residue_ids),
        FoldXDNAContactScope.DNA: set(evidence.dna_residue_ids),
    }


def _compare_sets(
    state: FoldXDNAContactCoordinateState,
    scope: FoldXDNAContactScope,
    foldx_ids: set[str],
    geometry_ids: set[str],
) -> FoldXGeometrySetComparison:
    intersection = foldx_ids & geometry_ids
    union = foldx_ids | geometry_ids
    return FoldXGeometrySetComparison(
        coordinate_state=state,
        scope=scope,
        foldx_residue_count=len(foldx_ids),
        geometry_residue_count=len(geometry_ids),
        intersection_count=len(intersection),
        foldx_only_ids=tuple(sorted(foldx_ids - geometry_ids)),
        geometry_only_ids=tuple(sorted(geometry_ids - foldx_ids)),
        foldx_support_fraction=(
            len(intersection) / len(foldx_ids) if foldx_ids else None
        ),
        geometry_coverage_fraction=(
            len(intersection) / len(geometry_ids) if geometry_ids else None
        ),
        jaccard_fraction=(len(intersection) / len(union) if union else None),
    )


def _coordinate_sensitivity(
    scope: FoldXDNAContactScope,
    prepared_ids: set[str],
    repaired_ids: set[str],
) -> FoldXContactCoordinateSensitivity:
    intersection = prepared_ids & repaired_ids
    union = prepared_ids | repaired_ids
    return FoldXContactCoordinateSensitivity(
        scope=scope,
        prepared_count=len(prepared_ids),
        repaired_count=len(repaired_ids),
        intersection_count=len(intersection),
        prepared_only_ids=tuple(sorted(prepared_ids - repaired_ids)),
        repaired_only_ids=tuple(sorted(repaired_ids - prepared_ids)),
        jaccard_fraction=(len(intersection) / len(union) if union else None),
    )


def _required_residue_evidence(
    prepared: PreparedAnalysisView,
    prepared_geometry: CoordinateContactEvidence,
    repaired_geometry: CoordinateContactEvidence,
    foldx_sets: dict[
        FoldXDNAContactCoordinateState,
        dict[FoldXDNAContactScope, set[str]],
    ],
) -> tuple[RequiredResidueContactEvidence, ...]:
    exported_by_id = {
        item.exported_residue_id: item for item in prepared.exported_residues
    }
    evidence: list[RequiredResidueContactEvidence] = []
    for check in prepared.required_residue_checks:
        if check.exported_residue_id is None:
            raise FoldXDNAContactError(
                "required-residue check lacks an exported residue ID"
            )
        exported = exported_by_id.get(check.exported_residue_id)
        if exported is None:
            raise FoldXDNAContactError(
                "required-residue check references an absent exported residue"
            )
        if (
            exported.protein_accession is None
            or exported.reference_position is None
            or exported.reference_amino_acid is None
        ):
            raise FoldXDNAContactError(
                "required residue lacks canonical protein reference identity"
            )
        prepared_geometry_direct = (
            exported.exported_residue_id in prepared_geometry.target_residue_ids
        )
        repaired_geometry_direct = (
            exported.exported_residue_id in repaired_geometry.target_residue_ids
        )
        prepared_foldx = exported.exported_residue_id in foldx_sets[
            FoldXDNAContactCoordinateState.PREPARED
        ][FoldXDNAContactScope.TARGET_PROTEIN]
        repaired_foldx = exported.exported_residue_id in foldx_sets[
            FoldXDNAContactCoordinateState.REPAIRED
        ][FoldXDNAContactScope.TARGET_PROTEIN]
        evidence.append(
            RequiredResidueContactEvidence(
                exported_residue_id=exported.exported_residue_id,
                assembly_component_id=exported.assembly_component_id,
                protein_accession=exported.protein_accession.display,
                reference_position=exported.reference_position,
                reference_amino_acid=exported.reference_amino_acid,
                chain_id=exported.foldx_chain_id,
                residue_number=exported.pdb_residue_number,
                insertion_code=exported.insertion_code,
                prepared_minimum_distance_angstrom=(
                    prepared_geometry.required_minimum_distances[
                        exported.exported_residue_id
                    ]
                ),
                repaired_minimum_distance_angstrom=(
                    repaired_geometry.required_minimum_distances[
                        exported.exported_residue_id
                    ]
                ),
                prepared_geometry_direct=prepared_geometry_direct,
                repaired_geometry_direct=repaired_geometry_direct,
                prepared_foldx_contact=prepared_foldx,
                repaired_foldx_contact=repaired_foldx,
                prepared_conclusion=contact_conclusion(
                    prepared_geometry_direct,
                    prepared_foldx,
                ),
                repaired_conclusion=contact_conclusion(
                    repaired_geometry_direct,
                    repaired_foldx,
                ),
            )
        )
    return tuple(sorted(evidence, key=lambda item: item.reference_position))


def _build_issues(
    comparisons: tuple[FoldXGeometrySetComparison, ...],
    sensitivities: tuple[FoldXContactCoordinateSensitivity, ...],
    repair_summary: Any,
    required_evidence: tuple[RequiredResidueContactEvidence, ...],
) -> tuple[FoldXDNAContactIssue, ...]:
    issues: list[FoldXDNAContactIssue] = [
        FoldXDNAContactIssue(
            severity=StructureIssueSeverity.INFO,
            code="dnacontact_residue_sets_not_pairs",
            message=(
                "FoldX DNAContact reports independent protein- and DNA-residue "
                "sets. Row positions are not interpreted as residue pairs."
            ),
        ),
        FoldXDNAContactIssue(
            severity=StructureIssueSeverity.INFO,
            code="dnacontact_nonenergetic",
            message=(
                "DNAContact membership is qualitative contact evidence and does "
                "not estimate binding energy or mutation effect."
            ),
        ),
    ]
    for comparison in comparisons:
        if comparison.foldx_only_ids:
            issues.append(
                FoldXDNAContactIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="foldx_contact_outside_four_angstrom_geometry",
                    message=(
                        f"{comparison.coordinate_state.value} "
                        f"{comparison.scope.value} contains "
                        f"{len(comparison.foldx_only_ids)} FoldX contact residue(s) "
                        "not recovered by the independent 4 A heavy-atom screen."
                    ),
                    coordinate_state=comparison.coordinate_state,
                )
            )
        elif comparison.foldx_residue_count:
            issues.append(
                FoldXDNAContactIssue(
                    severity=StructureIssueSeverity.INFO,
                    code="foldx_contacts_supported_by_geometry",
                    message=(
                        f"All {comparison.foldx_residue_count} "
                        f"{comparison.coordinate_state.value} "
                        f"{comparison.scope.value} FoldX contact residue(s) are "
                        "contained in the independent 4 A heavy-atom set."
                    ),
                    coordinate_state=comparison.coordinate_state,
                )
            )
    target_sensitivity = next(
        item
        for item in sensitivities
        if item.scope is FoldXDNAContactScope.TARGET_PROTEIN
    )
    if (
        target_sensitivity.jaccard_fraction is not None
        and target_sensitivity.jaccard_fraction < 0.8
    ):
        issues.append(
            FoldXDNAContactIssue(
                severity=StructureIssueSeverity.WARNING,
                code="target_contacts_sensitive_to_repairpdb",
                message=(
                    "Target-protein DNAContact membership changes materially "
                    "after RepairPDB; raw and repaired results must both remain "
                    "visible and the repaired result is primary only for "
                    "FoldX-consistent downstream comparisons."
                ),
            )
        )
    if repair_summary.target_rms_displacement_angstrom >= 1.0:
        issues.append(
            FoldXDNAContactIssue(
                severity=StructureIssueSeverity.WARNING,
                code="target_coordinates_changed_by_repairpdb",
                message=(
                    "RepairPDB changed matched target-protein atom coordinates "
                    f"with RMS displacement "
                    f"{repair_summary.target_rms_displacement_angstrom:.3f} A."
                ),
            )
        )
    changed_required = [
        item
        for item in required_evidence
        if (
            item.prepared_geometry_direct != item.repaired_geometry_direct
            or item.prepared_foldx_contact != item.repaired_foldx_contact
        )
    ]
    if changed_required:
        issues.append(
            FoldXDNAContactIssue(
                severity=StructureIssueSeverity.WARNING,
                code="required_residue_contact_state_changed",
                message=(
                    f"{len(changed_required)} required residue(s) change direct-"
                    "contact status after RepairPDB."
                ),
            )
        )
    elif required_evidence:
        noncontacts = sum(
            not item.prepared_geometry_direct
            and not item.repaired_geometry_direct
            and not item.prepared_foldx_contact
            and not item.repaired_foldx_contact
            for item in required_evidence
        )
        issues.append(
            FoldXDNAContactIssue(
                severity=StructureIssueSeverity.INFO,
                code="required_residues_stable_across_coordinate_states",
                message=(
                    f"All {len(required_evidence)} required residue(s) retain "
                    "their direct-contact classification across prepared and "
                    f"repaired coordinates; {noncontacts} are concordant "
                    "noncontacts."
                ),
            )
        )
    return tuple(issues)


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXDNAContactError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"JSON file must contain an object: {path}")
    return value


def _required_object(record: dict[str, Any], field: str) -> dict[str, Any]:
    value = record.get(field)
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"{field} must be an object")
    return value


def _required_string(record: dict[str, Any], field: str) -> str:
    value = record.get(field)
    if not isinstance(value, str) or not value.strip():
        raise FoldXDNAContactError(f"{field} must be a nonempty string")
    return value.strip()


def _required_sha256(record: dict[str, Any], field: str) -> str:
    value = _required_string(record, field).lower()
    if not re.fullmatch(r"[0-9a-f]{64}", value):
        raise FoldXDNAContactError(f"{field} must be a lowercase SHA-256")
    return value


def _sha256_file(path: Path) -> str:
    if not path.is_file() or path.is_symlink():
        raise FoldXDNAContactError(f"required file is missing or unsafe: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
