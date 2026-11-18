"""Verification of captured FoldX protein-DNA AnalyseComplex runs.

The capture contains wild-type prepared and repaired coordinates evaluated by
both ``complexWithDNA=true`` and an explicit reviewed protein/DNA chain split.
The verification establishes the output contract and coordinate sensitivity;
it does not estimate a mutation effect or validate the DNA energetic axis.
"""

from __future__ import annotations

import hashlib
import json
import re
import shlex
import tempfile
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

from ..domain import PolymerType
from ..domain.common import stable_identifier
from ..structures import analysis_view_manifest_sha256, load_prepared_analysis_view
from ..structures.models import StructureIssueSeverity
from ..version import (
    ENGINE_VERSION,
    FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION,
    SCHEMA_VERSION,
)
from .errors import FoldXDNAContactError
from .foldx_complex_models import (
    FoldXComplexCaptureBundle,
    FoldXComplexCaptureResult,
    FoldXComplexCoordinateSensitivity,
    FoldXComplexCoordinateState,
    FoldXComplexEnergyTerm,
    FoldXComplexGroupingComparison,
    FoldXComplexGroupingMode,
    FoldXComplexIssue,
    FoldXComplexVerificationOutcome,
    FoldXComplexVerificationStatus,
    FoldXProteinDNAComplexRun,
)
from .foldx_complex_output import write_foldx_complex_verification
from .foldx_complex_parser import parse_foldx_protein_dna_complex_run
from .foldx_complex_semantics import (
    compare_grouping_modes,
    coordinate_sensitivity,
    derive_issues,
)

_CAPTURE_SCOPE = "comavi_6ltj_complexwithdna_output_capture_v1"
_SHA_LINE = re.compile(r"^([0-9a-fA-F]{64})\s+\*?(.+?)\s*$")
_EXPECTED_DIRECTORIES = (
    "raw_complexwithdna",
    "raw_explicit_groups",
    "repair",
    "repaired_complexwithdna",
    "repaired_explicit_groups",
)


def verify_foldx_complex_capture(
    capture: str | Path,
    *,
    prepared_view_directory: str | Path,
    output_directory: str | Path,
    overwrite: bool = False,
) -> FoldXComplexVerificationOutcome:
    """Verify a wild-type protein-DNA AnalyseComplex capture."""

    source = Path(capture).expanduser().resolve()
    if not source.exists() or source.is_symlink():
        raise FoldXDNAContactError(
            f"protein-DNA AnalyseComplex capture is missing or unsafe: {source}"
        )
    with tempfile.TemporaryDirectory(prefix="comavi-complexwithdna-") as tmp:
        root = _materialize_capture(source, Path(tmp))
        bundle = _analyze_capture_root(
            root,
            prepared_view_directory=prepared_view_directory,
        )
        output = write_foldx_complex_verification(
            bundle,
            output_directory,
            overwrite=overwrite,
        )
    return FoldXComplexVerificationOutcome(
        output_directory=str(output),
        summary=bundle.result.summary(),
    )


def _materialize_capture(source: Path, temporary: Path) -> Path:
    if source.is_dir():
        return _locate_capture_root(source)
    if source.suffix.lower() != ".zip":
        raise FoldXDNAContactError(
            "protein-DNA AnalyseComplex capture must be a directory or .zip archive"
        )
    extraction = temporary / "extracted"
    extraction.mkdir()
    try:
        with zipfile.ZipFile(source) as archive:
            _validate_zip_members(archive)
            archive.extractall(extraction)
    except (OSError, zipfile.BadZipFile) as exc:
        raise FoldXDNAContactError(
            f"could not read protein-DNA capture archive: {source.name}"
        ) from exc
    return _locate_capture_root(extraction)


def _validate_zip_members(archive: zipfile.ZipFile) -> None:
    for item in archive.infolist():
        path = PurePosixPath(item.filename)
        if path.is_absolute() or ".." in path.parts:
            raise FoldXDNAContactError(
                f"unsafe path in protein-DNA capture archive: {item.filename}"
            )
        mode = (item.external_attr >> 16) & 0o170000
        if mode == 0o120000:
            raise FoldXDNAContactError(
                "symbolic links are not allowed in protein-DNA captures: "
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
            "protein-DNA capture must contain exactly one context root"
        )
    return valid[0]


def _analyze_capture_root(
    root: Path,
    *,
    prepared_view_directory: str | Path,
) -> FoldXComplexCaptureBundle:
    _verify_checksum_registry(root)
    context = _read_json(root / "CAPTURE_CONTEXT.json")
    _validate_capture_context(context)
    foldx = _required_object(context, "foldx")
    foldx_binary_name = _required_string(foldx, "binary_name")

    artifacts = load_prepared_analysis_view(prepared_view_directory)
    prepared = artifacts.prepared_view
    if prepared.has_errors or artifacts.pdb_text is None:
        raise FoldXDNAContactError(
            "protein-DNA capture verification requires an unblocked prepared view"
        )
    view = prepared.analysis_view
    if view.target_component_id is None:
        raise FoldXDNAContactError("protein-DNA analysis view has no target component")

    assignment_by_component = {
        item.assembly_component_id: item for item in prepared.chain_assignments
    }
    try:
        target_assignment = assignment_by_component[view.target_component_id]
    except KeyError as exc:
        raise FoldXDNAContactError(
            "analysis-view target has no FoldX chain assignment"
        ) from exc
    if target_assignment.polymer_type is not PolymerType.PROTEIN:
        raise FoldXDNAContactError("analysis-view target is not a protein")

    protein_group = "".join(
        item.foldx_chain_id
        for item in sorted(prepared.chain_assignments, key=lambda item: item.chain_order)
        if item.polymer_type is PolymerType.PROTEIN
    )
    dna_group = "".join(
        item.foldx_chain_id
        for item in sorted(prepared.chain_assignments, key=lambda item: item.chain_order)
        if item.polymer_type in {PolymerType.DNA, PolymerType.DNA_RNA_HYBRID}
    )
    if not protein_group or not dna_group:
        raise FoldXDNAContactError(
            "protein-DNA verification requires explicit protein and DNA chains"
        )

    context_view = _required_object(context, "input_view")
    if _required_string(context_view, "file_name") != "prepared_view.pdb":
        raise FoldXDNAContactError("capture input file must be prepared_view.pdb")
    if _required_string(context_view, "protein_chain_group") != protein_group:
        raise FoldXDNAContactError(
            "capture protein chain group disagrees with the reviewed analysis view"
        )
    if _required_string(context_view, "dna_chain_group") != dna_group:
        raise FoldXDNAContactError(
            "capture DNA chain group disagrees with the reviewed analysis view"
        )
    context_pdb_sha = _required_sha256(context_view, "sha256")
    if prepared.pdb_sha256 != context_pdb_sha:
        raise FoldXDNAContactError(
            "capture input-view hash disagrees with the reviewed analysis view"
        )

    directories = {
        (
            FoldXComplexCoordinateState.PREPARED,
            FoldXComplexGroupingMode.AUTOMATIC_DNA,
        ): root / "raw_complexwithdna",
        (
            FoldXComplexCoordinateState.PREPARED,
            FoldXComplexGroupingMode.EXPLICIT,
        ): root / "raw_explicit_groups",
        (
            FoldXComplexCoordinateState.REPAIRED,
            FoldXComplexGroupingMode.AUTOMATIC_DNA,
        ): root / "repaired_complexwithdna",
        (
            FoldXComplexCoordinateState.REPAIRED,
            FoldXComplexGroupingMode.EXPLICIT,
        ): root / "repaired_explicit_groups",
    }
    repair = root / "repair"
    _validate_repair_directory(
        repair,
        context_pdb_sha,
        expected_binary_name=foldx_binary_name,
    )
    repaired_sha = _sha256_file(repair / "prepared_view_Repair.pdb")

    runs: list[FoldXProteinDNAComplexRun] = []
    for (state, mode), directory in directories.items():
        source_name = (
            "prepared_view.pdb"
            if state is FoldXComplexCoordinateState.PREPARED
            else "repaired_view.pdb"
        )
        expected_sha = (
            context_pdb_sha
            if state is FoldXComplexCoordinateState.PREPARED
            else repaired_sha
        )
        _validate_run_directory(
            directory,
            state=state,
            mode=mode,
            source_pdb_name=source_name,
            expected_pdb_sha256=expected_sha,
            protein_group=protein_group,
            dna_group=dna_group,
            expected_binary_name=foldx_binary_name,
        )
        runs.append(
            parse_foldx_protein_dna_complex_run(
                directory,
                coordinate_state=state,
                grouping_mode=mode,
                source_pdb_name=source_name,
                protein_chain_group=protein_group,
                dna_chain_group=dna_group,
            )
        )
    runs.sort(key=lambda item: (item.coordinate_state.value, item.grouping_mode.value))

    comparisons = tuple(
        compare_grouping_modes(runs, state)
        for state in FoldXComplexCoordinateState
    )
    sensitivity = coordinate_sensitivity(
        runs,
        target_chain=target_assignment.foldx_chain_id,
    )
    issues = derive_issues(
        comparisons,
        sensitivity,
        protein_chain_group=protein_group,
        target_chain=target_assignment.foldx_chain_id,
    )
    status = (
        FoldXComplexVerificationStatus.FAILED
        if any(item.severity is StructureIssueSeverity.ERROR for item in issues)
        else (
            FoldXComplexVerificationStatus.REVIEW_REQUIRED
            if any(item.severity is StructureIssueSeverity.WARNING for item in issues)
            else FoldXComplexVerificationStatus.COMPLETE
        )
    )

    capture_id = stable_identifier(
        "fxpdnacap",
        _sha256_file(root / "CAPTURE_CONTEXT.json"),
        _required_sha256(foldx, "sha256"),
        context_pdb_sha,
        repaired_sha,
    )
    result = FoldXComplexCaptureResult(
        capture_id=capture_id,
        analysis_view_manifest_sha256=analysis_view_manifest_sha256(
            prepared_view_directory
        ),
        view_id=view.view_id,
        target_component_id=view.target_component_id,
        target_foldx_chain_id=target_assignment.foldx_chain_id,
        foldx_binary_name=_required_string(foldx, "binary_name"),
        foldx_binary_sha256=_required_sha256(foldx, "sha256"),
        protein_chain_group=protein_group,
        dna_chain_group=dna_group,
        runs=tuple(runs),
        grouping_comparisons=comparisons,
        coordinate_sensitivity=sensitivity,
        issues=issues,
        status=status,
        specification=FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION,
        engine_version=ENGINE_VERSION,
        schema_version=SCHEMA_VERSION,
    )
    retained = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.name == "SHA256SUMS.txt":
            continue
        if path.name == "CAPTURE_CONTEXT.json" or path.suffix == ".fxout" or path.name in {
            "command.sh.txt",
            "return_code.txt",
            "run_label.txt",
            "stdout.txt",
            "stderr.txt",
        }:
            retained.append((path.relative_to(root).as_posix(), path.read_bytes()))
    retained.extend(
        (
            (
                "coordinates/prepared_view.pdb",
                (root / "raw_complexwithdna" / "prepared_view.pdb").read_bytes(),
            ),
            (
                "coordinates/repaired_view.pdb",
                (root / "repair" / "prepared_view_Repair.pdb").read_bytes(),
            ),
        )
    )
    return FoldXComplexCaptureBundle(
        result=result,
        capture_context=context,
        retained_files=tuple(retained),
    )


def _validate_repair_directory(
    directory: Path,
    prepared_sha: str,
    *,
    expected_binary_name: str,
) -> None:
    _validate_return_code(directory)
    _validate_command(
        directory,
        expected_command="RepairPDB",
        expected_pdb="prepared_view.pdb",
        expected_binary_name=expected_binary_name,
    )
    source = directory / "prepared_view.pdb"
    repaired = directory / "prepared_view_Repair.pdb"
    if _sha256_file(source) != prepared_sha:
        raise FoldXDNAContactError("RepairPDB input hash disagrees with capture context")
    if not repaired.is_file() or repaired.is_symlink():
        raise FoldXDNAContactError("capture is missing the unique repaired PDB")


def _validate_run_directory(
    directory: Path,
    *,
    state: FoldXComplexCoordinateState,
    mode: FoldXComplexGroupingMode,
    source_pdb_name: str,
    expected_pdb_sha256: str,
    protein_group: str,
    dna_group: str,
    expected_binary_name: str,
) -> None:
    _validate_return_code(directory)
    options = _validate_command(
        directory,
        expected_command="AnalyseComplex",
        expected_pdb=source_pdb_name,
        expected_binary_name=expected_binary_name,
    )
    if mode is FoldXComplexGroupingMode.AUTOMATIC_DNA:
        if options.get("complexWithDNA", "").lower() != "true":
            raise FoldXDNAContactError(
                f"{state.value} automatic run did not enable complexWithDNA=true"
            )
        if "analyseComplexChains" in options:
            raise FoldXDNAContactError(
                "automatic complexWithDNA control must not supply explicit chain groups"
            )
    else:
        expected = f"{protein_group},{dna_group}"
        if options.get("analyseComplexChains") != expected:
            raise FoldXDNAContactError(
                "explicit AnalyseComplex grouping disagrees with reviewed chains; "
                f"expected={expected!r}, observed={options.get('analyseComplexChains')!r}"
            )
        if "complexWithDNA" in options:
            raise FoldXDNAContactError(
                "explicit grouping control must not also enable complexWithDNA"
            )
    source = directory / source_pdb_name
    if not source.is_file() or source.is_symlink():
        raise FoldXDNAContactError(f"capture is missing {directory.name}/{source_pdb_name}")
    if _sha256_file(source) != expected_pdb_sha256:
        raise FoldXDNAContactError(
            f"{directory.name} coordinate hash disagrees with the expected state"
        )


def _validate_command(
    directory: Path,
    *,
    expected_command: str,
    expected_pdb: str,
    expected_binary_name: str,
) -> dict[str, str]:
    path = directory / "command.sh.txt"
    if not path.is_file() or path.is_symlink():
        raise FoldXDNAContactError(f"capture is missing {directory.name}/command.sh.txt")
    try:
        tokens = shlex.split(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise FoldXDNAContactError(f"could not parse captured command: {path}") from exc
    if not tokens or Path(tokens[0]).name != expected_binary_name:
        raise FoldXDNAContactError(
            f"captured command in {directory.name} references the wrong "
            "FoldX executable name"
        )
    options: dict[str, str] = {}
    for token in tokens[1:]:
        if not token.startswith("--") or "=" not in token:
            continue
        key, value = token[2:].split("=", 1)
        if key in options:
            raise FoldXDNAContactError(
                f"captured command in {directory.name} repeats option {key}"
            )
        options[key] = value
    if options.get("command") != expected_command:
        raise FoldXDNAContactError(
            f"captured command in {directory.name} is not {expected_command}"
        )
    if options.get("pdb") != expected_pdb:
        raise FoldXDNAContactError(
            f"captured command in {directory.name} references the wrong PDB"
        )
    expected_physics = {
        "temperature": "298",
        "pH": "7",
        "ionStrength": "0.05",
        "water": "-IGNORE",
    }
    for key, expected in expected_physics.items():
        if options.get(key) != expected:
            raise FoldXDNAContactError(
                f"captured command in {directory.name} has unexpected {key}"
            )
    return options


def _validate_return_code(directory: Path) -> None:
    path = directory / "return_code.txt"
    if not path.is_file() or path.is_symlink():
        raise FoldXDNAContactError(f"capture is missing {directory.name}/return_code.txt")
    try:
        code = int(path.read_text(encoding="utf-8").strip())
    except (OSError, ValueError) as exc:
        raise FoldXDNAContactError(f"invalid return code in {path}") from exc
    if code != 0:
        raise FoldXDNAContactError(
            f"FoldX command failed in {directory.name} with return code {code}"
        )


def _verify_checksum_registry(root: Path) -> None:
    registry = root / "SHA256SUMS.txt"
    lines = registry.read_text(encoding="utf-8").splitlines()
    registered: set[str] = set()
    for line in lines:
        if not line.strip():
            continue
        match = _SHA_LINE.match(line)
        if match is None:
            raise FoldXDNAContactError("capture checksum registry is malformed")
        expected, raw_relative = match.groups()
        relative = raw_relative[2:] if raw_relative.startswith("./") else raw_relative
        path = PurePosixPath(relative)
        if path.is_absolute() or ".." in path.parts:
            raise FoldXDNAContactError("capture checksum registry contains an unsafe path")
        if relative == "SHA256SUMS.txt" or relative in registered:
            raise FoldXDNAContactError(
                "capture checksum registry is self-referential or duplicated"
            )
        candidate = root / Path(*path.parts)
        if not candidate.is_file() or candidate.is_symlink():
            raise FoldXDNAContactError(f"registered capture file is missing: {relative}")
        if _sha256_file(candidate) != expected.lower():
            raise FoldXDNAContactError(f"capture checksum mismatch: {relative}")
        registered.add(relative)
    actual = {
        path.relative_to(root).as_posix()
        for path in root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS.txt"
    }
    if registered != actual:
        missing = sorted(actual - registered)
        extra = sorted(registered - actual)
        raise FoldXDNAContactError(
            f"capture checksum coverage is incomplete; unregistered={missing}, missing={extra}"
        )


def _validate_capture_context(context: dict[str, Any]) -> None:
    if context.get("capture_scope") != _CAPTURE_SCOPE:
        raise FoldXDNAContactError("unrecognized protein-DNA capture scope")
    contract = _required_object(context, "scientific_contract")
    expected = {
        "complex_with_dna_executed": True,
        "dna_axis_validated": False,
        "energies_interpreted": False,
        "explicit_group_control_executed": True,
        "isds_v1_modified": False,
        "mutation_effect_estimated": False,
        "output_capture_only": True,
    }
    for key, value in expected.items():
        if contract.get(key) is not value:
            raise FoldXDNAContactError(
                f"capture scientific contract has unexpected {key}"
            )


def _read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise FoldXDNAContactError(f"could not read JSON: {path}") from exc
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"JSON object expected: {path}")
    return value


def _required_object(parent: dict[str, Any], field: str) -> dict[str, Any]:
    value = parent.get(field)
    if not isinstance(value, dict):
        raise FoldXDNAContactError(f"capture context has no {field!r} object")
    return value


def _required_string(parent: dict[str, Any], field: str) -> str:
    value = parent.get(field)
    if not isinstance(value, str) or not value.strip():
        raise FoldXDNAContactError(f"capture context has invalid {field!r}")
    return value.strip()


def _required_sha256(parent: dict[str, Any], field: str) -> str:
    value = _required_string(parent, field).lower()
    if not re.fullmatch(r"[0-9a-f]{64}", value):
        raise FoldXDNAContactError(f"capture context has invalid {field!r} SHA-256")
    return value


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()
