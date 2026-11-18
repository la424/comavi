"""Bounded, non-scoring inspection of a user-supplied FoldX executable."""

from __future__ import annotations

import hashlib
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO

from ..domain.provenance import BinaryProvenance
from .errors import FoldXInspectionError
from .models import (
    FoldXCompatibilityStatus,
    FoldXDataFileProvenance,
    FoldXIssueSeverity,
    FoldXProbeSummary,
    FoldXRotabaseStrategy,
    FoldXRuntimeInspection,
    FoldXRuntimeIssue,
)

_TESTED_VERSION = "5.1"
_PROBE_COMMANDS = (
    "RepairPDB",
    "BuildModel",
    "Stability",
    "AnalyseComplex",
    "DNAContact",
)
_ADVERTISED_COMMANDS = (*_PROBE_COMMANDS, "DNAScan", "RNAScan")
_REQUIRED_COMMANDS = frozenset(
    {"RepairPDB", "BuildModel", "Stability", "AnalyseComplex"}
)
_CAPABILITY_TOKENS = {
    "complexWithDNA": "--complexWithDNA",
    "complexWithRNA": "--complexWithRNA",
    "rotabaseLocation": "--rotabaseLocation",
    "analyseComplexChains": "--analyseComplexChains",
    "numberOfRuns": "--numberOfRuns",
    "dnaScan": "--dna-scan",
    "rnaScan": "--rna-scan",
}
_VERSION_RE = re.compile(r"FoldX\s+([0-9]+(?:\.[0-9]+)*)", re.IGNORECASE)


@dataclass(frozen=True, slots=True)
class _ProbeCapture:
    summary: FoldXProbeSummary
    stdout: str
    stderr: str


@dataclass(frozen=True, slots=True)
class FoldXInspectionBundle:
    """Runtime record plus sanitized text outputs written as separate artifacts."""

    runtime: FoldXRuntimeInspection
    probe_outputs: tuple[tuple[str, str, str], ...]


def inspect_foldx_runtime(
    binary: str | Path | None = None,
    *,
    rotabase: str | Path | None = None,
    timeout_seconds: float = 20.0,
    output_limit_bytes: int = 2_000_000,
) -> FoldXInspectionBundle:
    """Inspect FoldX identity and command surface without running a score."""

    if timeout_seconds <= 0:
        raise FoldXInspectionError("timeout_seconds must be positive")
    if output_limit_bytes <= 0:
        raise FoldXInspectionError("output_limit_bytes must be positive")
    binary_value = binary if binary is not None else os.environ.get("FOLDX_BINARY")
    binary_path = _resolve_binary(binary_value)
    binary_aliases = _path_aliases(binary_value, binary_path)
    binary_sha256 = _sha256_file(binary_path)
    binary_size = binary_path.stat().st_size

    probes: list[_ProbeCapture] = []
    with tempfile.TemporaryDirectory(prefix="comavi-foldx-inspect-") as tmp:
        working_directory = Path(tmp)
        probes.append(
            _run_probe(
                binary_path,
                "general_help",
                ("--help",),
                working_directory=working_directory,
                timeout_seconds=timeout_seconds,
                output_limit_bytes=output_limit_bytes,
            )
        )
        probes.append(
            _run_probe(
                binary_path,
                "version",
                ("--version",),
                working_directory=working_directory,
                timeout_seconds=timeout_seconds,
                output_limit_bytes=output_limit_bytes,
            )
        )
        for command in _PROBE_COMMANDS:
            probes.append(
                _run_probe(
                    binary_path,
                    f"help_{command}",
                    ("--help", f"--command={command}"),
                    working_directory=working_directory,
                    timeout_seconds=timeout_seconds,
                    output_limit_bytes=output_limit_bytes,
                )
            )

    probes = [
        _sanitize_probe(
            item,
            binary_aliases=binary_aliases,
            rotabase_path=rotabase,
        )
        for item in probes
    ]
    general = next(item for item in probes if item.summary.probe_name == "general_help")
    combined_general = f"{general.stdout}\n{general.stderr}"
    version_match = _VERSION_RE.search(combined_general)
    detected_version = version_match.group(1) if version_match else None
    available_commands = tuple(
        command
        for command in _ADVERTISED_COMMANDS
        if re.search(rf"(?m)^\s*{re.escape(command)}(?:\s|$)", combined_general)
    )
    capabilities = tuple(
        name for name, token in _CAPABILITY_TOKENS.items() if token in combined_general
    )

    issues: list[FoldXRuntimeIssue] = []
    if general.summary.timed_out:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="general_help_timed_out",
                message="FoldX --help exceeded the bounded inspection timeout",
                probe_name="general_help",
            )
        )
    elif general.summary.return_code != 0:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="general_help_failed",
                message=(
                    "FoldX --help returned nonzero status "
                    f"{general.summary.return_code}"
                ),
                probe_name="general_help",
            )
        )
    if detected_version is None:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="foldx_version_not_detected",
                message="the general help output did not contain a FoldX version",
                probe_name="general_help",
            )
        )
    elif detected_version != _TESTED_VERSION:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.WARNING,
                code="untested_foldx_version",
                message=(
                    f"detected FoldX {detected_version}; the current COMAVI v8 "
                    f"compatibility contract is tested against {_TESTED_VERSION}"
                ),
                probe_name="general_help",
            )
        )

    missing_commands = sorted(_REQUIRED_COMMANDS - set(available_commands))
    if missing_commands:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="required_foldx_commands_missing",
                message="required commands are absent from FoldX help: "
                + ", ".join(missing_commands),
                probe_name="general_help",
            )
        )
    if "DNAContact" not in available_commands:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.WARNING,
                code="dna_contact_command_missing",
                message="DNAContact is not advertised by the inspected FoldX binary",
                probe_name="general_help",
            )
        )
    if "complexWithDNA" not in capabilities:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.WARNING,
                code="complex_with_dna_option_missing",
                message="--complexWithDNA is not advertised by FoldX --help",
                probe_name="general_help",
            )
        )
    for capture in probes:
        if capture.summary.probe_name == "general_help":
            continue
        if capture.summary.timed_out:
            issues.append(
                FoldXRuntimeIssue(
                    severity=FoldXIssueSeverity.WARNING,
                    code="metadata_probe_timed_out",
                    message=(
                        f"metadata probe {capture.summary.probe_name} exceeded "
                        "the inspection timeout"
                    ),
                    probe_name=capture.summary.probe_name,
                )
            )
        elif capture.summary.return_code != 0:
            probe_text = f"{capture.stdout}\n{capture.stderr}"
            valid_version_output = (
                capture.summary.probe_name == "version"
                and _VERSION_RE.search(probe_text) is not None
            )
            issues.append(
                FoldXRuntimeIssue(
                    severity=(
                        FoldXIssueSeverity.INFO
                        if valid_version_output
                        else FoldXIssueSeverity.WARNING
                    ),
                    code=(
                        "version_probe_nonzero_exit_with_valid_output"
                        if valid_version_output
                        else "metadata_probe_nonzero_exit"
                    ),
                    message=(
                        "FoldX returned a nonzero status for --version but emitted "
                        "a parseable version string; scoring compatibility is "
                        "determined by the validated help surface and fresh "
                        "execution attestation"
                        if valid_version_output
                        else (
                            f"metadata probe {capture.summary.probe_name} returned "
                            f"status {capture.summary.return_code}"
                        )
                    ),
                    probe_name=capture.summary.probe_name,
                )
            )
        if capture.summary.stdout_truncated or capture.summary.stderr_truncated:
            issues.append(
                FoldXRuntimeIssue(
                    severity=FoldXIssueSeverity.WARNING,
                    code="metadata_probe_output_truncated",
                    message=(
                        f"metadata probe {capture.summary.probe_name} exceeded "
                        "the configured output limit"
                    ),
                    probe_name=capture.summary.probe_name,
                )
            )

    rotabase_record, rotabase_strategy, rotabase_issues = _resolve_rotabase(
        binary_path=binary_path,
        explicit=rotabase,
        detected_version=detected_version,
    )
    issues.extend(rotabase_issues)

    has_error = any(item.severity is FoldXIssueSeverity.ERROR for item in issues)
    if has_error:
        compatibility = FoldXCompatibilityStatus.INCOMPATIBLE
    elif detected_version != _TESTED_VERSION or any(
        item.severity is FoldXIssueSeverity.WARNING for item in issues
    ):
        compatibility = FoldXCompatibilityStatus.REVIEW_REQUIRED
    else:
        compatibility = FoldXCompatibilityStatus.COMPATIBLE

    reported_version = (
        f"FoldX {detected_version}" if detected_version is not None else None
    )
    binary_format, binary_architectures = _inspect_binary_header(binary_path)
    runtime = FoldXRuntimeInspection(
        binary=BinaryProvenance(
            binary_name=binary_path.name,
            sha256=binary_sha256,
            size_bytes=binary_size,
            reported_version=reported_version,
        ),
        binary_format=binary_format,
        binary_architectures=binary_architectures,
        detected_version=detected_version,
        tested_version=_TESTED_VERSION,
        compatibility_status=compatibility,
        available_commands=available_commands,
        capabilities=capabilities,
        probes=tuple(item.summary for item in probes),
        issues=tuple(issues),
        rotabase=rotabase_record,
        rotabase_strategy=rotabase_strategy,
        host_system=platform.system() or "unknown",
        host_release=platform.release() or "unknown",
        host_machine=platform.machine() or "unknown",
        python_version=platform.python_version() or sys.version.split()[0],
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    return FoldXInspectionBundle(
        runtime=runtime,
        probe_outputs=tuple(
            (item.summary.probe_name, item.stdout, item.stderr) for item in probes
        ),
    )


def _resolve_binary(binary: str | Path | None) -> Path:
    value = binary if binary is not None else os.environ.get("FOLDX_BINARY")
    if value is None or not str(value).strip():
        raise FoldXInspectionError(
            "FoldX binary is required via --binary or FOLDX_BINARY"
        )
    path = Path(value).expanduser()
    try:
        resolved = path.resolve(strict=True)
    except OSError as exc:
        raise FoldXInspectionError(f"FoldX binary does not exist: {path}") from exc
    if not resolved.is_file():
        raise FoldXInspectionError(f"FoldX binary is not a regular file: {path}")
    if not os.access(resolved, os.X_OK):
        raise FoldXInspectionError(f"FoldX binary is not executable: {path}")
    if resolved.stat().st_size <= 0:
        raise FoldXInspectionError(f"FoldX binary is empty: {path}")
    return resolved


def _run_probe(
    binary_path: Path,
    probe_name: str,
    arguments: tuple[str, ...],
    *,
    working_directory: Path,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> _ProbeCapture:
    environment = os.environ.copy()
    environment["LC_ALL"] = "C"
    environment["LANG"] = "C"
    started = time.monotonic()
    return_code: int | None = None
    timed_out = False
    with (
        tempfile.TemporaryFile() as stdout_handle,
        tempfile.TemporaryFile() as stderr_handle,
    ):
        try:
            completed = subprocess.run(
                [str(binary_path), *arguments],
                cwd=working_directory,
                env=environment,
                stdout=stdout_handle,
                stderr=stderr_handle,
                check=False,
                timeout=timeout_seconds,
            )
            return_code = completed.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
        except OSError as exc:
            raise FoldXInspectionError(
                f"could not execute FoldX metadata probe {probe_name}: {exc}"
            ) from exc
        duration = time.monotonic() - started
        stdout_raw, stdout_bytes = _read_bounded_file(
            stdout_handle,
            output_limit_bytes,
        )
        stderr_raw, stderr_bytes = _read_bounded_file(
            stderr_handle,
            output_limit_bytes,
        )

    stdout, stdout_truncated = _decode_bounded(
        stdout_raw,
        observed_bytes=stdout_bytes,
        limit=output_limit_bytes,
    )
    stderr, stderr_truncated = _decode_bounded(
        stderr_raw,
        observed_bytes=stderr_bytes,
        limit=output_limit_bytes,
    )
    summary = FoldXProbeSummary(
        probe_name=probe_name,
        arguments=arguments,
        return_code=return_code,
        timed_out=timed_out,
        duration_seconds=duration,
        stdout_bytes=stdout_bytes,
        stderr_bytes=stderr_bytes,
        stdout_truncated=stdout_truncated,
        stderr_truncated=stderr_truncated,
    )
    return _ProbeCapture(summary=summary, stdout=stdout, stderr=stderr)


def _sanitize_probe(
    capture: _ProbeCapture,
    *,
    binary_aliases: tuple[str, ...],
    rotabase_path: str | Path | None,
) -> _ProbeCapture:
    replacements = {item: "<FOLDX_BINARY>" for item in binary_aliases}
    if rotabase_path is not None:
        replacements[str(Path(rotabase_path).expanduser())] = "<ROTABASE>"
    stdout = capture.stdout
    stderr = capture.stderr
    for original, replacement in replacements.items():
        stdout = stdout.replace(original, replacement)
        stderr = stderr.replace(original, replacement)
    return _ProbeCapture(summary=capture.summary, stdout=stdout, stderr=stderr)


def _read_bounded_file(handle: BinaryIO, limit: int) -> tuple[bytes, int]:
    handle.flush()
    handle.seek(0, os.SEEK_END)
    observed_bytes = int(handle.tell())
    handle.seek(0)
    return handle.read(limit), observed_bytes


def _decode_bounded(
    value: bytes,
    *,
    observed_bytes: int,
    limit: int,
) -> tuple[str, bool]:
    truncated = observed_bytes > limit
    text = value.decode("utf-8", errors="replace").replace("\r\n", "\n")
    if truncated:
        text += "\n[COMAVI: output truncated]\n"
    return text, truncated


def _path_aliases(value: str | Path | None, resolved: Path) -> tuple[str, ...]:
    aliases = {str(resolved)}
    if value is not None and str(value).strip():
        supplied = Path(value).expanduser()
        aliases.add(str(supplied))
        try:
            aliases.add(str(supplied.absolute()))
        except OSError:
            pass
    return tuple(sorted(aliases, key=len, reverse=True))


def _inspect_binary_header(path: Path) -> tuple[str, tuple[str, ...]]:
    try:
        header = path.read_bytes()[:64]
    except OSError as exc:
        raise FoldXInspectionError(
            f"could not inspect FoldX executable header: {path.name}"
        ) from exc
    if header.startswith(b"#!"):
        return "script", ()
    if header.startswith(b"\x7fELF"):
        byte_order = "little" if header[5:6] == b"\x01" else "big"
        machine = int.from_bytes(header[18:20], byte_order, signed=False)
        architecture = {0x3E: "x86_64", 0xB7: "aarch64"}.get(
            machine,
            f"elf_machine_{machine}",
        )
        return "ELF", (architecture,)
    magic = header[:4]
    mach_o = {
        b"\xfe\xed\xfa\xce": ("big", "Mach-O 32-bit"),
        b"\xce\xfa\xed\xfe": ("little", "Mach-O 32-bit"),
        b"\xfe\xed\xfa\xcf": ("big", "Mach-O 64-bit"),
        b"\xcf\xfa\xed\xfe": ("little", "Mach-O 64-bit"),
    }
    if magic in mach_o:
        byte_order, format_name = mach_o[magic]
        cpu_type = int.from_bytes(header[4:8], byte_order, signed=False)
        architecture = {
            0x01000007: "x86_64",
            0x0100000C: "arm64",
        }.get(cpu_type, f"mach_cpu_{cpu_type}")
        return format_name, (architecture,)
    if magic in {b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca"}:
        return "Mach-O universal", ()
    if header.startswith(b"MZ"):
        return "PE", ()
    return "unknown", ()


def _resolve_rotabase(
    *,
    binary_path: Path,
    explicit: str | Path | None,
    detected_version: str | None,
) -> tuple[
    FoldXDataFileProvenance | None,
    FoldXRotabaseStrategy,
    list[FoldXRuntimeIssue],
]:
    """Resolve an external rotabase or declare FoldX 5 auto-generation.

    FoldX 5 documentation states that ``rotabase.txt`` is generated
    automatically.  COMAVI therefore does not require a pre-existing file for a
    v5 metadata preflight.  A future scoring smoke test must run in an isolated
    directory and hash any generated file before scientific use.
    """

    issues: list[FoldXRuntimeIssue] = []
    explicit_value = explicit
    method = "explicit_argument"
    if explicit_value is None:
        environment_value = os.environ.get("FOLDX_ROTABASE")
        if environment_value:
            explicit_value = environment_value
            method = "FOLDX_ROTABASE"
    if explicit_value is not None:
        path = Path(explicit_value).expanduser()
        try:
            resolved = path.resolve(strict=True)
        except OSError:
            issues.append(
                FoldXRuntimeIssue(
                    severity=FoldXIssueSeverity.ERROR,
                    code="rotabase_not_found",
                    message="the explicitly configured rotabase file does not exist",
                )
            )
            return None, FoldXRotabaseStrategy.UNRESOLVED, issues
        record = _rotabase_record(resolved, method=method, issues=issues)
        strategy = (
            FoldXRotabaseStrategy.EXTERNAL_VERIFIED
            if record is not None
            else FoldXRotabaseStrategy.UNRESOLVED
        )
        return record, strategy, issues

    candidates: dict[Path, str] = {}
    for candidate, candidate_method in (
        (binary_path.parent / "rotabase.txt", "beside_binary"),
        (Path.cwd() / "rotabase.txt", "current_working_directory"),
    ):
        try:
            resolved = candidate.resolve(strict=True)
        except OSError:
            continue
        candidates[resolved] = candidate_method
    if len(candidates) > 1:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="multiple_rotabase_candidates",
                message=(
                    "more than one rotabase.txt candidate was found; specify "
                    "--rotabase explicitly so the data-file identity is unambiguous"
                ),
            )
        )
        return None, FoldXRotabaseStrategy.UNRESOLVED, issues
    if len(candidates) == 1:
        path, candidate_method = next(iter(candidates.items()))
        record = _rotabase_record(path, method=candidate_method, issues=issues)
        strategy = (
            FoldXRotabaseStrategy.EXTERNAL_VERIFIED
            if record is not None
            else FoldXRotabaseStrategy.UNRESOLVED
        )
        return record, strategy, issues

    major_version = _major_version(detected_version)
    if major_version is not None and major_version >= 5:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.INFO,
                code="foldx5_rotabase_auto_generation_expected",
                message=(
                    "no external rotabase.txt was resolved; FoldX 5 documents "
                    "automatic generation. A controlled scoring smoke test must "
                    "hash the generated file before scientific execution."
                ),
            )
        )
        return None, FoldXRotabaseStrategy.FOLDX5_AUTO_GENERATED, issues

    issues.append(
        FoldXRuntimeIssue(
            severity=FoldXIssueSeverity.WARNING,
            code="rotabase_strategy_unresolved",
            message=(
                "no rotabase.txt was resolved and automatic generation cannot be "
                "established for the detected FoldX version"
            ),
        )
    )
    return None, FoldXRotabaseStrategy.UNRESOLVED, issues


def _major_version(version: str | None) -> int | None:
    if version is None:
        return None
    match = re.match(r"^(\d+)", version)
    return int(match.group(1)) if match else None


def _rotabase_record(
    path: Path,
    *,
    method: str,
    issues: list[FoldXRuntimeIssue],
) -> FoldXDataFileProvenance | None:
    if not path.is_file():
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="rotabase_not_regular_file",
                message="the selected rotabase path is not a regular file",
            )
        )
        return None
    size = path.stat().st_size
    if size <= 0:
        issues.append(
            FoldXRuntimeIssue(
                severity=FoldXIssueSeverity.ERROR,
                code="rotabase_empty",
                message="the selected rotabase file is empty",
            )
        )
        return None
    return FoldXDataFileProvenance(
        file_name=path.name,
        sha256=_sha256_file(path),
        size_bytes=size,
        discovery_method=method,
    )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise FoldXInspectionError(f"could not hash FoldX asset: {path.name}") from exc
    return digest.hexdigest()
