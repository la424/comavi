"""Atomic, hashed output bundles for FoldX runtime inspection."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

from ..version import ENGINE_VERSION, SCHEMA_VERSION
from .errors import FoldXOutputExistsError
from .inspection import FoldXInspectionBundle

_SCOPE = "foldx_runtime_inspection_v1"
_MANIFEST = "foldx_runtime_manifest.json"
_SAFE_PROBE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def write_foldx_inspection(
    bundle: FoldXInspectionBundle,
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write a sanitized FoldX runtime-inspection bundle atomically."""

    target = Path(output_directory)
    if target.exists():
        if not overwrite:
            raise FoldXOutputExistsError(
                f"output directory already exists: {target}; use --force to replace"
            )
        _validate_existing_for_overwrite(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        _write_json(staging / "foldx_runtime.json", bundle.runtime.to_record())
        _write_json(staging / "foldx_runtime_summary.json", bundle.runtime.summary())
        _write_json(
            staging / "foldx_capabilities.json",
            {
                "available_commands": list(bundle.runtime.available_commands),
                "capabilities": list(bundle.runtime.capabilities),
                "base_commands_ready": bundle.runtime.base_commands_ready,
                "dna_capable": bundle.runtime.dna_capable,
                "execution_ready": bundle.runtime.execution_ready,
                "dna_execution_ready": bundle.runtime.dna_execution_ready,
            },
        )
        _write_issues(staging, bundle)
        for probe_name, stdout, stderr in bundle.probe_outputs:
            if not _SAFE_PROBE_RE.fullmatch(probe_name):
                raise FoldXOutputExistsError(
                    f"unsafe FoldX probe name cannot be written: {probe_name!r}"
                )
            (staging / f"probe_{probe_name}.stdout.txt").write_text(
                stdout,
                encoding="utf-8",
            )
            (staging / f"probe_{probe_name}.stderr.txt").write_text(
                stderr,
                encoding="utf-8",
            )
        hashes = _hash_outputs(staging)
        _write_json(
            staging / _MANIFEST,
            {
                "engine_version": ENGINE_VERSION,
                "schema_version": SCHEMA_VERSION,
                "inspection_scope": _SCOPE,
                "summary": bundle.runtime.summary(),
                "privacy": {
                    "absolute_binary_path_retained": False,
                    "absolute_rotabase_path_retained": False,
                    "binary_copied": False,
                    "rotabase_copied": False,
                },
                "limitations": [
                    "Command and option discovery confirms an advertised command "
                    "surface, not numerical correctness.",
                    "DNA capability remains beta until validated against dedicated "
                    "protein-DNA controls.",
                    "The FoldX executable and rotabase are hashed but never copied "
                    "into this bundle.",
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


def _write_issues(staging: Path, bundle: FoldXInspectionBundle) -> None:
    records = [item.to_record() for item in bundle.runtime.issues]
    with (staging / "foldx_issues.jsonl").open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
    fields = ["severity", "code", "message", "probe_name"]
    with (staging / "foldx_issues.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow({field: record.get(field) or "" for field in fields})


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _hash_outputs(root: Path) -> dict[str, str]:
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted(root.iterdir())
        if path.is_file()
    }


def _validate_existing_for_overwrite(target: Path) -> None:
    if not target.is_dir() or target.is_symlink():
        raise FoldXOutputExistsError(
            "--force only replaces a regular COMAVI FoldX-inspection directory"
        )
    manifest_path = target / _MANIFEST
    if not manifest_path.is_file() or manifest_path.is_symlink():
        raise FoldXOutputExistsError(
            f"existing directory lacks a safe {_MANIFEST}"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise FoldXOutputExistsError(
            "existing FoldX runtime manifest is unreadable"
        ) from exc
    if manifest.get("inspection_scope") != _SCOPE:
        raise FoldXOutputExistsError(
            "existing directory is not a recognized FoldX inspection bundle"
        )
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict):
        raise FoldXOutputExistsError(
            "existing FoldX inspection bundle has no output hash registry"
        )
    expected = set(hashes) | {_MANIFEST}
    entries = list(target.iterdir())
    unsafe = sorted(
        path.name for path in entries if path.is_symlink() or not path.is_file()
    )
    if unsafe:
        raise FoldXOutputExistsError(
            "refusing --force because the existing FoldX bundle contains "
            "non-file or symbolic-link entries: " + ", ".join(unsafe)
        )
    actual = {path.name for path in entries}
    if actual != expected:
        raise FoldXOutputExistsError(
            "refusing --force because FoldX bundle contents differ from its "
            f"manifest; extra={sorted(actual - expected)}, "
            f"missing={sorted(expected - actual)}"
        )
    for path in entries:
        if path.name == _MANIFEST:
            continue
        expected_hash = hashes.get(path.name)
        if not isinstance(expected_hash, str):
            raise FoldXOutputExistsError(
                f"existing FoldX bundle has no hash for {path.name}"
            )
        observed = hashlib.sha256(path.read_bytes()).hexdigest()
        if observed != expected_hash:
            raise FoldXOutputExistsError(
                f"existing FoldX bundle file failed hash verification: {path.name}"
            )
