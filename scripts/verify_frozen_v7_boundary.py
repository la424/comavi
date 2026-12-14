#!/usr/bin/env python3
"""Fail when protected v7 benchmark assets differ from the frozen release.

This guard is intentionally path based. It allows documentation and verification
improvements outside the scientific baseline while preventing active v8 work
from changing the implementation, inputs, and canonical outputs used by the
published benchmark.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

OVERRIDE_ENVIRONMENT_VARIABLE = "COMAVI_ALLOW_FROZEN_V7_CHANGE"
OVERRIDE_ACKNOWLEDGEMENT = "I_ACKNOWLEDGE_BENCHMARK_CHANGE"
DEFAULT_MANIFEST = Path("docs/v8/frozen_v7_paths.json")


class GuardError(RuntimeError):
    """Raised when the boundary cannot be verified."""


def _run_git(repo: Path, *arguments: str) -> str:
    process = subprocess.run(
        ["git", "-C", str(repo), *arguments],
        check=False,
        capture_output=True,
        text=True,
    )
    if process.returncode != 0:
        detail = process.stderr.strip() or process.stdout.strip()
        raise GuardError(f"git {' '.join(arguments)} failed: {detail}")
    return process.stdout.strip()


def _load_manifest(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise GuardError(f"manifest not found: {path}") from exc
    except json.JSONDecodeError as exc:
        raise GuardError(f"invalid JSON in manifest {path}: {exc}") from exc

    baseline_ref = data.get("baseline_ref")
    protected_paths = data.get("protected_paths")
    if not isinstance(baseline_ref, str) or not baseline_ref.strip():
        raise GuardError("manifest baseline_ref must be a non-empty string")
    if not isinstance(protected_paths, list) or not protected_paths:
        raise GuardError("manifest protected_paths must be a non-empty list")
    if any(not isinstance(item, str) or not item.strip() for item in protected_paths):
        raise GuardError("every protected path must be a non-empty string")
    return data


def _changed_paths(repo: Path, baseline_ref: str, paths: list[str]) -> list[str]:
    tracked = _run_git(
        repo,
        "diff",
        "--name-only",
        "--diff-filter=ACDMRTUXB",
        baseline_ref,
        "--",
        *paths,
    ).splitlines()
    untracked = _run_git(
        repo,
        "ls-files",
        "--others",
        "--exclude-standard",
        "--",
        *paths,
    ).splitlines()
    return sorted({item.strip() for item in tracked + untracked if item.strip()})


def verify_boundary(repo: Path, manifest_path: Path) -> list[str]:
    manifest = _load_manifest(manifest_path)
    baseline_ref = manifest["baseline_ref"].strip()
    expected_prefix = manifest.get("baseline_commit_prefix")
    protected_paths = [item.strip() for item in manifest["protected_paths"]]

    baseline_commit = _run_git(repo, "rev-parse", f"{baseline_ref}^{{commit}}")
    if expected_prefix is not None:
        if not isinstance(expected_prefix, str) or not expected_prefix.strip():
            raise GuardError(
                "baseline_commit_prefix must be null or a non-empty string"
            )
        if not baseline_commit.startswith(expected_prefix.strip().lower()):
            raise GuardError(
                f"{baseline_ref} resolved to {baseline_commit}, which does not begin "
                f"with the pinned prefix {expected_prefix}"
            )

    evidence_path = manifest.get("baseline_evidence")
    if evidence_path is not None:
        _verify_baseline_evidence(repo, evidence_path, baseline_commit)

    changed = _changed_paths(repo, baseline_ref, protected_paths)
    return _drop_archived_deletions(repo, baseline_ref, changed, manifest)


def _drop_archived_deletions(
    repo: Path, baseline_ref: str, changed: list[str], manifest: dict[str, Any]
) -> list[str]:
    """Allow removal (never modification) of paths archived on another ref.

    The CHD application study was moved off the Paper 1 release onto
    ``research/chd-study`` (annotated tag ``chd-study-archive``).  Its files under
    protected paths may therefore be *absent* here, but only when the manifest
    lists them under ``archived_deletions`` and, where the archive ref is
    available in this clone, the file is present on that ref.  Any modification
    or addition is still reported as a boundary violation.
    """

    archived = manifest.get("archived_deletions")
    if not archived:
        return changed
    if not isinstance(archived, dict):
        raise GuardError("archived_deletions must be an object")
    archive_ref = archived.get("archive_ref")
    prefixes = archived.get("paths")
    if not isinstance(archive_ref, str) or not archive_ref.strip():
        raise GuardError("archived_deletions.archive_ref must be a non-empty string")
    if not isinstance(prefixes, list) or not all(isinstance(x, str) and x for x in prefixes):
        raise GuardError("archived_deletions.paths must be a list of non-empty strings")

    deleted = set(
        _run_git(
            repo, "diff", "--name-only", "--diff-filter=D", baseline_ref, "--", *prefixes
        ).splitlines()
    )
    try:
        _run_git(repo, "rev-parse", "--verify", "--quiet", f"{archive_ref}^{{commit}}")
        archive_available = True
    except GuardError:
        archive_available = False
        print(
            f"WARNING: archive ref {archive_ref!r} is not available in this clone; "
            "archived deletions are accepted on the manifest alone.",
            file=sys.stderr,
        )

    remaining = []
    for path in changed:
        if path in deleted:
            if not archive_available:
                continue
            probe = subprocess.run(
                ["git", "-C", str(repo), "cat-file", "-e", f"{archive_ref}:{path}"],
                check=False,
                capture_output=True,
            )
            if probe.returncode == 0:
                continue
        remaining.append(path)
    return remaining


_EVIDENCE_FALSE_FIELDS = (
    "shared_calculation_engine_changed",
    "chd_public_execution_surface_changed",
    "benchmark_execution_surface_changed",
)


def _verify_baseline_evidence(
    repo: Path, evidence_path: object, baseline_commit: str
) -> None:
    """Require a passing drift audit that certifies exactly the guarded commit.

    A rebaselined guard is only as trustworthy as the audit that cleared the new
    baseline.  Binding the two prevents the guard from silently protecting a
    benchmark state that no audit has classified.
    """

    if not isinstance(evidence_path, str) or not evidence_path.strip():
        raise GuardError("baseline_evidence must be null or a non-empty string")
    path = repo / evidence_path.strip()
    try:
        evidence = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise GuardError(f"baseline evidence not found: {evidence_path}") from exc
    except json.JSONDecodeError as exc:
        raise GuardError(f"invalid JSON in baseline evidence {evidence_path}: {exc}") from exc
    if not isinstance(evidence, dict):
        raise GuardError("baseline evidence must be a JSON object")
    if evidence.get("status") != "pass":
        raise GuardError(f"baseline evidence {evidence_path} does not record status 'pass'")
    if evidence.get("head_commit") != baseline_commit:
        raise GuardError(
            f"baseline evidence certifies {evidence.get('head_commit')!r}, "
            f"but the guard baseline resolves to {baseline_commit}"
        )
    for field in _EVIDENCE_FALSE_FIELDS:
        if evidence.get(field) is not False:
            raise GuardError(
                f"baseline evidence {evidence_path} must record {field} = false"
            )


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Verify that frozen COMAVI v7 benchmark assets match the release tag."
    )
    parser.add_argument(
        "--repo",
        type=Path,
        default=Path.cwd(),
        help="Repository root (default: current directory).",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help=f"Boundary manifest (default: {DEFAULT_MANIFEST}).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    repo = args.repo.resolve()
    manifest = args.manifest
    if not manifest.is_absolute():
        manifest = repo / manifest

    if os.environ.get(OVERRIDE_ENVIRONMENT_VARIABLE) == OVERRIDE_ACKNOWLEDGEMENT:
        print(
            "WARNING: frozen v7 boundary check was explicitly overridden via "
            f"{OVERRIDE_ENVIRONMENT_VARIABLE}.",
            file=sys.stderr,
        )
        return 0

    try:
        changed = verify_boundary(repo, manifest)
    except GuardError as exc:
        print(f"ERROR: unable to verify frozen v7 boundary: {exc}", file=sys.stderr)
        return 2

    if changed:
        manifest_data = _load_manifest(manifest)
        label = manifest_data.get("baseline_label") or manifest_data["baseline_ref"]
        print(
            "ERROR: protected COMAVI v7 benchmark assets differ from the frozen "
            f"baseline ({label}):",
            file=sys.stderr,
        )
        for path in changed:
            print(f"  - {path}", file=sys.stderr)
        print(
            "Move v8 work into src/comavi, tests/v8, studies, or docs/v8. "
            "A benchmark maintenance change requires a separate, explicitly reviewed process.",
            file=sys.stderr,
        )
        return 1

    print("Frozen COMAVI v7 benchmark boundary verified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
