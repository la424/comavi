"""Exact Git audit of benchmark-only versus shared COMAVI changes.

This module never modifies the repository.  It compares a named frozen
baseline with the current commit and separately records staged, unstaged, and
untracked working-tree changes.  Path classification is deliberately
conservative: any change under ``scripts/comavi_v7`` is considered capable of
changing benchmark, CHD, or public calculations until reviewed at the hunk
level.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from enum import Enum
from pathlib import Path
from typing import Iterable

from ..version import FROZEN_V7_RELEASE


class BenchmarkAuditError(RuntimeError):
    """Raised when an exact repository drift audit cannot be completed."""


class ChangeCategory(str, Enum):
    SHARED_CALCULATION_ENGINE = "shared_calculation_engine"
    CHD_PUBLIC_EXECUTION_SURFACE = "chd_public_execution_surface"
    BENCHMARK_EXECUTION_SURFACE = "benchmark_execution_surface"
    BENCHMARK_ANALYSIS_OR_RESULTS = "benchmark_analysis_or_results"
    V8_ACTIVE_DEVELOPMENT = "v8_active_development"
    DOCUMENTATION_OR_RELEASE = "documentation_or_release"
    OTHER = "other"


@dataclass(frozen=True, slots=True)
class DriftRecord:
    path: str
    change_status: str
    category: ChangeCategory
    possible_effect: str
    baseline_sha256: str | None
    head_sha256: str | None


_SHARED_V7_PREFIXES = (
    "scripts/comavi_v7/",
)
_CHD_PUBLIC_EXACT = frozenset(
    {
        "run.py",
        "scripts/run_chd.py",
        "scripts/run_chd_variants.py",
        "scripts/prepare_chd_input.py",
        "configs/chd_systems.yaml",
        "notebooks/comavi_helpers.py",
        "notebooks/COMAVI_colab.ipynb",
    }
)
_BENCHMARK_EXECUTION_EXACT = frozenset(
    {
        "scripts/run_live.py",
        "configs/benchmark_systems.yaml",
        "inputs/raw/benchmark_variants_v5.csv",
    }
)
_BENCHMARK_ANALYSIS_PREFIXES = (
    "reference_outputs/",
    "verification/",
    "figures/",
    "supplement/",
    "analysis_plans/",
    "submission/",
    "archive/",
)
_BENCHMARK_ANALYSIS_SCRIPT_TOKENS = (
    "benchmark",
    "threshold",
    "concordance",
    "calibration",
    "evidence",
    "agreement",
    "stress",
    "skempi",
    "tier_",
    "audit_",
)
_V8_PREFIXES = (
    "src/comavi/",
    "tests/v8/",
    "docs/v8/",
    "studies/",
)
_DOCUMENTATION_PREFIXES = (
    "docs/",
    ".github/",
)
_DOCUMENTATION_EXACT = frozenset(
    {
        "README.md",
        "CONTRIBUTING.md",
        "CITATION.cff",
        "LICENSE",
        "RELEASE_NOTES_v3.0-methods.md",
        "RELEASE_NOTES_v3.0.1-methods.md",
    }
)


def classify_path(path: str) -> ChangeCategory:
    """Classify a repository-relative path by its maximum plausible impact."""

    normalized = path.strip().lstrip("./")
    if normalized.startswith(_SHARED_V7_PREFIXES):
        return ChangeCategory.SHARED_CALCULATION_ENGINE
    if normalized in _CHD_PUBLIC_EXACT:
        return ChangeCategory.CHD_PUBLIC_EXECUTION_SURFACE
    if normalized in _BENCHMARK_EXECUTION_EXACT:
        return ChangeCategory.BENCHMARK_EXECUTION_SURFACE
    if normalized.startswith(_V8_PREFIXES):
        return ChangeCategory.V8_ACTIVE_DEVELOPMENT
    if normalized.startswith(_BENCHMARK_ANALYSIS_PREFIXES):
        return ChangeCategory.BENCHMARK_ANALYSIS_OR_RESULTS
    if normalized.startswith("scripts/") and any(
        token in Path(normalized).name.lower()
        for token in _BENCHMARK_ANALYSIS_SCRIPT_TOKENS
    ):
        return ChangeCategory.BENCHMARK_ANALYSIS_OR_RESULTS
    if normalized in _DOCUMENTATION_EXACT or normalized.startswith(
        _DOCUMENTATION_PREFIXES
    ):
        return ChangeCategory.DOCUMENTATION_OR_RELEASE
    return ChangeCategory.OTHER


def possible_effect(category: ChangeCategory) -> str:
    return {
        ChangeCategory.SHARED_CALCULATION_ENGINE: (
            "may change benchmark, CHD, and public structural calculations"
        ),
        ChangeCategory.CHD_PUBLIC_EXECUTION_SURFACE: (
            "may change CHD or public execution, inputs, routing, or reporting"
        ),
        ChangeCategory.BENCHMARK_EXECUTION_SURFACE: (
            "changes benchmark configuration or execution but not necessarily "
            "the shared calculation engine"
        ),
        ChangeCategory.BENCHMARK_ANALYSIS_OR_RESULTS: (
            "changes benchmark analysis, derived scoring, figures, or results; "
            "does not directly alter CHD/public structural calculations"
        ),
        ChangeCategory.V8_ACTIVE_DEVELOPMENT: (
            "changes only the separate active v8 implementation"
        ),
        ChangeCategory.DOCUMENTATION_OR_RELEASE: (
            "documentation, CI, citation, or release metadata only"
        ),
        ChangeCategory.OTHER: "requires manual review",
    }[category]


def audit_benchmark_drift(
    repository: str | Path,
    *,
    baseline: str = FROZEN_V7_RELEASE,
) -> dict[str, object]:
    """Return an exact, non-mutating Git drift audit."""

    repo = Path(repository).expanduser().resolve()
    if not (repo / ".git").exists():
        raise BenchmarkAuditError(f"not a Git checkout: {repo}")
    baseline_commit = _git(repo, "rev-parse", "--verify", f"{baseline}^{{commit}}")
    head_commit = _git(repo, "rev-parse", "HEAD")
    branch = _git(repo, "branch", "--show-current", allow_empty=True) or "DETACHED"
    committed = _parse_name_status(
        _git_bytes(repo, "diff", "--name-status", "-z", baseline_commit, head_commit)
    )
    staged = _parse_name_status(
        _git_bytes(repo, "diff", "--cached", "--name-status", "-z", head_commit)
    )
    unstaged = _parse_name_status(
        _git_bytes(repo, "diff", "--name-status", "-z", head_commit)
    )
    untracked = [
        ("??", item)
        for item in _git(
            repo,
            "ls-files",
            "--others",
            "--exclude-standard",
            "-z",
            allow_empty=True,
        )
        .split("\0")
        if item
    ]

    records = tuple(
        _record(repo, baseline_commit, head_commit, status, path)
        for status, path in committed
    )
    category_counts = {
        category.value: sum(item.category is category for item in records)
        for category in ChangeCategory
    }
    shared_paths = [
        item.path
        for item in records
        if item.category is ChangeCategory.SHARED_CALCULATION_ENGINE
    ]
    chd_public_paths = [
        item.path
        for item in records
        if item.category is ChangeCategory.CHD_PUBLIC_EXECUTION_SURFACE
    ]
    benchmark_execution_paths = [
        item.path
        for item in records
        if item.category is ChangeCategory.BENCHMARK_EXECUTION_SURFACE
    ]
    benchmark_analysis_paths = [
        item.path
        for item in records
        if item.category is ChangeCategory.BENCHMARK_ANALYSIS_OR_RESULTS
    ]
    conclusion = _conclusion(
        shared_paths,
        chd_public_paths,
        benchmark_execution_paths,
        benchmark_analysis_paths,
    )
    worktree_changes = [
        {"status": status, "path": path, "scope": "staged"}
        for status, path in staged
    ] + [
        {"status": status, "path": path, "scope": "unstaged"}
        for status, path in unstaged
    ] + [
        {"status": status, "path": path, "scope": "untracked"}
        for status, path in untracked
    ]
    return {
        "audit_specification": "COMAVI-benchmark-drift-audit-v1",
        "repository_name": repo.name,
        "baseline_ref": baseline,
        "baseline_commit": baseline_commit,
        "head_commit": head_commit,
        "branch": branch,
        "committed_change_count": len(records),
        "category_counts": category_counts,
        "shared_calculation_engine_changed": bool(shared_paths),
        "chd_public_execution_surface_changed": bool(chd_public_paths),
        "benchmark_execution_surface_changed": bool(benchmark_execution_paths),
        "benchmark_analysis_or_results_changed": bool(benchmark_analysis_paths),
        "shared_calculation_engine_paths": shared_paths,
        "chd_public_execution_surface_paths": chd_public_paths,
        "benchmark_execution_surface_paths": benchmark_execution_paths,
        "benchmark_analysis_or_results_paths": benchmark_analysis_paths,
        "working_tree_dirty": bool(worktree_changes),
        "working_tree_changes": worktree_changes,
        "conclusion": conclusion,
        "records": [_record_json(item) for item in records],
    }


def write_benchmark_drift_audit(
    audit: dict[str, object],
    output_directory: str | Path,
    *,
    overwrite: bool = False,
) -> Path:
    """Write an atomic JSON/CSV/Markdown audit bundle."""

    output = Path(output_directory)
    if output.exists():
        if not overwrite:
            raise BenchmarkAuditError(f"output already exists: {output}")
        if output.is_symlink() or not output.is_dir():
            raise BenchmarkAuditError(f"unsafe output path: {output}")
        shutil.rmtree(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{output.name}.", dir=output.parent))
    try:
        _write_json(stage / "benchmark_drift_audit.json", audit)
        _write_csv(stage / "benchmark_drift_records.csv", audit["records"])
        (stage / "benchmark_drift_report.md").write_text(
            _markdown_report(audit), encoding="utf-8", newline="\n"
        )
        manifest = {
            "audit_specification": audit["audit_specification"],
            "baseline_commit": audit["baseline_commit"],
            "head_commit": audit["head_commit"],
            "files": {
                path.name: _sha256(path)
                for path in sorted(stage.iterdir())
                if path.is_file()
            },
        }
        _write_json(stage / "benchmark_drift_manifest.json", manifest)
        os.replace(stage, output)
    except Exception:
        shutil.rmtree(stage, ignore_errors=True)
        raise
    return output


def _record(
    repo: Path,
    baseline_commit: str,
    head_commit: str,
    status: str,
    path: str,
) -> DriftRecord:
    category = classify_path(path)
    return DriftRecord(
        path=path,
        change_status=status,
        category=category,
        possible_effect=possible_effect(category),
        baseline_sha256=_git_blob_sha256(repo, baseline_commit, path),
        head_sha256=_git_blob_sha256(repo, head_commit, path),
    )


def _record_json(record: DriftRecord) -> dict[str, object]:
    value = asdict(record)
    value["category"] = record.category.value
    return value


def _conclusion(
    shared: list[str],
    chd_public: list[str],
    benchmark_execution: list[str],
    benchmark_analysis: list[str],
) -> str:
    if shared:
        return (
            "Shared v7 calculation-engine files changed; benchmark, CHD, and "
            "public calculations require regression comparison before the "
            "updated repository is treated as calculation-equivalent."
        )
    if chd_public:
        return (
            "The shared v7 calculation engine is unchanged, but CHD/public "
            "entry surfaces changed and require workflow-level regression tests."
        )
    if benchmark_execution:
        return (
            "Changes are confined to benchmark execution/configuration and "
            "benchmark-derived analysis surfaces; CHD/public structural "
            "calculation code is unchanged."
        )
    if benchmark_analysis:
        return (
            "Changes are confined to benchmark analysis/results and do not "
            "directly alter CHD/public structural calculations."
        )
    return "No benchmark or shared calculation changes were detected."


def _parse_name_status(raw: bytes) -> list[tuple[str, str]]:
    tokens = raw.decode("utf-8", errors="strict").split("\0")
    output: list[tuple[str, str]] = []
    index = 0
    while index < len(tokens):
        status = tokens[index]
        if not status:
            index += 1
            continue
        if index + 1 >= len(tokens):
            raise BenchmarkAuditError("truncated git --name-status output")
        path = tokens[index + 1]
        index += 2
        if status.startswith(("R", "C")):
            if index >= len(tokens):
                raise BenchmarkAuditError("truncated git rename/copy output")
            path = tokens[index]
            index += 1
        output.append((status, path))
    return output


def _git(repo: Path, *arguments: str, allow_empty: bool = False) -> str:
    process = subprocess.run(
        ["git", "-C", str(repo), *arguments],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=60,
    )
    if process.returncode != 0:
        raise BenchmarkAuditError(
            f"git {' '.join(arguments)} failed: {process.stderr.strip()}"
        )
    value = process.stdout.strip()
    if not value and not allow_empty:
        raise BenchmarkAuditError(f"git {' '.join(arguments)} returned no output")
    return value


def _git_bytes(repo: Path, *arguments: str) -> bytes:
    process = subprocess.run(
        ["git", "-C", str(repo), *arguments],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=60,
    )
    if process.returncode != 0:
        raise BenchmarkAuditError(
            f"git {' '.join(arguments)} failed: "
            f"{process.stderr.decode('utf-8', errors='replace').strip()}"
        )
    return process.stdout


def _git_blob_sha256(repo: Path, commit: str, path: str) -> str | None:
    process = subprocess.run(
        ["git", "-C", str(repo), "show", f"{commit}:{path}"],
        check=False,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        timeout=60,
    )
    if process.returncode != 0:
        return None
    return hashlib.sha256(process.stdout).hexdigest()


def _write_json(path: Path, value: object) -> None:
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def _write_csv(path: Path, records: object) -> None:
    rows = list(records) if isinstance(records, Iterable) else []
    fieldnames = [
        "path",
        "change_status",
        "category",
        "possible_effect",
        "baseline_sha256",
        "head_sha256",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({name: row.get(name) for name in fieldnames})


def _markdown_report(audit: dict[str, object]) -> str:
    lines = [
        "# COMAVI benchmark drift audit",
        "",
        f"- Baseline: `{audit['baseline_ref']}` (`{audit['baseline_commit']}`)",
        f"- Current commit: `{audit['head_commit']}`",
        f"- Branch: `{audit['branch']}`",
        f"- Committed changed paths: **{audit['committed_change_count']}**",
        f"- Working tree dirty: **{audit['working_tree_dirty']}**",
        "",
        "## Conclusion",
        "",
        str(audit["conclusion"]),
        "",
        "## Impact gates",
        "",
        "- Shared calculation engine changed: "
        f"**{audit['shared_calculation_engine_changed']}**",
        "- CHD/public execution surface changed: "
        f"**{audit['chd_public_execution_surface_changed']}**",
        "- Benchmark execution surface changed: "
        f"**{audit['benchmark_execution_surface_changed']}**",
        "- Benchmark analysis/results changed: "
        f"**{audit['benchmark_analysis_or_results_changed']}**",
        "",
        "## Changed paths",
        "",
        "| Status | Category | Path | Potential effect |",
        "|---|---|---|---|",
    ]
    for row in audit["records"]:
        lines.append(
            f"| {row['change_status']} | {row['category']} | "
            f"`{row['path']}` | {row['possible_effect']} |"
        )
    if not audit["records"]:
        lines.append("| — | — | — | No committed differences |")
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "Path classification is conservative. Any change under "
            "`scripts/comavi_v7/` is treated as potentially affecting all v7 "
            "calculation routes, even when the author intended a benchmark-only "
            "change. Review the Git diff for every such path.",
            "",
        ]
    )
    return "\n".join(lines)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
