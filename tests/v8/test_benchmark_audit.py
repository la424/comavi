from __future__ import annotations

import json
import subprocess
import tempfile
import unittest
from pathlib import Path

from comavi.audit import (
    BenchmarkAuditError,
    ChangeCategory,
    audit_benchmark_drift,
    classify_path,
    write_benchmark_drift_audit,
)
from comavi.cli import main


class BenchmarkDriftAuditTests(unittest.TestCase):
    def _git(self, repo: Path, *args: str) -> str:
        result = subprocess.run(
            ["git", "-C", str(repo), *args],
            check=True,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        return result.stdout.strip()

    def _repo(self, root: Path) -> Path:
        repo = root / "comavi"
        repo.mkdir()
        self._git(repo, "init", "-q")
        self._git(repo, "config", "user.name", "COMAVI test")
        self._git(repo, "config", "user.email", "test@example.org")
        (repo / "scripts/comavi_v7").mkdir(parents=True)
        (repo / "reference_outputs").mkdir()
        (repo / "scripts/comavi_v7/pipeline.py").write_text(
            "ENGINE = 'frozen'\n", encoding="utf-8"
        )
        (repo / "reference_outputs/result.csv").write_text(
            "name,value\nold,1\n", encoding="utf-8"
        )
        (repo / "run.py").write_text("print('run')\n", encoding="utf-8")
        self._git(repo, "add", ".")
        self._git(repo, "commit", "-qm", "baseline")
        self._git(repo, "tag", "v3.0.1-methods")
        return repo

    def test_classification_is_conservative(self) -> None:
        self.assertIs(
            classify_path("scripts/comavi_v7/isds.py"),
            ChangeCategory.SHARED_CALCULATION_ENGINE,
        )
        self.assertIs(
            classify_path("run.py"),
            ChangeCategory.CHD_PUBLIC_EXECUTION_SURFACE,
        )
        self.assertIs(
            classify_path("reference_outputs/table.csv"),
            ChangeCategory.BENCHMARK_ANALYSIS_OR_RESULTS,
        )

    def test_benchmark_result_only_change_does_not_flag_shared_engine(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            repo = self._repo(Path(temporary))
            (repo / "reference_outputs/result.csv").write_text(
                "name,value\nnew,2\n", encoding="utf-8"
            )
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-qm", "update benchmark result")
            audit = audit_benchmark_drift(repo)
            output = write_benchmark_drift_audit(audit, repo.parent / "audit")
            manifest = json.loads(
                (output / "benchmark_drift_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertFalse(audit["shared_calculation_engine_changed"])
        self.assertFalse(audit["chd_public_execution_surface_changed"])
        self.assertTrue(audit["benchmark_analysis_or_results_changed"])
        self.assertIn("do not directly alter", audit["conclusion"])
        self.assertIn("benchmark_drift_report.md", manifest["files"])

    def test_shared_engine_change_is_a_hard_review_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            repo = self._repo(Path(temporary))
            (repo / "scripts/comavi_v7/pipeline.py").write_text(
                "ENGINE = 'changed'\n", encoding="utf-8"
            )
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-qm", "change engine")
            audit = audit_benchmark_drift(repo)
        self.assertTrue(audit["shared_calculation_engine_changed"])
        self.assertEqual(
            audit["shared_calculation_engine_paths"],
            ["scripts/comavi_v7/pipeline.py"],
        )
        self.assertIn("benchmark, CHD, and public", audit["conclusion"])

    def test_working_tree_changes_are_reported_separately(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            repo = self._repo(Path(temporary))
            (repo / "run.py").write_text("print('dirty')\n", encoding="utf-8")
            (repo / "untracked.txt").write_text("new\n", encoding="utf-8")
            audit = audit_benchmark_drift(repo)
        self.assertTrue(audit["working_tree_dirty"])
        paths = {item["path"] for item in audit["working_tree_changes"]}
        self.assertEqual(paths, {"run.py", "untracked.txt"})
        self.assertEqual(audit["committed_change_count"], 0)

    def test_cli_returns_three_for_shared_engine_drift(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            repo = self._repo(root)
            (repo / "scripts/comavi_v7/pipeline.py").write_text(
                "ENGINE = 'changed'\n", encoding="utf-8"
            )
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-qm", "change engine")
            code = main(
                [
                    "audit",
                    "benchmark-drift",
                    str(repo),
                    "--out",
                    str(root / "audit"),
                    "--json",
                ]
            )
        self.assertEqual(code, 3)

    def test_missing_baseline_is_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            repo = self._repo(Path(temporary))
            with self.assertRaises(BenchmarkAuditError):
                audit_benchmark_drift(repo, baseline="does-not-exist")
