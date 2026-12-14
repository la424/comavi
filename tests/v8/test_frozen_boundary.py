from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


class FrozenBoundaryGuardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        if shutil.which("git") is None:
            raise unittest.SkipTest("git is required for boundary-guard tests")
        cls.guard_script = (
            Path(__file__).resolve().parents[2]
            / "scripts"
            / "verify_frozen_v7_boundary.py"
        )

    def _git(self, repo: Path, *arguments: str) -> None:
        subprocess.run(
            ["git", "-C", str(repo), *arguments],
            check=True,
            capture_output=True,
            text=True,
        )

    def _run_guard(self, repo: Path, manifest: Path) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                sys.executable,
                str(self.guard_script),
                "--repo",
                str(repo),
                "--manifest",
                str(manifest),
            ],
            check=False,
            capture_output=True,
            text=True,
        )

    def test_unprotected_addition_passes_and_protected_change_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            self._git(repo, "init")
            self._git(repo, "config", "user.email", "test@example.org")
            self._git(repo, "config", "user.name", "COMAVI Test")
            protected = repo / "scripts" / "comavi_v7" / "engine.py"
            protected.parent.mkdir(parents=True)
            protected.write_text("FROZEN = True\n", encoding="utf-8")
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-m", "baseline")
            self._git(repo, "tag", "baseline-test")

            manifest = repo / "boundary.json"
            manifest.write_text(
                json.dumps(
                    {
                        "baseline_ref": "baseline-test",
                        "baseline_commit_prefix": None,
                        "protected_paths": ["scripts/comavi_v7/"],
                    }
                ),
                encoding="utf-8",
            )
            active = repo / "src" / "comavi" / "new.py"
            active.parent.mkdir(parents=True)
            active.write_text("ACTIVE = True\n", encoding="utf-8")
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-m", "active addition")

            passing = self._run_guard(repo, manifest)
            self.assertEqual(passing.returncode, 0, passing.stderr)

            protected.write_text("FROZEN = False\n", encoding="utf-8")
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-m", "bad benchmark change")
            failing = self._run_guard(repo, manifest)
            self.assertEqual(failing.returncode, 1)
            self.assertIn("scripts/comavi_v7/engine.py", failing.stderr)

    def test_archived_deletion_passes_but_modification_and_unarchived_deletion_fail(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            self._git(repo, "init")
            self._git(repo, "config", "user.email", "test@example.org")
            self._git(repo, "config", "user.name", "COMAVI Test")
            outputs = repo / "reference_outputs"
            outputs.mkdir()
            (outputs / "paper1.csv").write_text("a\n", encoding="utf-8")
            (outputs / "study_x.csv").write_text("x\n", encoding="utf-8")
            (outputs / "study_y.csv").write_text("y\n", encoding="utf-8")
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-m", "baseline")
            self._git(repo, "tag", "baseline-test")
            self._git(repo, "tag", "study-archive")

            manifest = repo / "boundary.json"
            manifest.write_text(
                json.dumps(
                    {
                        "baseline_ref": "baseline-test",
                        "baseline_commit_prefix": None,
                        "protected_paths": ["reference_outputs/"],
                        "archived_deletions": {
                            "archive_ref": "study-archive",
                            "paths": ["reference_outputs/study_x.csv"],
                        },
                    }
                ),
                encoding="utf-8",
            )
            self._git(repo, "rm", "-q", "reference_outputs/study_x.csv")
            self._git(repo, "commit", "-m", "archive study x")
            passing = self._run_guard(repo, manifest)
            self.assertEqual(passing.returncode, 0, passing.stderr)

            # Deleting a path that is not listed as archived is still a violation.
            self._git(repo, "rm", "-q", "reference_outputs/study_y.csv")
            self._git(repo, "commit", "-m", "drop study y")
            failing = self._run_guard(repo, manifest)
            self.assertEqual(failing.returncode, 1)
            self.assertIn("reference_outputs/study_y.csv", failing.stderr)
            self._git(repo, "revert", "--no-edit", "HEAD")

            # Modifying a protected Paper 1 output is still a violation.
            (outputs / "paper1.csv").write_text("changed\n", encoding="utf-8")
            self._git(repo, "commit", "-am", "bad change")
            failing = self._run_guard(repo, manifest)
            self.assertEqual(failing.returncode, 1)
            self.assertIn("reference_outputs/paper1.csv", failing.stderr)

    def test_untracked_protected_file_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            self._git(repo, "init")
            self._git(repo, "config", "user.email", "test@example.org")
            self._git(repo, "config", "user.name", "COMAVI Test")
            readme = repo / "README.md"
            readme.write_text("baseline\n", encoding="utf-8")
            self._git(repo, "add", ".")
            self._git(repo, "commit", "-m", "baseline")
            self._git(repo, "tag", "baseline-test")
            manifest = repo / "boundary.json"
            manifest.write_text(
                json.dumps(
                    {
                        "baseline_ref": "baseline-test",
                        "baseline_commit_prefix": None,
                        "protected_paths": ["scripts/comavi_v7/"],
                    }
                ),
                encoding="utf-8",
            )
            protected = repo / "scripts" / "comavi_v7" / "new.py"
            protected.parent.mkdir(parents=True)
            protected.write_text("unexpected\n", encoding="utf-8")
            result = self._run_guard(repo, manifest)
            self.assertEqual(result.returncode, 1)
            self.assertIn("scripts/comavi_v7/new.py", result.stderr)

    def _evidence_repo(self, directory: str) -> tuple[Path, str]:
        repo = Path(directory)
        self._git(repo, "init")
        self._git(repo, "config", "user.email", "test@example.org")
        self._git(repo, "config", "user.name", "COMAVI Test")
        protected = repo / "scripts" / "comavi_v7" / "engine.py"
        protected.parent.mkdir(parents=True)
        protected.write_text("FROZEN = True\n", encoding="utf-8")
        self._git(repo, "add", ".")
        self._git(repo, "commit", "-m", "baseline")
        commit = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
        return repo, commit

    def _write_evidence_case(
        self, repo: Path, commit: str, evidence: dict[str, object]
    ) -> Path:
        (repo / "drift_gate.json").write_text(json.dumps(evidence), encoding="utf-8")
        manifest = repo / "boundary.json"
        manifest.write_text(
            json.dumps(
                {
                    "baseline_ref": commit,
                    "baseline_commit_prefix": commit[:7],
                    "baseline_evidence": "drift_gate.json",
                    "protected_paths": ["scripts/comavi_v7/"],
                }
            ),
            encoding="utf-8",
        )
        return manifest

    def test_rebaselined_guard_requires_matching_passing_evidence(self) -> None:
        passing = {
            "status": "pass",
            "shared_calculation_engine_changed": False,
            "chd_public_execution_surface_changed": False,
            "benchmark_execution_surface_changed": False,
        }
        cases = {
            "match": ({}, 0, ""),
            "wrong_commit": ({"head_commit": "0" * 40}, 2, "certifies"),
            "failed_audit": ({"status": "fail"}, 2, "status 'pass'"),
            "engine_changed": (
                {"shared_calculation_engine_changed": True},
                2,
                "shared_calculation_engine_changed",
            ),
            "chd_changed": (
                {"chd_public_execution_surface_changed": True},
                2,
                "chd_public_execution_surface_changed",
            ),
        }
        for name, (override, expected_code, message) in cases.items():
            with self.subTest(case=name), tempfile.TemporaryDirectory() as directory:
                repo, commit = self._evidence_repo(directory)
                evidence = {**passing, "head_commit": commit, **override}
                manifest = self._write_evidence_case(repo, commit, evidence)
                result = self._run_guard(repo, manifest)
                self.assertEqual(result.returncode, expected_code, result.stderr)
                self.assertIn(message, result.stderr)

    def test_missing_evidence_file_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            repo, commit = self._evidence_repo(directory)
            manifest = self._write_evidence_case(repo, commit, {})
            (repo / "drift_gate.json").unlink()
            result = self._run_guard(repo, manifest)
            self.assertEqual(result.returncode, 2)
            self.assertIn("baseline evidence not found", result.stderr)


class RepositoryBoundaryManifestTests(unittest.TestCase):
    """The shipped manifest must protect exactly the audited benchmark state."""

    def test_manifest_is_bound_to_the_accepted_drift_gate(self) -> None:
        root = Path(__file__).resolve().parents[2]
        manifest = json.loads(
            (root / "docs" / "v8" / "frozen_v7_paths.json").read_text(encoding="utf-8")
        )
        evidence = json.loads(
            (root / manifest["baseline_evidence"]).read_text(encoding="utf-8")
        )
        self.assertEqual(manifest["baseline_ref"], evidence["head_commit"])
        self.assertTrue(evidence["head_commit"].startswith(manifest["baseline_commit_prefix"]))
        self.assertEqual(
            manifest["historical_methods_baseline"]["commit"],
            evidence["baseline_commit"],
        )
        self.assertEqual(
            manifest["historical_methods_baseline"]["ref"], evidence["baseline_ref"]
        )
        self.assertTrue((root / manifest["decision_record"]).is_file())


if __name__ == "__main__":
    unittest.main()
