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


if __name__ == "__main__":
    unittest.main()
