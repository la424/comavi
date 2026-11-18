"""Static guarantees for the in-repository live checkpoint runner (PR-16).

The PR-15 bundle runner installed the wheel with --no-deps into a
--system-site-packages venv under `set -e`. When `python3` resolved to an
interpreter without Biopython, `comavi --version` failed and the run stopped
before the GPN-Star test, leaving no diagnostic. These tests keep that
failure mode from returning.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import unittest
from pathlib import Path

RUNNER = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "run_live_gpn_star_checkpoint_macos.sh"
)


class CheckpointRunnerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.text = RUNNER.read_text(encoding="utf-8")
        self.code = "\n".join(
            line for line in self.text.splitlines() if not line.lstrip().startswith("#")
        )

    def test_runner_is_valid_bash(self) -> None:
        if shutil.which("bash") is None:
            self.skipTest("bash is required")
        result = subprocess.run(
            ["bash", "-n", str(RUNNER)], capture_output=True, text=True, check=False
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_runner_does_not_depend_on_base_interpreter_packages(self) -> None:
        self.assertNotIn("--no-deps", self.code)
        self.assertNotIn("--system-site-packages", self.code)
        self.assertIn("[gpn-star]", self.code)

    def test_runner_installs_committed_head_not_the_working_tree(self) -> None:
        # An in-tree build left build/ in the repository on the first live run.
        self.assertIn("archive --format=tar HEAD", self.code)
        self.assertNotIn('"$REPO[gpn-star]"', self.code)

    def test_runner_records_every_step_instead_of_aborting(self) -> None:
        self.assertIsNone(re.search(r"^\s*set\s+-[a-z]*e", self.code, re.MULTILINE))
        for step in (
            "comavi_version",
            "doctor_live_gpn",
            "frozen_guard",
            "benchmark_drift",
        ):
            self.assertIn(f"run_step {step}", self.code)

    def test_runner_requires_all_three_model_sentinels(self) -> None:
        self.assertIn('{"vertebrate", "mammalian", "primate"}', self.code)
        self.assertIn('m["row_count"] == 3', self.code)


if __name__ == "__main__":
    unittest.main()
