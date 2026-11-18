"""The locked DNA-axis pre-registration may only change through a recorded amendment."""

from __future__ import annotations

import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "analysis_plans" / "DNA_axis_beta1_LOCK.json"


class DnaAxisPlanLockTests(unittest.TestCase):
    def test_locked_plan_matches_recorded_hash(self) -> None:
        lock = json.loads(LOCK.read_text(encoding="utf-8"))
        amendments = lock["amendments"]
        expected = amendments[-1]["plan_sha256"] if amendments else lock["plan_sha256"]
        observed = hashlib.sha256((ROOT / lock["plan_file"]).read_bytes()).hexdigest()
        self.assertEqual(
            observed,
            expected,
            "The locked DNA-axis plan changed without a recorded amendment in "
            "analysis_plans/DNA_axis_beta1_LOCK.json",
        )

    def test_validation_set_hash_recorded_once_frozen(self) -> None:
        lock = json.loads(LOCK.read_text(encoding="utf-8"))
        validation = lock["validation_set"]
        if validation["status"] == "frozen":
            path = ROOT / validation["file"]
            observed = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertEqual(observed, validation["sha256"])
        else:
            self.assertEqual(validation["status"], "not_frozen")


if __name__ == "__main__":
    unittest.main()
