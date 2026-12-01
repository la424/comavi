"""The locked AlphaGenome 2 condition panel may only change by a recorded amendment."""

from __future__ import annotations

import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "analysis_plans" / "AlphaGenome2_condition_panel_LOCK.json"


class AlphaGenome2PanelLockTests(unittest.TestCase):
    def test_panel_matches_recorded_hash(self) -> None:
        lock = json.loads(LOCK.read_text(encoding="utf-8"))
        amendments = lock["amendments"]
        expected = amendments[-1]["plan_sha256"] if amendments else lock["plan_sha256"]
        observed = hashlib.sha256((ROOT / lock["plan_file"]).read_bytes()).hexdigest()
        self.assertEqual(observed, expected)


if __name__ == "__main__":
    unittest.main()
