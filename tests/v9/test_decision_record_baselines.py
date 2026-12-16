"""The frozen FoldX 5.1 baseline restated in the locked ADR-0023 records.

scripts/verify_no_duplicated_headlines.py allows these four records to restate the
mechanism-concordance headline because they are locked decision records (one is a
pre-registration) that are not rewritten after the fact. An allowance without a gate
leaves a copy unchecked, so this test is that gate: each record must state the
baseline exactly as reference_outputs/COMAVI_threshold_sweep.json rows[t25] records
it, and so must the committed ADR-0023 summary the manuscript reads.
"""
from __future__ import annotations

import importlib.util
import json
import re
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
RECORDS = (
    "docs/v9/ADR_0023_open_neural_backend.md",
    "docs/v9/COMAVI_V9_RELEASE_NOTES.md",
    "validation/open_backend_benchmark/PREREGISTRATION_ADR0023.md",
    "validation/open_backend_benchmark/results/ADR0023_adjudication_summary.md",
)


PRE_V14_BASELINE = 0.6607  # locked v11/v13.3 baseline when ADR-0023 was signed
V14_RECORD = "docs/v9/ADR_0025_v14_citation_and_benchmark_rebaseline.md"


def _baseline() -> float:
    rows = json.loads((REPO / "reference_outputs/COMAVI_threshold_sweep.json").read_text())["rows"]
    return {r["threshold_tag"]: r for r in rows}["t25"]["whole_variant"]


class DecisionRecordBaselineTests(unittest.TestCase):
    def test_each_record_states_the_recorded_foldx_baseline(self) -> None:
        # Locked ADR-0023 records preserve the pre-v14 baseline (0.6607); ADR 0025 records v14.0.
        mc_pre = "%.4f" % PRE_V14_BASELINE
        for rel in RECORDS:
            text = (REPO / rel).read_text(encoding="utf-8")
            with self.subTest(record=rel):
                self.assertRegex(text, r"(?<![\d.])%s(?!\d)" % re.escape(mc_pre))
        mc_v14 = "%.4f" % _baseline()
        self.assertRegex((REPO / V14_RECORD).read_text(encoding="utf-8"), r"(?<![\d.])%s(?!\d)" % re.escape(mc_v14))

    def test_no_record_states_a_different_four_decimal_foldx_mc(self) -> None:
        # A stale copy would carry a different value on the same "FoldX ... MC" footing.
        mc_pre = "%.4f" % PRE_V14_BASELINE
        for rel in RECORDS:
            text = (REPO / rel).read_text(encoding="utf-8")
            for line in text.splitlines():
                if "FoldX" in line and re.search(r"\bMC\b|mechanism concordance", line):
                    values = re.findall(r"(?<![\d.])0\.66\d\d(?!\d)", line)
                    with self.subTest(record=rel, line=line[:80]):
                        self.assertTrue(all(v == mc_pre for v in values), values)

    def test_adr0023_summary_uses_the_same_baseline(self) -> None:
        data = json.loads((REPO / "validation/open_backend_benchmark/results/"
                                  "ADR0023_uniform2x_summary.json").read_text())
        # the sweep record stores 4 decimals; the summary stores 37/56 unrounded
        self.assertEqual("%.4f" % data["MC_n56"]["foldx51"]["value"], "%.4f" % _baseline())

    def test_records_are_the_ones_the_duplicate_gate_allows(self) -> None:
        spec = importlib.util.spec_from_file_location(
            "verify_no_duplicated_headlines", REPO / "scripts/verify_no_duplicated_headlines.py")
        gate = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(gate)
        allowed = {k for k, why in gate.ALLOWED.items() if "test_decision_record_baselines" in why}
        self.assertEqual(allowed, set(RECORDS))


if __name__ == "__main__":
    unittest.main()
