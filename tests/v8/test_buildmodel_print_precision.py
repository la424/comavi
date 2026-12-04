"""BuildModel Raw/Dif cross-check honours FoldX six-significant-digit printing."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from comavi.foldx.parsers import (
    FoldXExecutionError,
    parse_buildmodel_contract,
    printed_rounding_bound,
)

HEADER = "Pdb\ttotal energy\tBackbone Hbond\n"


def _write(tmp: Path, raw_rows, dif_rows):
    (tmp / "Raw_view.fxout").write_text(
        "FoldX header\n" + HEADER + "".join(f"{a}\t{b}\t0\n" for a, b in raw_rows),
        encoding="utf-8",
    )
    (tmp / "Dif_view.fxout").write_text(
        "FoldX header\n" + HEADER + "".join(f"{a}\t{b}\t0\n" for a, b in dif_rows),
        encoding="utf-8",
    )
    (tmp / "PdbList_view.fxout").write_text(
        "".join(f"{a}\n" for a, _ in dif_rows),
        encoding="utf-8",
    )
    return tmp / "Dif_view.fxout", tmp / "Raw_view.fxout", tmp / "PdbList_view.fxout"


class BuildModelPrintPrecisionTests(unittest.TestCase):
    def test_rounding_bound(self) -> None:
        self.assertAlmostEqual(printed_rounding_bound(1748.78), 0.005, places=12)
        self.assertAlmostEqual(printed_rounding_bound(-523.412), 0.0005, places=12)
        self.assertAlmostEqual(printed_rounding_bound(0.62487), 5e-7, places=12)
        self.assertEqual(printed_rounding_bound(0.0), 0.0)

    def test_large_positive_totals_pass(self) -> None:
        # Real FoldX 5.1 values from the prepared 2HMI view (W24F), error 0.00487 > 0.002.
        with tempfile.TemporaryDirectory() as tmp:
            paths = _write(
                Path(tmp),
                [("view_1_4.pdb", "1748.78"), ("WT_view_1_4.pdb", "1748.16")],
                [("view_1_4.pdb", "0.62487")],
            )
            contract = parse_buildmodel_contract(*paths, expected_runs=1)
            self.assertAlmostEqual(
                contract.maximum_raw_difference_error, 0.00487, delta=1e-6
            )

    def test_genuine_disagreement_still_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = _write(
                Path(tmp),
                [("view_1_0.pdb", "1748.78"), ("WT_view_1_0.pdb", "1748.16")],
                [("view_1_0.pdb", "0.65")],
            )
            with self.assertRaisesRegex(FoldXExecutionError, "disagree"):
                parse_buildmodel_contract(*paths, expected_runs=1)

    def test_small_totals_keep_fixed_tolerance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            paths = _write(
                Path(tmp),
                [("view_1_0.pdb", "-523.415"), ("WT_view_1_0.pdb", "-524.012")],
                [("view_1_0.pdb", "0.6")],
            )
            with self.assertRaises(FoldXExecutionError):
                parse_buildmodel_contract(*paths, expected_runs=1)


if __name__ == "__main__":
    unittest.main()
