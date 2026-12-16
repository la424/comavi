from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from scripts.apply_ledger_corrections_v76 import _cell
from verification.column_compare import comavi_same_column, normalize_cell


class ColumnCompareTests(unittest.TestCase):
    def test_pandas_na_and_nan_match_na_strings(self) -> None:
        left = pd.Series([np.nan, pd.NA, None, "", "N/A", "n/a", "consistent"], dtype="object")
        right = pd.Series(["N/A", "N/A", "nan", pd.NA, np.nan, None, "consistent"], dtype="object")
        res = comavi_same_column(left, right)
        self.assertTrue(bool(res.all()), f"Expected all equal, got {res.tolist()}")

    def test_pandas_nullable_string_dtype_na_vs_na_literal(self) -> None:
        # Mirrors pandas 3 StringDtype behavior where astype(str) preserves <NA>
        left = pd.Series([pd.NA, pd.NA, "consistent", "partial"], dtype="string")
        right = pd.Series(["N/A", "", "consistent", "inconsistent"], dtype="string")
        res = comavi_same_column(left, right)
        self.assertEqual(res.tolist(), [True, True, True, False])

    def test_numeric_and_string_comparison(self) -> None:
        left = pd.Series([1.0, 2.5000001, "1", np.nan])
        right = pd.Series(["1", 2.5, 1.0, "N/A"])
        res = comavi_same_column(left, right)
        self.assertTrue(bool(res.all()))

    def test_v76_cell_handles_pd_na(self) -> None:
        self.assertEqual(_cell(pd.NA), "")
        self.assertEqual(_cell(np.nan), "")
        self.assertEqual(_cell("N/A"), "")
        self.assertEqual(normalize_cell(pd.NA), "")
        self.assertEqual(normalize_cell("N/A"), "")


if __name__ == "__main__":
    unittest.main()
