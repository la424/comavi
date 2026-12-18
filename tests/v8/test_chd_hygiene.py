"""Regression tests for CHD input hygiene and out-of-construct handling."""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from comavi_v7.build_chd_config import build_chd_config  # noqa: E402
from comavi_v7.foldx_runner import compute_three_axis_ddg  # noqa: E402
from comavi_v7.variant_loading import (  # noqa: E402
    classify_multimer_construct_status,
    load_variants,
)

CANONICAL_FRANKLIN = {
    "Benign",
    "Likely Benign",
    "VUS (low)",
    "VUS (mid)",
    "VUS (high)",
    "Likely Pathogenic",
    "Pathogenic",
}

VALID_AM_CLASSES = {"likely_benign", "ambiguous", "likely_pathogenic"}


class ChdInputHygieneTests(unittest.TestCase):
    def _assert_clean_csv(self, rel_path: str) -> pd.DataFrame:
        df = pd.read_csv(REPO / rel_path, encoding="utf-8-sig")
        self.assertGreater(len(df), 0)
        # (a) Clean AlphaMissense schema: categorical label + float [0, 1] score
        am_classes = set(df["AlphaMissense"].dropna().astype(str))
        self.assertTrue(
            am_classes.issubset(VALID_AM_CLASSES),
            f"{rel_path}: unexpected AlphaMissense classes: {am_classes - VALID_AM_CLASSES}",
        )
        scores = pd.to_numeric(df["AlphaMissense_pathogenicity"], errors="raise")
        self.assertTrue(((scores >= 0.0) & (scores <= 1.0)).all())
        self.assertFalse(scores.isna().any())

        # (b) Canonical normalized Franklin labels (no malformed typos or trailing spaces)
        non_null_franklin = df["franklin"].dropna().astype(str)
        bad = sorted(set(non_null_franklin) - CANONICAL_FRANKLIN)
        self.assertEqual(bad, [], f"{rel_path}: non-canonical franklin labels: {bad}")
        for raw in non_null_franklin:
            self.assertEqual(raw, raw.strip())
        return df

    def test_chd_inputs_have_clean_alphamissense_and_canonical_franklin(self) -> None:
        final_df = self._assert_clean_csv("inputs/chd/chd_input_final.csv")
        self._assert_clean_csv("inputs/chd/chd_input_per_system.csv")
        self._assert_clean_csv("inputs/chd/variants_with_alphamissense_and_franklin_expanded.csv")
        # ZIC3 P442H is excluded from chd_input_final.csv
        p442 = final_df[
            (final_df["gene"].str.lower() == "zic3") & (final_df["position"].astype(int) == 442)
        ]
        self.assertEqual(len(p442), 0)

    def test_position_multi_nonpositive_returns_out_of_construct(self) -> None:
        self.assertEqual(classify_multimer_construct_status(0), "out_of_construct")
        self.assertEqual(classify_multimer_construct_status(-724), "out_of_construct")
        self.assertEqual(classify_multimer_construct_status(1), "in_construct")

        configs = build_chd_config()
        loaded = load_variants(REPO / "inputs/chd/chd_input_final.csv", configs, verbose=False)
        cdh2_cyto = loaded[
            (loaded["system"] == "shroom3_cdh2_cyto") & (loaded["gene"] == "cdh2")
        ]
        self.assertGreater(len(cdh2_cyto), 0)
        ectodomain = cdh2_cyto[cdh2_cyto["position"] <= 745]
        self.assertGreater(len(ectodomain), 0)
        self.assertTrue((ectodomain["position_multi"] <= 0).all())
        self.assertTrue((ectodomain["multimer_construct_status"] == "out_of_construct").all())

        # Verify compute_three_axis_ddg marks multimer_status == "out_of_construct"
        # and does not invoke multimer repair/build_model when position_multi <= 0.
        row = ectodomain.iloc[0].to_dict()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            mono = root / configs["shroom3_cdh2_cyto"].monomers["cdh2"].pdb_file
            mono.write_text("ATOM      1  CA  ALA A  21       0.000   0.000   0.000  1.00 90.00           C\n")
            with patch("comavi_v7.foldx_runner.repair_pdb", return_value=mono), \
                 patch("comavi_v7.foldx_runner.build_model", return_value=(0.5, 0.1, [0.5], [])):
                res = compute_three_axis_ddg(
                    variant=row,
                    system_cfg=configs["shroom3_cdh2_cyto"],
                    structure_dir=root,
                    preprocessed_dir=root,
                    foldx_work_dir=root / "work",
                    foldx_binary=Path("/nonexistent/foldx"),
                    rotabase=None,
                    n_runs=5,
                    dry_run=True,
                    verbose=False,
                )
        self.assertEqual(res["multimer_status"], "out_of_construct")
        self.assertEqual(res["ddg_fold_by_partner"], {})
        self.assertEqual(res["ddg_binding_by_partner"], {})


if __name__ == "__main__":
    unittest.main()
