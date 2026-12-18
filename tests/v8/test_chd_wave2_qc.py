"""Offline synthetic-fixture unit tests for scripts/chd_wave2_qc.py (7 pre-registered gates)."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import chd_wave2_qc as qc  # noqa: E402


class TestWave2QCGates(unittest.TestCase):
    # ------------------------------------------------------------------
    # Gate 1: norm-vcf
    # ------------------------------------------------------------------
    def test_gate1_norm_vcf_pass_and_fail(self):
        with tempfile.TemporaryDirectory() as td:
            clean_vcf = Path(td) / "clean.vcf"
            clean_vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr4\t76436156\t.\tG\tT\t999\tPASS\t.\n"
                "chr4\t76436200\t.\tC\tCT\t500\tPASS\t.\n"
                "chrX\t137567100\t.\tCA\tC\t500\tPASS\t.\n",
                encoding="utf-8",
            )
            res = qc.check_vcf_normalized(clean_vcf)
            self.assertEqual(res["status"], "PASS")
            self.assertEqual(res["n_records"], 3)
            self.assertEqual(res["n_multiallelic"], 0)
            self.assertEqual(res["n_non_parsimonious"], 0)

            dirty_vcf = Path(td) / "dirty.vcf"
            dirty_vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr4\t76436156\t.\tG\tT,A\t999\tPASS\t.\n"
                "chr4\t76436200\t.\tCA\tCTA\t500\tPASS\t.\n"
                "chr4\t76436100\t.\tG\tC\t500\tPASS\t.\n",
                encoding="utf-8",
            )
            bad = qc.check_vcf_normalized(dirty_vcf)
            self.assertEqual(bad["status"], "FAIL")
            self.assertEqual(bad["n_multiallelic"], 1)
            self.assertEqual(bad["n_non_parsimonious"], 1)
            self.assertEqual(bad["n_unsorted"], 1)

    # ------------------------------------------------------------------
    # Gate 2: check-relatedness
    # ------------------------------------------------------------------
    def test_gate2_relatedness_pass_and_cross_wave_duplicate(self):
        ped = pd.DataFrame(
            [
                {"family_id": "F1", "sample_id": "P1", "father_id": "DAD1", "mother_id": "MOM1"},
                {"family_id": "F1", "sample_id": "DAD1", "father_id": "0", "mother_id": "0"},
                {"family_id": "F1", "sample_id": "MOM1", "father_id": "0", "mother_id": "0"},
            ]
        )
        kin_ok = pd.DataFrame(
            [
                {"ID1": "P1", "ID2": "DAD1", "Kinship": 0.249, "IBS0": 0.0001},
                {"ID1": "P1", "ID2": "MOM1", "Kinship": 0.251, "IBS0": 0.0002},
                {"ID1": "DAD1", "ID2": "MOM1", "Kinship": 0.002, "IBS0": 0.08},
                {"ID1": "P1", "ID2": "W2_001", "Kinship": -0.004, "IBS0": 0.09},
            ]
        )
        ok = qc.check_relatedness(kin_ok, ped)
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["n_duplicates"], 0)
        self.assertEqual(ok["n_cryptic_related"], 0)
        self.assertEqual(ok["n_po_mismatches"], 0)

        kin_bad = pd.concat(
            [
                kin_ok,
                pd.DataFrame(
                    [
                        {"ID1": "P1", "ID2": "W2_DUP", "Kinship": 0.498, "IBS0": 0.0},
                        {"ID1": "MOM1", "ID2": "W2_SIB", "Kinship": 0.125, "IBS0": 0.02},
                    ]
                ),
            ],
            ignore_index=True,
        )
        bad = qc.check_relatedness(kin_bad, ped)
        self.assertEqual(bad["status"], "FAIL")
        self.assertEqual(bad["n_duplicates"], 1)
        self.assertEqual(bad["n_cryptic_related"], 1)

    # ------------------------------------------------------------------
    # Gate 3: check-sex & male non-PAR chrX het blocker
    # ------------------------------------------------------------------
    def test_gate3_sex_and_male_nonpar_chrx_het_blocker(self):
        sex_df = pd.DataFrame(
            [
                {"sample_id": "GB-0370", "reported_sex": "M", "f_x": 0.98, "chrx_het_rate": 0.002},
                {"sample_id": "GB-0080", "reported_sex": "F", "f_x": 0.04, "chrx_het_rate": 0.27},
            ]
        )
        # Clean hemizygous male + female het passes
        chrx_ok = pd.DataFrame(
            [
                {"sample_id": "GB-0370", "chrom": "chrX", "pos": 137567100, "gt": "1/1", "gene": "ZIC3"},
                {"sample_id": "GB-0080", "chrom": "chrX", "pos": 137571041, "gt": "0/1", "gene": "ZIC3"},
                # Male het in PAR1 (< 2,781,480) is allowed
                {"sample_id": "GB-0370", "chrom": "chrX", "pos": 500000, "gt": "0/1", "gene": "PAR1"},
            ]
        )
        ok = qc.check_sex(sex_df, chrx_ok)
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["n_male_nonpar_chrx_hets"], 0)

        # Male het in ZIC3 3'UTR (non-PAR chrX, replicating GB-0370 artifact) MUST fail
        chrx_bad = pd.concat(
            [
                chrx_ok,
                pd.DataFrame(
                    [
                        {
                            "sample_id": "GB-0370",
                            "chrom": "chrX",
                            "pos": 137571041,
                            "gt": "0/1",
                            "gene": "ZIC3",
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
        bad = qc.check_sex(sex_df, chrx_bad)
        self.assertEqual(bad["status"], "FAIL")
        self.assertEqual(bad["n_male_nonpar_chrx_hets"], 1)
        self.assertEqual(bad["male_nonpar_chrx_hets"][0]["sample_id"], "GB-0370")

        # Reported vs genetic sex swap MUST fail
        sex_swap = pd.DataFrame(
            [{"sample_id": "SWAP1", "reported_sex": "M", "f_x": 0.05, "chrx_het_rate": 0.25}]
        )
        swap_res = qc.check_sex(sex_swap)
        self.assertEqual(swap_res["status"], "FAIL")
        self.assertEqual(swap_res["n_sex_mismatches"], 1)

    # ------------------------------------------------------------------
    # Gate 4: check-depth (including SHROOM3 c.-2G>C sentinel dropout)
    # ------------------------------------------------------------------
    def test_gate4_depth_and_shroom3_sentinel_dropout(self):
        exons = qc.load_11gene_cds_exons()
        self.assertGreaterEqual(len(exons), 100)
        self.assertEqual({e["gene"] for e in exons}, set(qc.CHD_11_GENES))

        # Per-sample synthetic table covering all 3 default sentinels cleanly
        rows_ok = []
        for sid in [f"S{i}" for i in range(10)]:
            rows_ok.append({"chrom": "chr4", "pos": 76436051, "sample_id": sid, "dp": 32, "gq": 99, "region_name": "SHROOM3_c.-2G>C"})
            rows_ok.append({"chrom": "chr4", "pos": 76436156, "sample_id": sid, "dp": 35, "gq": 99, "region_name": "SHROOM3_exon1"})
            rows_ok.append({"chrom": "chrX", "pos": 137567000, "sample_id": sid, "dp": 28, "gq": 90, "region_name": "ZIC3_exon1"})
        ok = qc.check_depth(pd.DataFrame(rows_ok))
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["n_sentinel_failures"], 0)

        # Drop DP at SHROOM3 c.-2G>C (chr4:76436051) below 15x in half the cohort
        rows_bad = list(rows_ok)
        for i in range(5):
            rows_bad[i * 3] = {
                "chrom": "chr4",
                "pos": 76436051,
                "sample_id": f"S{i}",
                "dp": 6,
                "gq": 12,
                "region_name": "SHROOM3_c.-2G>C",
            }
        bad = qc.check_depth(pd.DataFrame(rows_bad))
        self.assertEqual(bad["status"], "FAIL")
        self.assertGreaterEqual(bad["n_sentinel_failures"], 1)
        sent_map = {s["name"]: s for s in bad["sentinel_audit"]}
        self.assertEqual(sent_map["SHROOM3_c.-2G>C"]["status"], "FAIL")
        self.assertAlmostEqual(sent_map["SHROOM3_c.-2G>C"]["callable_frac"], 0.5)

    # ------------------------------------------------------------------
    # Gate 5: check-trios (Mendelian error rate + strict de novo QC)
    # ------------------------------------------------------------------
    def test_gate5_trios_mendelian_and_denovo_filters(self):
        # 199 clean Mendelian calls + 1 clean de novo (0.5% error rate -> PASS)
        rows = [
            {
                "trio_id": "T1",
                "variant_id": f"v{i}",
                "proband_gt": "0/1",
                "father_gt": "0/1",
                "mother_gt": "0/0",
                "proband_ab": 0.5,
                "proband_dp": 30,
                "proband_gq": 99,
                "father_dp": 30,
                "father_gq": 99,
                "father_ad_alt": 15,
                "mother_dp": 30,
                "mother_gq": 99,
                "mother_ad_alt": 0,
            }
            for i in range(199)
        ]
        # Clean de novo
        rows.append(
            {
                "trio_id": "T1",
                "variant_id": "DN_GOOD",
                "proband_gt": "0/1",
                "father_gt": "0/0",
                "mother_gt": "0/0",
                "proband_ab": 0.48,
                "proband_dp": 34,
                "proband_gq": 99,
                "father_dp": 32,
                "father_gq": 99,
                "father_ad_alt": 0,
                "mother_dp": 31,
                "mother_gq": 99,
                "mother_ad_alt": 0,
            }
        )
        ok = qc.check_trios(pd.DataFrame(rows))
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["n_denovo_pass"], 1)
        self.assertEqual(ok["n_denovo_fail"], 0)

        # Add low-AB + parent-alt-read artifact de novo (still check fail reasons)
        # Plus a second trio with 20% Mendelian error rate -> gate FAIL
        rows_bad = list(rows)
        rows_bad.append(
            {
                "trio_id": "T1",
                "variant_id": "DN_BAD_AB_PARENT",
                "proband_gt": "0/1",
                "father_gt": "0/0",
                "mother_gt": "0/0",
                "proband_ab": 0.14,
                "proband_dp": 28,
                "proband_gq": 40,
                "father_dp": 30,
                "father_gq": 99,
                "father_ad_alt": 3,
                "mother_dp": 30,
                "mother_gq": 99,
                "mother_ad_alt": 0,
            }
        )
        for j in range(10):
            rows_bad.append(
                {
                    "trio_id": "T_BAD",
                    "variant_id": f"m{j}",
                    "proband_gt": "1/1" if j < 2 else "0/1",
                    "father_gt": "0/0",
                    "mother_gt": "0/0" if j < 2 else "0/1",
                    "proband_ab": 0.5,
                    "proband_dp": 30,
                    "proband_gq": 99,
                    "father_dp": 30,
                    "father_gq": 99,
                    "father_ad_alt": 0,
                    "mother_dp": 30,
                    "mother_gq": 99,
                    "mother_ad_alt": 0,
                }
            )
        bad = qc.check_trios(pd.DataFrame(rows_bad))
        self.assertEqual(bad["status"], "FAIL")
        self.assertEqual(bad["n_failed_trios"], 1)
        self.assertEqual(bad["n_denovo_fail"], 1)
        reasons = bad["denovo_fail"][0]["fail_reasons"]
        self.assertTrue(any("proband_ab" in r for r in reasons))
        self.assertTrue(any("father_ad_alt" in r for r in reasons))

    # ------------------------------------------------------------------
    # Gate 6: check-wave-parity
    # ------------------------------------------------------------------
    def test_gate6_wave_parity_pass_and_batch_shift_fail(self):
        rng = np.random.default_rng(7)
        n = 200
        base_syn = rng.normal(24.0, 3.0, n)
        base_com = rng.normal(180.0, 12.0, n)
        df_ok = pd.DataFrame(
            {
                "sample_id": [f"W1_{i}" for i in range(n)] + [f"W2_{i}" for i in range(n)],
                "wave": ["wave1"] * n + ["wave2"] * n,
                "synonymous_count": np.concatenate([base_syn, base_syn + rng.normal(0.0, 0.2, n)]),
                "common_af01_count": np.concatenate([base_com, base_com + rng.normal(0.0, 0.5, n)]),
            }
        )
        ok = qc.check_wave_parity(df_ok)
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["synonymous"]["status"], "PASS")
        self.assertEqual(ok["common_af01"]["status"], "PASS")

        # Systematic Wave 2 shift in synonymous burden MUST fail parity gate
        df_shift = df_ok.copy()
        df_shift.loc[df_shift["wave"] == "wave2", "synonymous_count"] += 4.5
        bad = qc.check_wave_parity(df_shift)
        self.assertEqual(bad["status"], "FAIL")
        self.assertEqual(bad["synonymous"]["status"], "FAIL")
        self.assertGreater(abs(bad["synonymous"]["smd"]), 0.25)

    # ------------------------------------------------------------------
    # Gate 7: build-repeat-mask (hot windows capturing ROCK2 & ZIC3 loci)
    # ------------------------------------------------------------------
    def test_gate7_repeat_mask_captures_rock2_and_zic3_hot_windows(self):
        df = pd.DataFrame(
            [
                # ROCK2 intronic low-complexity cluster (11330731-11330772)
                {"chr": "chr2", "pos": 11330731, "gene": "ROCK2", "carrier_ids": "GB-0525,GB-0661"},
                {"chr": "chr2", "pos": 11330745, "gene": "ROCK2", "carrier_ids": "GB-0525,GB-0696"},
                {"chr": "chr2", "pos": 11330748, "gene": "ROCK2", "carrier_ids": "GB-0525,GB-0696"},
                {"chr": "chr2", "pos": 11330772, "gene": "ROCK2", "carrier_ids": "GB-0525"},
                # ZIC3 3'UTR cluster (GB-0370 / GB-0372: 137571013-137571062)
                {"chr": "chrX", "pos": 137571013, "gene": "ZIC3", "carrier_ids": "GB-0370,GB-0372"},
                {"chr": "chrX", "pos": 137571022, "gene": "ZIC3", "carrier_ids": "GB-0370,GB-0372"},
                {"chr": "chrX", "pos": 137571041, "gene": "ZIC3", "carrier_ids": "GB-0370,GB-0372"},
                {"chr": "chrX", "pos": 137571062, "gene": "ZIC3", "carrier_ids": "GB-0370,GB-0372"},
                # Non-shared isolated rare variants within 100 bp should NOT be flagged
                {"chr": "chr4", "pos": 76436100, "gene": "SHROOM3", "carrier_ids": "S1"},
                {"chr": "chr4", "pos": 76436140, "gene": "SHROOM3", "carrier_ids": "S2"},
                {"chr": "chr4", "pos": 76436180, "gene": "SHROOM3", "carrier_ids": "S3"},
            ]
        )
        hot = qc.detect_hot_windows(df, max_gap_bp=100, min_variants=3, min_shared_per_carrier=3)
        self.assertEqual(len(hot), 2)
        with tempfile.TemporaryDirectory() as td:
            out_bed = Path(td) / "mask.bed"
            merged = qc.merge_bed_intervals(hot)
            qc.write_bed(merged, out_bed)
            reloaded = qc.load_bed(out_bed, source="hot_window")
            self.assertEqual(len(reloaded), 2)
            self.assertEqual(len(qc.interval_overlaps_bed("chr2", 11330731, 11330772, reloaded)), 1)
            self.assertEqual(len(qc.interval_overlaps_bed("chrX", 137571013, 137571062, reloaded)), 1)
            self.assertEqual(len(qc.interval_overlaps_bed("chr4", 76436100, 76436180, reloaded)), 0)

    def test_cli_build_repeat_mask_end_to_end(self):
        with tempfile.TemporaryDirectory() as td:
            tsv = Path(td) / "vars.tsv"
            bed = Path(td) / "out.bed"
            rep = Path(td) / "report.json"
            pd.DataFrame(
                [
                    {"chr": "chr2", "pos": 11330731, "gene": "ROCK2", "carrier_ids": "C1"},
                    {"chr": "chr2", "pos": 11330750, "gene": "ROCK2", "carrier_ids": "C1"},
                    {"chr": "chr2", "pos": 11330772, "gene": "ROCK2", "carrier_ids": "C1"},
                    {"chr": "chrX", "pos": 137571013, "gene": "ZIC3", "carrier_ids": "GB-0370"},
                    {"chr": "chrX", "pos": 137571041, "gene": "ZIC3", "carrier_ids": "GB-0370"},
                    {"chr": "chrX", "pos": 137571062, "gene": "ZIC3", "carrier_ids": "GB-0370"},
                ]
            ).to_csv(tsv, sep="\t", index=False)
            rc = qc.main(
                [
                    "build-repeat-mask",
                    "--variants",
                    str(tsv),
                    "--out-bed",
                    str(bed),
                    "--out-json",
                    str(rep),
                ]
            )
            self.assertEqual(rc, 0)
            payload = json.loads(rep.read_text(encoding="utf-8"))
            self.assertTrue(payload["captures_rock2_11330731_772"])
            self.assertTrue(payload["captures_zic3_137571013_062"])


if __name__ == "__main__":
    unittest.main()
