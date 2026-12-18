"""Offline unit tests for Workstream 1 controlled annotation-only IDR module."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

import build_chd_idr_annotations as idr  # noqa: E402


class TestChdIdrAnnotations(unittest.TestCase):
    def test_zero_disruption_or_pathogenicity_labels(self) -> None:
        forbidden = ("disrupt", "pathogen", "benign", "damag", "deleterious")
        combos = [
            (25.0, 0.85, 95.0, 92.0, True, True, True, "LOADED", True),
            (25.0, 0.85, 40.0, 40.0, False, False, False, "LOADED", False),
            (30.0, 0.20, 99.0, 99.0, True, True, True, "LOADED", True),
            (85.0, 0.10, 99.0, 99.0, True, True, True, "LOADED", True),
            (25.0, 0.85, 95.0, 50.0, False, True, None, "PENDING_MANUAL_DOWNLOAD", False),
        ]
        for args in combos:
            res = idr.evaluate_idr_gate(
                plddt=args[0],
                aiupred_score=args[1],
                gpn_idr_pct=args[2],
                phylop_idr_pct=args[3],
                in_am_island_primary=args[4],
                elm_human_instance_hit=args[5],
                psp_ltp_hit=args[6],
                psp_ltp_status=args[7],
                uniprot_nls_nes_hit=args[8],
            )
            lbl = res["idr_annotation_label"].lower()
            for bad in forbidden:
                self.assertNotIn(bad, lbl, f"Forbidden call string {bad!r} in {lbl!r}")

    def test_explicit_disorder_disagreement_never_overridden(self) -> None:
        # pLDDT < 50 but AIUPred < 0.50 -> must flag disagreement and NOT pass gate even with all 3 buckets!
        res = idr.evaluate_idr_gate(
            plddt=38.0,
            aiupred_score=0.31,
            gpn_idr_pct=98.0,
            phylop_idr_pct=97.0,
            in_am_island_primary=True,
            elm_human_instance_hit=True,
            psp_ltp_hit=True,
            psp_ltp_status="LOADED",
            uniprot_nls_nes_hit=True,
        )
        self.assertFalse(res["confirmed_disordered"])
        self.assertTrue(res["disorder_disagreement"])
        self.assertEqual(res["idr_annotation_label"], "not_confirmed_idr_disagreement")

        # pLDDT >= 50 but AIUPred >= 0.50 -> disagreement + ordered_excluded
        res2 = idr.evaluate_idr_gate(
            plddt=72.0,
            aiupred_score=0.68,
            gpn_idr_pct=95.0,
            phylop_idr_pct=95.0,
            in_am_island_primary=False,
            elm_human_instance_hit=False,
            psp_ltp_hit=None,
            psp_ltp_status="PENDING_MANUAL_DOWNLOAD",
            uniprot_nls_nes_hit=False,
        )
        self.assertFalse(res2["confirmed_disordered"])
        self.assertTrue(res2["disorder_disagreement"])
        self.assertEqual(res2["idr_annotation_label"], "ordered_excluded")

    def test_elm_strict_human_true_positive_filter(self) -> None:
        rows = [
            {"Accession": "ELMI1", "ELMType": "MOD", "ELMIdentifier": "MOD_GSK3_1", "Primary_Acc": "P35222", "Accessions": "P35222", "Start": "33", "End": "40", "References": "1", "PDB": "", "Organism": "Homo sapiens", "InstanceLogic": "true positive"},
            {"Accession": "ELMI2", "ELMType": "MOD", "ELMIdentifier": "MOD_CK1_4", "Primary_Acc": "P35222", "Accessions": "P35222", "Start": "41", "End": "47", "References": "2", "PDB": "", "Organism": "Mus musculus", "InstanceLogic": "true positive"},
            {"Accession": "ELMI3", "ELMType": "DOC", "ELMIdentifier": "DOC_MAPK", "Primary_Acc": "P35222", "Accessions": "P35222", "Start": "50", "End": "58", "References": "3", "PDB": "", "Organism": "Homo sapiens", "InstanceLogic": "false positive"},
            {"Accession": "ELMI4", "ELMType": "DOC", "ELMIdentifier": "DOC_WW", "Primary_Acc": "Q99999", "Accessions": "Q99999", "Start": "10", "End": "15", "References": "4", "PDB": "", "Organism": "Homo sapiens", "InstanceLogic": "true positive"},
        ]
        kept = idr.filter_elm_human_instances(rows, {"P35222"})
        self.assertEqual(len(kept), 1)
        self.assertEqual(kept[0]["accession"], "ELMI1")
        self.assertEqual((kept[0]["start"], kept[0]["end"]), (33, 40))

    def test_psp_strict_human_ltp_ge1_filter(self) -> None:
        # Synthetic PhosphoSitePlus fixture testing strict ORGANISM=='human' AND LT_LIT >= 1
        rows = [
            {"GENE": "SHROOM3", "ACC_ID": "Q8TF72", "MOD_RSD": "S120-p", "ORGANISM": "human", "LT_LIT": "3", "MS_LIT": "12"},
            {"GENE": "SHROOM3", "ACC_ID": "Q8TF72", "MOD_RSD": "S125-p", "ORGANISM": "human", "LT_LIT": "", "MS_LIT": "45"},  # HTP-only -> reject
            {"GENE": "SHROOM3", "ACC_ID": "Q8TF72", "MOD_RSD": "T130-p", "ORGANISM": "human", "LT_LIT": "0", "MS_LIT": "10"},  # LT_LIT=0 -> reject
            {"GENE": "Shroom3", "ACC_ID": "Q8TF72", "MOD_RSD": "S140-p", "ORGANISM": "mouse", "LT_LIT": "5", "MS_LIT": "2"},  # mouse -> reject
            {"GENE": "OTHER", "ACC_ID": "P00001", "MOD_RSD": "S50-p", "ORGANISM": "human", "LT_LIT": "4", "MS_LIT": "1"},    # other acc -> reject
        ]
        kept = idr.filter_psp_ltp_sites(rows, {"Q8TF72"})
        self.assertEqual(len(kept), 1)
        self.assertEqual(kept[0]["pos"], 120)
        self.assertEqual(kept[0]["lt_lit"], 3)

    def test_pending_psp_never_silently_promotes_elm_only(self) -> None:
        res = idr.evaluate_idr_gate(
            plddt=28.0,
            aiupred_score=0.77,
            gpn_idr_pct=94.0,
            phylop_idr_pct=50.0,
            in_am_island_primary=False,
            elm_human_instance_hit=True,
            psp_ltp_hit=None,
            psp_ltp_status="PENDING_MANUAL_DOWNLOAD",
            uniprot_nls_nes_hit=False,
        )
        self.assertEqual(res["B3_status"], "PARTIAL_NO_PSP")
        self.assertFalse(res["B3_motif_ptm_nls"])
        self.assertTrue(res["B3_pending_psp_upgrade"])
        self.assertEqual(res["n_buckets"], 1)
        self.assertEqual(res["idr_annotation_label"], "annotated_idr_below_gate")

    def test_prefixed_am_island_boundary_logic(self) -> None:
        # 20 residues: 1..15 are IDR (pLDDT=30), 16..20 are ordered (pLDDT=90, AM=0.95 — must NOT enter median or islands!)
        plddts = {i: (30.0 if i <= 15 else 90.0) for i in range(1, 21)}
        # IDR baseline AM = 0.10 (10 residues), plus 5-aa island at 6..10 with AM = 0.35 (median=0.10, +0.20=0.30, +0.25=0.35)
        ams = {i: 0.10 for i in range(1, 16)}
        for i in range(6, 11):
            ams[i] = 0.34  # >= 0.30 (+0.20) but < 0.35 (+0.25)
        for i in range(16, 21):
            ams[i] = 0.95
        med20, thr20, isl20 = idr.call_am_islands(ams, plddts, delta=0.20, min_len=5)
        med25, thr25, isl25 = idr.call_am_islands(ams, plddts, delta=0.25, min_len=5)
        self.assertAlmostEqual(med20, 0.10, places=5)
        self.assertAlmostEqual(thr20, 0.30, places=5)
        self.assertEqual(len(isl20), 1)
        self.assertEqual((isl20[0]["start"], isl20[0]["end"], isl20[0]["length"]), (6, 10, 5))
        self.assertEqual(len(isl25), 0)  # +0.25 sensitivity excludes 0.34

        # Short 4-aa run must NOT qualify as an island
        ams[10] = 0.10
        _, _, isl_short = idr.call_am_islands(ams, plddts, delta=0.20, min_len=5)
        self.assertEqual(len(isl_short), 0)


if __name__ == "__main__":
    unittest.main()
