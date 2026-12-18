"""Synthetic-JSON unit tests for scripts/evaluate_chd_wave2_af3_domains.py (OSF Endpoint E5)."""

from __future__ import annotations

import csv
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import evaluate_chd_wave2_af3_domains as ev  # noqa: E402


def _make_full_data(chain_lengths: list[tuple[str, int]], inter_protein_pae: float, ion_pae: float = 0.8):
    tchains = []
    tres = []
    tplddt = []
    for cid, length in chain_lengths:
        for r in range(1, length + 1):
            tchains.append(cid)
            tres.append(r)
            tplddt.append(91.5 if length > 1 else 99.0)
    n = len(tchains)
    pae = [[0.5 for _ in range(n)] for _ in range(n)]
    # Mark polymer chains (>=10 tokens) vs single-token ions
    counts = {cid: length for cid, length in chain_lengths}
    for i in range(n):
        for j in range(n):
            if tchains[i] == tchains[j]:
                pae[i][j] = 0.9
            elif counts[tchains[i]] == 1 or counts[tchains[j]] == 1:
                pae[i][j] = ion_pae
            else:
                pae[i][j] = inter_protein_pae
    return {
        "token_chain_ids": tchains,
        "token_res_ids": tres,
        "token_plddts": tplddt,
        "pae": pae,
    }


class TestWave2AF3DomainGate(unittest.TestCase):
    def test_e5_gate_exact_thresholds_and_clash_blocker(self):
        v_pass, reasons_pass = ev.evaluate_e5_gate(0.55, 0.55, 4.99, 0.0)
        self.assertEqual(v_pass, "ADOPT")
        self.assertEqual(reasons_pass, [])

        v_low_iptm, _ = ev.evaluate_e5_gate(0.54, 0.54, 2.1, 0.0)
        self.assertEqual(v_low_iptm, "GATE_OUT")

        v_high_pae, _ = ev.evaluate_e5_gate(0.72, 0.72, 5.0, 0.0)
        self.assertEqual(v_high_pae, "GATE_OUT")

        v_clash, _ = ev.evaluate_e5_gate(0.75, 0.75, 2.0, 1.0)
        self.assertEqual(v_clash, "GATE_OUT")

    def test_zip_holo_zn_ion_cannot_mask_bad_protein_interface(self):
        """A ZN ion with PAE 0.8 A and chain_pair_iptm 0.88 must NOT rescue a bad protein-protein dock."""
        with tempfile.TemporaryDirectory() as td:
            zpath = Path(td) / "fold_zic3_zf_gli3_zf_holo10zn.zip"
            summary = {
                "chain_ids": ["A", "B", "C"],
                "chain_ptm": [0.78, 0.76, None],
                "chain_pair_iptm": [
                    [0.78, 0.28, 0.88],
                    [0.28, 0.76, 0.85],
                    [0.88, 0.85, None],
                ],
                "chain_pair_pae_min": [
                    [0.7, 12.4, 0.8],
                    [12.9, 0.7, 0.9],
                    [0.8, 0.9, 0.5],
                ],
                "iptm": 0.62,  # inflated by ZN ion in synthetic example
                "ptm": 0.55,
                "ranking_score": 0.61,
                "fraction_disordered": 0.04,
                "has_clash": 0.0,
            }
            full_data = _make_full_data([("A", 12), ("B", 12), ("C", 1)], inter_protein_pae=12.4, ion_pae=0.8)
            with zipfile.ZipFile(zpath, "w") as zf:
                zf.writestr(
                    "fold_zic3_zf_gli3_zf_holo10zn_summary_confidences_0.json",
                    json.dumps(summary),
                )
                zf.writestr(
                    "fold_zic3_zf_gli3_zf_holo10zn_full_data_0.json",
                    json.dumps(full_data),
                )

            rows = ev.scan_af3_directory(Path(td))
            self.assertEqual(len(rows), 1)
            r = rows[0]
            self.assertEqual(r["e5_verdict"], "GATE_OUT")
            self.assertAlmostEqual(r["protein_pair_iptm"], 0.28)
            self.assertAlmostEqual(r["pae_min_angstrom"], 12.4)
            self.assertIn("iptm=0.28<0.55", r["gate_reasons"])
            self.assertIn("pae_min=12.4>=5.0", r["gate_reasons"])

    def test_unpacked_adopt_and_key_site_offset_plddt_and_cli_csv(self):
        """Clean DVL2 DEP + VANGL2 dock adopts under E5 and maps D441Y via +413 offset (local res 28)."""
        with tempfile.TemporaryDirectory() as td:
            job_dir = Path(td) / "fold_dvl2_dep_vangl2_cterm"
            job_dir.mkdir()
            summary = {
                "chain_ids": ["A", "B"],
                "chain_ptm": [0.88, 0.81],
                "chain_pair_iptm": [[0.88, 0.67], [0.67, 0.81]],
                "chain_pair_pae_min": [[0.7, 2.35], [2.41, 0.7]],
                "iptm": 0.67,
                "ptm": 0.74,
                "ranking_score": 0.70,
                "fraction_disordered": 0.08,
                "has_clash": 0.0,
            }
            # Chain A has >= 30 residues so local res 28 (UniProt DVL2 D441, offset +413) exists
            full_data = _make_full_data([("A", 35), ("B", 20)], inter_protein_pae=2.35)
            # Set local residue 28 (index 27) on chain A to distinct pLDDT 96.4
            full_data["token_plddts"][27] = 96.4

            (job_dir / "fold_dvl2_dep_vangl2_cterm_summary_confidences_0.json").write_text(
                json.dumps(summary), encoding="utf-8"
            )
            (job_dir / "fold_dvl2_dep_vangl2_cterm_full_data_0.json").write_text(
                json.dumps(full_data), encoding="utf-8"
            )

            out_csv = Path(td) / "gate.csv"
            rc = ev.main(["--af3-dir", str(td), "--out-csv", str(out_csv)])
            self.assertEqual(rc, 0)
            with open(out_csv, "r", encoding="utf-8") as fh:
                recs = list(csv.DictReader(fh))
            self.assertEqual(len(recs), 1)
            self.assertEqual(recs[0]["e5_verdict"], "ADOPT")
            self.assertEqual(recs[0]["gate_reasons"], "PASS_ALL_E5")
            key_plddts = json.loads(recs[0]["key_site_plddts"])
            self.assertAlmostEqual(key_plddts["DVL2_D441Y"], 96.4)
            self.assertAlmostEqual(key_plddts["DVL2_R415Q"], 91.5)


if __name__ == "__main__":
    unittest.main()
