"""Offline unit tests for COMAVI v9 automated biophysical QC gates."""

from __future__ import annotations

import math
import tempfile
import unittest
from pathlib import Path

from comavi.qc import (
    QCThresholds,
    check_bfactor_plddt,
    check_construct_and_wt,
    check_replicate_ci,
    check_wt_clash,
    normalize_gene_key,
    normalize_gene_mapping,
)


def _write_minimal_pdb(path: Path, residues: list[tuple[int, str, float]]) -> None:
    lines = []
    serial = 1
    for idx, (resseq, resname, bfac) in enumerate(residues):
        x = float(idx) * 3.8
        lines.append(
            f"ATOM  {serial:5d}  CA  {resname:>3s} A{resseq:4d}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{bfac:6.2f}           C  \n"
        )
        serial += 1
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")


def _write_minimal_cif(path: Path, residues: list[tuple[int, str, float]]) -> None:
    header = (
        "data_test\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_comp_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.auth_atom_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
    )
    rows = []
    for idx, (resseq, resname, bfac) in enumerate(residues, start=1):
        x = float(idx - 1) * 3.8
        rows.append(
            f"ATOM {idx} C CA . {resname} A 1 {resseq} ? {x:.3f} 0.000 0.000 1.00 {bfac:.2f} "
            f"{resseq} {resname} A CA 1\n"
        )
    path.write_text(header + "".join(rows), encoding="utf-8")


class TestQCGates(unittest.TestCase):
    def test_wt_clash_shroom3_rock2_fail_excludes_binding_only(self) -> None:
        res = check_wt_clash(2607.92)
        self.assertEqual(res.status, "fail")
        self.assertFalse(res.passed)
        self.assertEqual(res.excluded_axes, ("protein_protein_binding",))
        self.assertIn("monomer_folding", res.retained_axes)
        self.assertIn("complex_folding", res.retained_axes)

    def test_wt_clash_shroom3_cdh2_cyto_warn_retains_axes_with_advisory(self) -> None:
        res = check_wt_clash(27.22, wt_vdw_clash=32.82)
        self.assertEqual(res.status, "warn")
        self.assertTrue(res.passed)
        self.assertEqual(res.excluded_axes, ())
        self.assertIn("protein_protein_binding", res.retained_axes)
        self.assertIsNotNone(res.advisory)
        self.assertIn("clash-relief", res.advisory.lower())

    def test_wt_clash_clean_pass(self) -> None:
        res = check_wt_clash(-14.2, wt_vdw_clash=4.5)
        self.assertEqual(res.status, "pass")
        self.assertTrue(res.passed)
        self.assertIsNone(res.advisory)

    def test_replicate_ci_rock2_t367m_fails_and_shroom3_g35v_passes(self) -> None:
        rock2 = check_replicate_ci(-24.17, 27.54)
        self.assertEqual(rock2.status, "fail")
        self.assertFalse(rock2.passed)

        g35v = check_replicate_ci(5.36, 0.09)
        self.assertEqual(g35v.status, "pass")
        self.assertTrue(g35v.passed)

        # Raw replicate list + NaN safety
        rep_ok = check_replicate_ci([5.28, 5.36, 5.44])
        self.assertTrue(rep_ok.passed)
        rep_nan = check_replicate_ci([5.28, math.nan, 5.44])
        self.assertFalse(rep_nan.passed)
        self.assertFalse(check_replicate_ci(None).passed)

    def test_construct_and_wt_out_of_construct_missing_and_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "zic3_mini.pdb"
            _write_minimal_pdb(
                pdb,
                [
                    (440, "ALA", 88.5),
                    (442, "THR", 91.2),  # T442 (e.g., ZIC3 P442H WT mismatch)
                    (443, "GLY", 84.0),
                ],
            )
            # CDH2 N-terminal mapped position <= 0
            out0 = check_construct_and_wt(pdb, "A", 0, "A")
            self.assertEqual(out0.status, "out_of_construct")
            self.assertFalse(out0.passed)

            out_neg = check_construct_and_wt(pdb, "A", -15, "N")
            self.assertEqual(out_neg.status, "out_of_construct")

            # Unresolved gap inside construct (441)
            gap = check_construct_and_wt(pdb, "A", 441, "VAL")
            self.assertEqual(gap.status, "missing_residue")

            # ZIC3 P442H mismatch (expects P, observed T)
            mm = check_construct_and_wt(pdb, "A", 442, "P")
            self.assertEqual(mm.status, "wt_residue_mismatch")
            self.assertEqual(mm.details["observed_wt_aa"], "T")

            # Exact match
            ok = check_construct_and_wt(pdb, "A", 442, "T")
            self.assertEqual(ok.status, "ok")
            self.assertTrue(ok.passed)

    def test_bfactor_plddt_zeroed_pdb_and_sibling_cif_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "shroom3_cdh2_cyto.pdb"
            _write_minimal_pdb(pdb, [(10, "ALA", 0.0), (11, "GLY", 0.0), (12, "VAL", 0.0)])

            # Without sibling .cif -> fail
            res_fail = check_bfactor_plddt(pdb, "A", is_alphafold=True)
            self.assertEqual(res_fail.status, "fail")
            self.assertFalse(res_fail.passed)
            self.assertEqual(res_fail.details["plddt_source"], "unavailable_zeroed_or_constant")

            # Add sibling .cif with varying pLDDT -> warn & recover
            cif = Path(tmp) / "shroom3_cdh2_cyto.cif"
            _write_minimal_cif(cif, [(10, "ALA", 38.5), (11, "GLY", 72.4), (12, "VAL", 89.1)])
            res_fb = check_bfactor_plddt(pdb, "A", is_alphafold=True)
            self.assertEqual(res_fb.status, "warn")
            self.assertTrue(res_fb.passed)
            self.assertEqual(res_fb.details["plddt_source"], "sibling_cif_fallback")
            self.assertAlmostEqual(res_fb.details["plddt_by_position"][12], 89.1, places=1)

    def test_gene_key_normalization_case_insensitive(self) -> None:
        self.assertEqual(normalize_gene_key("  SHROOM3 "), "shroom3")
        m = normalize_gene_mapping({"ZIC3": 1, "Shroom3": 2, "kpna6": 3})
        self.assertEqual(m, {"zic3": 1, "shroom3": 2, "kpna6": 3})
        self.assertEqual(QCThresholds().plddt_gate, 50.0)


if __name__ == "__main__":
    unittest.main()
