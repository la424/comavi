"""Offline unit tests for COMAVI v9 monomer-only mode, metal detection, IDR motifs, and CLI."""

from __future__ import annotations

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from comavi.cli import main as cli_main
from comavi.features import annotate_variant_features, detect_metal_coordination
from comavi.monomer import fetch_alphafold_monomer, run_monomer_evaluation
from comavi.version import ENGINE_VERSION


def _write_zf_test_pdb(path: Path, *, include_zn: bool) -> None:
    """Build synthetic ZIC3-like ZF1 pocket (C253, C268, H281, H286) + core + IDR residue."""
    lines: list[str] = []
    serial = 1

    def add_atom(rec: str, aname: str, rname: str, ch: str, resseq: int, x: float, y: float, z: float, bfac: float, elem: str) -> None:
        nonlocal serial
        an = "ZN  " if elem == "ZN" else (f" {aname:<3s}" if len(aname) < 4 else aname)
        lines.append(
            f"{rec:<6s}{serial:5d} {an:4s} {rname:>3s} {ch:1s}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{bfac:6.2f}          {elem:>2s}  \n"
        )
        serial += 1

    # Disordered N-terminal IDR residue (pos 100, pLDDT 35.0)
    add_atom("ATOM", "CA", "SER", "A", 100, -30.0, 0.0, 0.0, 35.0, "C")

    # Tetrahedral C2H2 ZF1 around origin (0, 0, 0) at ~2.2 Å from center
    add_atom("ATOM", "CA", "CYS", "A", 253, 2.5, 2.5, 2.5, 94.3, "C")
    add_atom("ATOM", "SG", "CYS", "A", 253, 1.3, 1.3, 1.3, 94.3, "S")

    add_atom("ATOM", "CA", "CYS", "A", 268, 2.5, -2.5, -2.5, 93.1, "C")
    add_atom("ATOM", "SG", "CYS", "A", 268, 1.3, -1.3, -1.3, 93.1, "S")

    add_atom("ATOM", "CA", "HIS", "A", 281, -2.5, 2.5, -2.5, 94.6, "C")
    add_atom("ATOM", "NE2", "HIS", "A", 281, -1.25, 1.25, -1.25, 94.6, "N")

    add_atom("ATOM", "CA", "HIS", "A", 286, -2.5, -2.5, 2.5, 91.2, "C")
    add_atom("ATOM", "NE2", "HIS", "A", 286, -1.25, -1.25, 1.25, 91.2, "N")

    # Densely packed buried core around pos 300 (15 neighbors within 4.5 Å)
    add_atom("ATOM", "CA", "VAL", "A", 300, 20.0, 0.0, 0.0, 95.0, "C")
    for k in range(1, 16):
        rseq = 301 + k
        dx = ((k % 3) - 1) * 1.6
        dy = (((k // 3) % 3) - 1) * 1.6
        dz = (((k // 9) % 2) * 2 - 1) * 1.4
        add_atom("ATOM", "CA", "LEU", "A", rseq, 20.0 + dx, dy, dz, 92.0, "C")

    lines.append("TER\n")
    if include_zn:
        add_atom("HETATM", "ZN", "ZN", "Z", 501, 0.0, 0.0, 0.0, 96.0, "ZN")
        lines.append("TER\n")
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")


ZIC3_UNIPROT_FIXTURE = {
    "primaryAccession": "O60481",
    "features": [
        {
            "type": "Metal binding",
            "location": {"start": {"value": 253}, "end": {"value": 253}},
            "description": "Zinc 1",
            "ligand": {"name": "Zn(2+)"},
        },
        {
            "type": "Metal binding",
            "location": {"start": {"value": 281}, "end": {"value": 281}},
            "description": "Zinc 1",
            "ligand": {"name": "Zn(2+)"},
        },
        {
            "type": "Zinc finger",
            "location": {"start": {"value": 253}, "end": {"value": 286}},
            "description": "C2H2-type 1",
        },
        {
            "type": "Motif",
            "location": {"start": {"value": 282}, "end": {"value": 292}},
            "description": "Nuclear localization / nuclear export signal (NLS/NES)",
        },
        {
            "type": "Modified residue",
            "location": {"start": {"value": 100}, "end": {"value": 100}},
            "description": "Phosphoserine",
        },
        {
            "type": "Motif",
            "location": {"start": {"value": 96}, "end": {"value": 105}},
            "description": "Disordered regulatory SLiM",
        },
    ],
}


class TestMonomerAndFeatures(unittest.TestCase):
    def test_holo_zn_hetatm_detection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            holo = Path(tmp) / "zic3_holo.pdb"
            _write_zf_test_pdb(holo, include_zn=True)

            c253 = detect_metal_coordination(holo, "A", 253)
            self.assertTrue(c253.metal_coordinating)
            self.assertEqual(c253.flag_source, "hetatm_direct")
            self.assertEqual(c253.nearest_metal, "ZN")
            self.assertLessEqual(c253.nearest_metal_distance, 2.5)
            self.assertIn(
                "verify metal retention in FoldX (holo_zn); note neural backends strip HETATM ions.",
                c253.advisory or "",
            )

            distal = detect_metal_coordination(holo, "A", 300)
            self.assertFalse(distal.metal_coordinating)
            self.assertEqual(distal.coordination_shell, "distal")

    def test_apo_zic3_c253s_h281y_metal_and_h286r_idr_motifs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            apo = Path(tmp) / "zic3_apo.pdb"
            _write_zf_test_pdb(apo, include_zn=False)

            # Apo C253S -> both tetrahedral apo cluster AND UniProt metal binding
            ann_c253 = annotate_variant_features(
                position=253,
                structure=apo,
                chain_id="A",
                uniprot_id="O60481",
                plddt=94.3,
                offline=True,
                feature_json=ZIC3_UNIPROT_FIXTURE,
            )
            self.assertTrue(ann_c253.metal_coordinating)
            self.assertIn("apo_cys_his_cluster", ann_c253.metal_flag_source)
            self.assertIn("uniprot_metal_binding", ann_c253.metal_flag_source)
            self.assertIsNotNone(ann_c253.metal_advisory)
            self.assertIn(
                "apo FoldX and neural ΔΔG models may underestimate destabilization",
                ann_c253.metal_advisory,
            )

            # Apo H281Y -> flagged as metal coordinating
            ann_h281 = annotate_variant_features(
                position=281,
                structure=apo,
                chain_id="A",
                uniprot_id="O60481",
                plddt=94.6,
                offline=True,
                feature_json=ZIC3_UNIPROT_FIXTURE,
            )
            self.assertTrue(ann_h281.metal_coordinating)
            self.assertIn("apo_cys_his_cluster", ann_h281.metal_flag_source)

            # ZIC3 H286R -> overlaps NLS/NES motif advisory
            ann_h286 = annotate_variant_features(
                position=286,
                structure=apo,
                chain_id="A",
                uniprot_id="O60481",
                plddt=91.2,
                offline=True,
                feature_json=ZIC3_UNIPROT_FIXTURE,
            )
            self.assertTrue(any("NLS" in m["description"] for m in ann_h286.idr_functional_motifs))
            self.assertIsNotNone(ann_h286.idr_advisory)

            # Disordered pLDDT < 50 residue (pos 100) -> surfaces phosphoserine + SLiM motif
            ann_idr = annotate_variant_features(
                position=100,
                structure=apo,
                chain_id="A",
                uniprot_id="O60481",
                plddt=35.0,
                offline=True,
                feature_json=ZIC3_UNIPROT_FIXTURE,
            )
            self.assertEqual(len(ann_idr.idr_functional_motifs), 2)
            self.assertIn("Disordered region", ann_idr.idr_advisory or "")

    def test_monomer_evaluation_scope_guardrail_and_afdb_cache(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "zic3_apo.pdb"
            _write_zf_test_pdb(pdb, include_zn=False)
            out_dir = root / "out"

            # Verify AFDB offline cache resolution + SHA-256 logging
            afdb_cache = root / "afdb"
            afdb_cache.mkdir()
            (afdb_cache / "AF-O60481-F1.cif").write_text("data_cached\n", encoding="utf-8")
            fetched = fetch_alphafold_monomer("o60481", cache_dir=afdb_cache, offline=True)
            self.assertTrue(fetched.from_cache)
            self.assertEqual(len(fetched.sha256), 64)

            variants = [
                {"gene": "ZIC3", "ref_aa": "C", "position": 253, "alt_aa": "S"},
                {"gene": "ZIC3", "ref_aa": "V", "position": 300, "alt_aa": "W"},
                {"gene": "ZIC3", "ref_aa": "S", "position": 100, "alt_aa": "P"},
                {"gene": "ZIC3", "ref_aa": "P", "position": 0, "alt_aa": "A"},
            ]
            res = run_monomer_evaluation(
                variants,
                structure_path=pdb,
                uniprot_id="O60481",
                geometry_only=True,
                offline=True,
                feature_json=ZIC3_UNIPROT_FIXTURE,
                out_dir=out_dir,
            )

            self.assertEqual(res.evaluation_scope, "monomer_only")
            self.assertFalse(res.ppi_interfaces_evaluated)
            self.assertIn("NOT evaluated", res.scope_interpretation)
            self.assertTrue((out_dir / "monomer_results.json").is_file())
            self.assertTrue((out_dir / "monomer_results.csv").is_file())

            by_pos = {r.position: r for r in res.records}
            self.assertEqual(by_pos[253].gene, "zic3")
            self.assertTrue(by_pos[253].metal_coordinating)
            self.assertTrue(by_pos[300].evaluable)
            self.assertIn(by_pos[300].comavi_tier, ("Tier 1", "Tier 2"))
            # Disordered residue gated to Tier 4 but retains IDR motif flags
            self.assertFalse(by_pos[100].evaluable)
            self.assertEqual(by_pos[100].comavi_tier, "Tier 4")
            self.assertEqual(len(by_pos[100].idr_functional_motifs), 2)
            # Out-of-construct residue skipped cleanly
            self.assertEqual(by_pos[0].qc_construct_status, "out_of_construct")

    def test_cli_run_monomer_and_features_and_version(self) -> None:
        self.assertEqual(ENGINE_VERSION, "9.1.0b2")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "zic3_apo.pdb"
            _write_zf_test_pdb(pdb, include_zn=False)
            feat_json = root / "O60481.json"
            feat_json.write_text(json.dumps(ZIC3_UNIPROT_FIXTURE), encoding="utf-8")
            var_csv = root / "vars.csv"
            var_csv.write_text("gene,ref_aa,position,alt_aa\nZIC3,C,253,S\nZIC3,S,100,P\n", encoding="utf-8")
            out_dir = root / "cli_out"

            buf1 = io.StringIO()
            with redirect_stdout(buf1):
                rc1 = cli_main([
                    "run", "--mode", "monomer",
                    "--structure", str(pdb),
                    "--variants", str(var_csv),
                    "--uniprot", "O60481",
                    "--geometry-only", "--offline",
                    "--feature-json", str(feat_json),
                    "--out", str(out_dir),
                    "--json",
                ])
            self.assertEqual(rc1, 0)
            payload1 = json.loads(buf1.getvalue())
            self.assertEqual(payload1["evaluation_scope"], "monomer_only")
            self.assertFalse(payload1["ppi_interfaces_evaluated"])

            buf2 = io.StringIO()
            with redirect_stdout(buf2):
                rc2 = cli_main([
                    "features",
                    "--position", "253",
                    "--structure", str(pdb),
                    "--uniprot", "O60481",
                    "--plddt", "94.3",
                    "--offline",
                    "--feature-json", str(feat_json),
                    "--json",
                ])
            self.assertEqual(rc2, 0)
            payload2 = json.loads(buf2.getvalue())
            self.assertTrue(payload2["metal_coordinating"])

    def test_v7_monomer_scoring_grantham_parity(self) -> None:
        """Assert exact Grantham (53.75 divisor) score/tier parity with frozen COMAVI v7."""
        import sys
        import pandas as pd
        repo_root = str(Path(__file__).resolve().parents[2])
        if repo_root not in sys.path:
            sys.path.insert(0, repo_root)
        from scripts.comavi_v7.constants import get_grantham, grantham_severity
        from scripts.comavi_v7.mechanism import assign_tier, compute_disruption_score
        from comavi.monomer.pipeline import (
            _score_monomer_comavi,
            grantham_distance,
            substitution_severity,
        )

        cases = [
            # (ref, alt, monomer_contacts, burial, plddt)
            ("C", "W", 12, "buried_core", 94.0),       # high disruption + core -> Tier 1
            ("G", "V", 8, "partially_buried", 84.4),   # moderate disruption -> Tier 2
            ("V", "I", 6, "surface_exposed", 91.0),    # conservative surface -> Tier 4
            ("R", "P", 10, "partially_buried", 62.0),  # 50 <= pLDDT < 70 (0.7x)
            ("C", "S", 14, "buried_core", 41.5),       # pLDDT < 50 -> gated Tier 4
        ]
        for ref, alt, contacts, burial, plddt in cases:
            v7_gd = get_grantham(ref, alt)
            v9_gd = grantham_distance(ref, alt)
            self.assertEqual(v9_gd, float(v7_gd))

            v7_sev = grantham_severity(v7_gd)
            v9_sev = substitution_severity(v9_gd)
            self.assertAlmostEqual(v9_sev, v7_sev, places=8)

            v7_row = pd.Series(
                {
                    "substitution_severity": v7_sev,
                    "monomer_n_contacts": contacts,
                    "monomer_burial": burial,
                    "best_plddt": plddt,
                }
            )
            v7_out = compute_disruption_score(v7_row, partner_labels=[])
            v7_score = float(v7_out["comavi_score"])
            v7_disrupt = float(v7_out["contact_disruption"])
            v7_tier = assign_tier(v7_score) if plddt >= 50.0 else "Tier 4"

            v9_score, v9_tier, v9_disrupt, v9_eval = _score_monomer_comavi(
                contacts, burial, v9_gd, plddt
            )
            self.assertAlmostEqual(v9_disrupt, v7_disrupt, places=6)
            self.assertAlmostEqual(v9_score, v7_score, places=6)
            self.assertEqual(v9_tier, v7_tier)
            self.assertEqual(v9_eval, plddt >= 50.0)


    def test_parse_buildmodel_average_fxout_real_foldx51_no_pdb_suffix(self) -> None:
        """Regression test for FoldX 5.1 Average_*.fxout rows lacking a .pdb suffix."""
        from comavi.monomer.pipeline import _parse_buildmodel_average_fxout

        # Real FoldX 5.1 row: validation/zn_pilot/af3_outputs/foldx_work/arm2a/ZNF292_A_F4G/strip/Average_znf292_stripped_apo_Repair.fxout
        real_foldx51_fxout = (
            "FoldX 5.1 (2011)\n"
            "by the FoldX Consortium \n"
            "Jesper Borg, Frederic Rousseau, Joost Schymkowitz,\n"
            "Luis Serrano and Francois Stricher\n"
            "------------------------------------------------------\n"
            "\n"
            "PDB file analysed: batch\n"
            "Output type: BuildModel\n"
            "Pdb\tSD\ttotal energy\tBackbone Hbond\tSidechain Hbond\tVan der Waals\n"
            "znf292_stripped_apo_Repair_1\t0.0157476\t2.61849\t0.0680823\t0.0456917\t1.75101\n"
        )
        legacy_pdb_fxout = (
            "Pdb\tSD\ttotal energy\n"
            "monomer_Repair_1.pdb\t0.125\t1.842\n"
        )
        header_only_fxout = "Pdb\tSD\ttotal energy\n"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            p_real = root / "Average_znf292_stripped_apo_Repair.fxout"
            p_real.write_text(real_foldx51_fxout, encoding="utf-8")
            parsed = _parse_buildmodel_average_fxout(p_real)
            self.assertIsNotNone(parsed)
            total, sd = parsed
            self.assertAlmostEqual(total, 2.61849, places=5)
            self.assertAlmostEqual(sd, 0.0157476, places=7)

            p_legacy = root / "Average_legacy.fxout"
            p_legacy.write_text(legacy_pdb_fxout, encoding="utf-8")
            self.assertEqual(_parse_buildmodel_average_fxout(p_legacy), (1.842, 0.125))

            p_empty = root / "Average_empty.fxout"
            p_empty.write_text(header_only_fxout, encoding="utf-8")
            self.assertIsNone(_parse_buildmodel_average_fxout(p_empty))


if __name__ == "__main__":
    unittest.main()
