"""Offline unit tests for COMAVI v9.1 multimer / PPI complex inspection, pipeline, CLI, and UI."""

from __future__ import annotations

import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import pandas as pd
from Bio.PDB import MMCIFIO, PDBParser

from comavi.cli import main as cli_main
from comavi.multimer import (
    MultimerRunConfig,
    extract_chain_subset_pdb,
    inspect_complex_structure,
    run_multimer_pipeline,
)
from comavi.summarize import MixedBackendError, collapse_variant_results
from comavi.ui import (
    build_3dmol_html,
    format_tab1_multimer_preview_dataframe,
    get_ui_app_path,
    is_streamlit_available,
    run_multimer_triage_for_ui,
)


def _write_synthetic_complex_pdb(path: Path, *, include_dna: bool = True, include_zn: bool = True) -> Path:
    """Create a synthetic multi-chain complex:
      - Chain A (target protein): CYS 253 (coordinates ZN 501 at 2.1 Å), LYS 405 (interfaces Chain B at 3.5 Å),
        SER 402 (core/non-interface), ALA 100 (disordered pLDDT 38.0).
      - Chain B (partner protein): ASP 50 & GLU 51 contacting A:405 within 3.5-4.2 Å.
      - Chain D (optional DNA): DA 1, DT 2 (excluded from PPI partners per ADR 0021).
      - Chain Z (optional metal HETATM): ZN 501 at 2.1 Å from A:253 SG.
    """

    lines: list[str] = []
    serial = 1

    def add_atom(
        rec: str,
        aname: str,
        rname: str,
        ch: str,
        resseq: int,
        x: float,
        y: float,
        z: float,
        bfac: float,
        elem: str,
    ) -> None:
        nonlocal serial
        an = f"{elem:<4s}" if (rec == "HETATM" and elem == "ZN") else (f" {aname:<3s}" if len(aname) < 4 else aname)
        lines.append(
            f"{rec:<6s}{serial:5d} {an:4s} {rname:>3s} {ch:1s}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{bfac:6.2f}          {elem:>2s}  "
        )
        serial += 1

    # Chain A: disordered residue 100
    add_atom("ATOM", "N", "ALA", "A", 100, -30.0, 0.0, 0.0, 38.0, "N")
    add_atom("ATOM", "CA", "ALA", "A", 100, -28.6, 0.0, 0.0, 38.0, "C")
    # Chain A: Zn-coordinating CYS 253
    add_atom("ATOM", "N", "CYS", "A", 253, -1.5, 0.0, 0.0, 92.4, "N")
    add_atom("ATOM", "CA", "CYS", "A", 253, 0.0, 0.0, 0.0, 92.4, "C")
    add_atom("ATOM", "CB", "CYS", "A", 253, 1.0, 1.0, 0.0, 92.4, "C")
    add_atom("ATOM", "SG", "CYS", "A", 253, 2.0, 0.0, 0.0, 92.4, "S")
    # Chain A: non-interface SER 402
    add_atom("ATOM", "N", "SER", "A", 402, 10.0, 0.0, 0.0, 88.0, "N")
    add_atom("ATOM", "CA", "SER", "A", 402, 11.4, 0.0, 0.0, 88.0, "C")
    add_atom("ATOM", "OG", "SER", "A", 402, 12.2, 1.2, 0.0, 88.0, "O")
    # Chain A: interface LYS 405
    add_atom("ATOM", "N", "LYS", "A", 405, 19.0, 0.0, 0.0, 90.5, "N")
    add_atom("ATOM", "CA", "LYS", "A", 405, 20.0, 0.0, 0.0, 90.5, "C")
    add_atom("ATOM", "NZ", "LYS", "A", 405, 21.5, 0.0, 0.0, 90.5, "N")
    lines.append("TER")

    # Chain B: partner contacting A:405
    add_atom("ATOM", "N", "ASP", "B", 50, 26.2, 0.0, 0.0, 89.0, "N")
    add_atom("ATOM", "CA", "ASP", "B", 50, 25.0, 0.0, 0.0, 89.0, "C")
    add_atom("ATOM", "OD1", "ASP", "B", 50, 24.8, 0.2, 0.0, 89.0, "O")  # 3.3 Å from A:405 NZ
    add_atom("ATOM", "N", "GLU", "B", 51, 26.0, 3.0, 0.0, 87.5, "N")
    add_atom("ATOM", "CA", "GLU", "B", 51, 25.0, 3.0, 0.0, 87.5, "C")
    add_atom("ATOM", "OE1", "GLU", "B", 51, 24.5, 2.5, 0.0, 87.5, "O")  # 3.9 Å from A:405 NZ
    lines.append("TER")

    if include_dna:
        add_atom("ATOM", "P", "DA", "D", 1, 0.0, 25.0, 0.0, 80.0, "P")
        add_atom("ATOM", "C1'", "DA", "D", 1, 1.2, 25.0, 0.0, 80.0, "C")
        add_atom("ATOM", "P", "DT", "D", 2, 0.0, 28.0, 0.0, 80.0, "P")
        add_atom("ATOM", "C1'", "DT", "D", 2, 1.2, 28.0, 0.0, 80.0, "C")
        lines.append("TER")

    if include_zn:
        add_atom("HETATM", "ZN", "ZN", "Z", 501, 4.1, 0.0, 0.0, 96.0, "ZN")  # 2.1 Å from A:253 SG
        lines.append("TER")

    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _pdb_to_cif(pdb_path: Path, cif_path: Path) -> Path:
    struct = PDBParser(QUIET=True).get_structure("syn", str(pdb_path))
    io_w = MMCIFIO()
    io_w.set_structure(struct)
    io_w.save(str(cif_path))
    return cif_path


def _write_interaction_fxout(path: Path, interaction_energy: float, vdw_clash: float) -> Path:
    text = (
        "FoldX 5.1\n"
        "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\t"
        "Interaction Energy\tBackbone Hbond\tVan der Waals clashes\n"
        f"complex.pdb\tA\tB\t999.9\t12.0\t{interaction_energy:.4f}\t-1.0\t{vdw_clash:.4f}\n"
    )
    path.write_text(text, encoding="utf-8")
    return path


class TestMultimerInspectAndPipeline(unittest.TestCase):
    """Offline tests for COMAVI v9.1 multimer inspection, 3-axis pipeline, summarize, 3Dmol, CLI & UI."""

    def test_inspect_complex_pdb_and_cif_chains_dna_and_metals(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_synthetic_complex_pdb(root / "complex.pdb", include_dna=True, include_zn=True)
            cif = _pdb_to_cif(pdb, root / "complex.cif")

            for struct_p, expected_fmt in ((pdb, "pdb"), (cif, "cif")):
                insp = inspect_complex_structure(struct_p)
                self.assertEqual(insp.format, expected_fmt)
                self.assertEqual(insp.protein_chains, ("A", "B"))
                self.assertEqual(insp.nucleic_acid_chains, ("D",))
                self.assertEqual(len(insp.metal_ions), 1)
                self.assertEqual(insp.metal_ions[0].element, "ZN")
                self.assertTrue(any("Nucleic acid" in w for w in insp.warnings))

                by_ch = {c.chain_id: c for c in insp.chains}
                self.assertTrue(by_ch["A"].ppi_selectable)
                self.assertTrue(by_ch["B"].ppi_selectable)
                self.assertFalse(by_ch["D"].ppi_selectable)
                self.assertEqual(by_ch["A"].resseq_min, 100)
                self.assertEqual(by_ch["A"].resseq_max, 405)

            # extract_chain_subset_pdb with keep_metals=False vs keep_metals=True
            sub_apo = extract_chain_subset_pdb(cif, ["A", "B"], root / "sub_apo.pdb", keep_metals=False)
            sub_holo = extract_chain_subset_pdb(cif, ["A", "B"], root / "sub_holo.pdb", keep_metals=True)
            self.assertNotIn("HETATM", sub_apo.read_text(encoding="utf-8"))
            holo_txt = sub_holo.read_text(encoding="utf-8")
            self.assertIn("HETATM", holo_txt)
            self.assertIn("ZN", holo_txt)

    def test_multimer_geometry_only_interface_and_summarize_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cif = _pdb_to_cif(_write_synthetic_complex_pdb(root / "complex.pdb"), root / "complex.cif")

            cfg = MultimerRunConfig(
                structure_path=cif,
                target_chain="A",
                partner_chains=["B"],
                variants="K405E, S402P, C253S, A100V",
                gene="ZIC3",
                backend_name="geometry_only",
                offline=True,
            )
            res = run_multimer_pipeline(cfg)
            self.assertEqual(res.evaluation_scope, "multimer_complex")
            self.assertTrue(res.ppi_interfaces_evaluated)
            self.assertFalse(res.isds_v1_eligible)
            self.assertIn("A", res.interface_residues_by_chain)
            self.assertIn(405, res.interface_residues_by_chain["A"])
            self.assertIn("B", res.interface_residues_by_chain)

            by_v = {r.variant: r for r in res.records}
            self.assertTrue(by_v["K405E"].is_interface)
            self.assertGreaterEqual(by_v["K405E"].inter_contacts, 2)
            self.assertIsNotNone(by_v["K405E"].min_partner_dist_A)
            self.assertLessEqual(by_v["K405E"].min_partner_dist_A, 4.0)
            self.assertEqual(by_v["K405E"].mechanism_call, "geometry_triage_only")
            self.assertFalse(by_v["S402P"].is_interface)
            self.assertTrue(by_v["C253S"].metal_coordinating)
            self.assertEqual(by_v["C253S"].metal_flag_source, "hetatm_direct")
            self.assertFalse(by_v["A100V"].evaluable)  # pLDDT 38 < 50

            # Reject nucleic acid chain as PPI partner
            with self.assertRaises(ValueError):
                run_multimer_pipeline(
                    MultimerRunConfig(
                        structure_path=cif,
                        target_chain="A",
                        partner_chains=["D"],
                        variants="K405E",
                        offline=True,
                    )
                )

            # Round-trip CSV into collapse_variant_results
            out_csv = res.write_csv(root / "mm_geo.csv")
            df_in = pd.read_csv(out_csv)
            collapsed = collapse_variant_results(df_in, qc_strict=True)
            self.assertEqual(len(collapsed), 4)
            self.assertEqual(collapsed.iloc[0]["energy_backend"], "geometry_only")
            self.assertFalse(bool(collapsed.iloc[0]["isds_v1_eligible"]))
            self.assertTrue(collapsed["clean_max_isds_v1"].isna().all())

    def test_multimer_mocked_stab_ddg_and_foldx51_and_mixed_backend_firewall(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = _write_synthetic_complex_pdb(root / "complex.pdb")

            # 1. Mocked stab_ddg (ADR 0023 uniform 2x scale k=0.50)
            def _mock_stab(**kw):
                return {
                    "zic3_K405E": {
                        "raw_ddg_monomer": 0.15,
                        "raw_ddg_complex_folding": 0.40,
                        "raw_ddg_complex_folding_sd": 0.05,
                        "raw_ddg_binding": 1.35,  # calibrated = 2.70 >= 2.0 -> monomer_silent_ppi_disruption
                        "raw_ddg_binding_sd": 0.08,
                    },
                    "zic3_C253S": {
                        "raw_ddg_monomer": 1.60,  # calibrated = 3.20 >= 2.5 -> folding_destabilization
                        "raw_ddg_complex_folding": 1.75,
                        "raw_ddg_complex_folding_sd": 0.06,
                        "raw_ddg_binding": 0.10,
                        "raw_ddg_binding_sd": 0.04,
                    },
                }

            res_stab = run_multimer_pipeline(
                MultimerRunConfig(
                    structure_path=pdb,
                    target_chain="A",
                    partner_chains=["B"],
                    variants=["K405E", "C253S"],
                    gene="ZIC3",
                    backend_name="stab_ddg",
                    offline=True,
                    stab_ddg_runner=_mock_stab,
                )
            )
            self.assertEqual(res_stab.calibration_mode, "uniform_2x_adr0023")
            self.assertFalse(res_stab.isds_v1_eligible)
            self.assertTrue(any("metal" in a.lower() for a in res_stab.advisories))

            by_s = {r.variant: r for r in res_stab.records}
            self.assertAlmostEqual(by_s["K405E"].raw_ddg_binding, 1.35, places=4)
            self.assertAlmostEqual(by_s["K405E"].calibrated_ddg_binding, 2.70, places=4)
            self.assertAlmostEqual(by_s["K405E"].ddg_binding, 2.70, places=4)
            self.assertEqual(by_s["K405E"].mechanism_call, "monomer_silent_ppi_disruption")
            self.assertIn("co-IP", by_s["K405E"].scope_interpretation)
            self.assertEqual(by_s["C253S"].mechanism_call, "folding_destabilization")
            self.assertIn("VAMP-seq", by_s["C253S"].scope_interpretation)

            # 2. Mocked foldx51 apo (clean Interaction_*_AC.fxout -> isds_v1_eligible=True)
            wt_clean = _write_interaction_fxout(root / "Interaction_wt_clean_AC.fxout", -14.2, 2.1)
            mut_clean = _write_interaction_fxout(root / "Interaction_mut_clean_AC.fxout", -11.5, 2.3)

            def _mock_fx_apo(**kw):
                return {
                    "zic3_K405E": {
                        "monomer_ddg": 0.25,
                        "monomer_sd": 0.05,
                        "complex_fold_ddg": 0.60,
                        "complex_fold_sd": 0.10,
                        "interaction_fxout_wt": wt_clean,
                        "interaction_fxout_mut": mut_clean,
                        "binding_sd": 0.15,
                    }
                }

            res_fx_apo = run_multimer_pipeline(
                MultimerRunConfig(
                    structure_path=pdb,
                    target_chain="A",
                    partner_chains=["B"],
                    variants=["K405E"],
                    gene="ZIC3",
                    backend_name="foldx51",
                    cofactor_mode="apo",
                    offline=True,
                    foldx_runner=_mock_fx_apo,
                )
            )
            self.assertTrue(res_fx_apo.isds_v1_eligible)
            r_apo = res_fx_apo.records[0]
            self.assertTrue(r_apo.qc_wt_clash_pass)
            self.assertAlmostEqual(r_apo.ddg_binding, 2.70, places=2)
            self.assertEqual(r_apo.mechanism_call, "monomer_silent_ppi_disruption")

            # 3. Mocked foldx51 holo_zn (ADR 0022: isds_v1_eligible=False + pcov advisory + WT clash gate)
            wt_clash = _write_interaction_fxout(root / "Interaction_wt_clash_AC.fxout", 150.0, 120.0)

            def _mock_fx_holo(**kw):
                return {
                    "zic3_C253S": {
                        "monomer_ddg": 6.72,
                        "monomer_sd": 0.12,
                        "complex_fold_ddg": 6.80,
                        "complex_fold_sd": 0.14,
                        "interaction_fxout_wt": wt_clash,
                        "binding_ddg": -18.5,
                        "binding_sd": 0.20,
                        "partial_covalent_bonds": 3.45,
                        "holo_zn_passed": True,
                    }
                }

            res_fx_holo = run_multimer_pipeline(
                MultimerRunConfig(
                    structure_path=pdb,
                    target_chain="A",
                    partner_chains=["B"],
                    variants=["C253S"],
                    gene="ZIC3",
                    backend_name="foldx51",
                    cofactor_mode="holo_zn",
                    offline=True,
                    foldx_runner=_mock_fx_holo,
                )
            )
            self.assertFalse(res_fx_holo.isds_v1_eligible)
            r_holo = res_fx_holo.records[0]
            self.assertFalse(r_holo.qc_wt_clash_pass)
            self.assertIsNone(r_holo.ddg_binding)  # excluded by WT inter-chain clash fail
            self.assertAlmostEqual(r_holo.ddg_monomer, 6.72, places=2)
            self.assertIn("wt_clash_fail", r_holo.qc_flags)
            self.assertTrue(any("metal_pcov_overscale_advisory" in a for a in r_holo.advisories))

            # 4. Combining stab_ddg + foldx51 multimer CSVs triggers MixedBackendError in comavi summarize
            mixed_df = pd.concat([res_stab.to_dataframe(), res_fx_apo.to_dataframe()], ignore_index=True)
            with self.assertRaises(MixedBackendError):
                collapse_variant_results(mixed_df, qc_strict=True)

    def test_3dmol_multichain_interface_cli_and_ui_multimer_toggle(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_synthetic_complex_pdb(Path(tmp) / "complex.pdb")
            ui_res = run_multimer_triage_for_ui(
                structure_path=pdb,
                target_chain="A",
                partner_chains=["B"],
                variants_text="K405E, C253S",
                gene_name="ZIC3",
                backend_name="geometry_only",
                offline=True,
            )
            self.assertEqual(ui_res["evaluation_scope"], "multimer_complex")
            self.assertTrue(ui_res["ppi_interfaces_evaluated"])
            self.assertEqual(ui_res["kpi"]["n_interface"], 1)
            self.assertEqual(ui_res["kpi"]["n_metal"], 1)
            prev_df = format_tab1_multimer_preview_dataframe(ui_res["records"], backend_name="geometry_only")
            self.assertEqual(prev_df.columns[0], "variant_id")
            self.assertIn("is_interface", prev_df.columns)

            # Multi-chain 3Dmol HTML: distinct chain palette, cyan interface sticks, Zoom to PPI interface button
            html = build_3dmol_html(
                ui_res["structure_text"],
                fmt=ui_res["structure_fmt"],
                chain_id="A",
                partner_chains=["B"],
                highlight_residues=ui_res["highlight_residues"],
                interface_residues=ui_res["interface_residues_by_chain"],
                color_by="chain",
            )
            self.assertIn("Zoom to PPI interface", html)
            self.assertIn("#3B82F6", html)  # target chain steel blue
            self.assertIn("#10B981", html)  # partner chain emerald
            self.assertIn("#06B6D4", html)  # cyan interface sticks
            self.assertIn("#DC2626", html)  # crimson mutation highlights
            self.assertIn("#D97706", html)  # gold metal spheres

        # CLI `comavi multimer --help` exits cleanly
        buf = io.StringIO()
        with redirect_stdout(buf):
            with self.assertRaises(SystemExit) as cm:
                cli_main(["multimer", "--help"])
        self.assertEqual(cm.exception.code, 0)
        self.assertIn("--partner-chains", buf.getvalue())
        self.assertIn("--cofactor-mode", buf.getvalue())

        # Streamlit AppTest: all 4 tabs AND switching Tab 1 to Multimer mode render with 0 exceptions
        if is_streamlit_available():
            from streamlit.testing.v1 import AppTest

            at = AppTest.from_file(str(get_ui_app_path())).run(timeout=20)
            self.assertEqual(len(at.exception), 0, f"Initial AppTest exception: {at.exception}")
            self.assertEqual(len(at.tabs), 4)
            at.radio(key="comavi_tab1_mode").set_value("multimer").run(timeout=20)
            self.assertEqual(len(at.exception), 0, f"Multimer toggle AppTest exception: {at.exception}")


if __name__ == "__main__":
    unittest.main()
