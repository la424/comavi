"""Offline unit tests for ADR-0022 Zn pilot harness, PDB ZN-stripping, gates, and frozen CSV schemas."""
from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import pathlib
import tempfile
import unittest

import pandas as pd

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
PILOT_DIR = REPO_ROOT / "validation" / "zn_pilot"


def _load_run_zn_pilot():
    spec = importlib.util.spec_from_file_location("run_zn_pilot", PILOT_DIR / "run_zn_pilot.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ZNP = _load_run_zn_pilot()


class TestZnStripping(unittest.TestCase):
    def test_strip_zn_preserves_protein_atoms_and_removes_zn_records(self) -> None:
        sample_holo = (
            "ATOM      1  N   CYS A 253       1.000   2.000   3.000  1.00 94.27           N  \n"
            "ATOM      2  CA  CYS A 253       2.450   2.000   3.000  1.00 94.27           C  \n"
            "ATOM      3  SG  CYS A 253       3.100   3.500   3.000  1.00 94.27           S  \n"
            "TER       4      CYS A 253\n"
            "HETATM    5 ZN    ZN Z 501       4.500   4.800   3.000  1.00 95.00          ZN  \n"
            "TER       6       ZN Z 501\n"
            "HETATM    7 ZN    ZN Y 502      14.500  14.800  13.000  1.00 95.00          ZN  \n"
            "TER       8       ZN Y 502\n"
            "END\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            tdir = pathlib.Path(tmp)
            holo_p = tdir / "holo.pdb"
            apo_p = tdir / "stripped_apo.pdb"
            holo_p.write_text(sample_holo, encoding="utf-8")

            report = ZNP.strip_zn_from_pdb(holo_p, apo_p)
            self.assertEqual(report["removed_zn_hetatm"], 2)
            self.assertEqual(report["removed_zn_ter"], 2)
            self.assertEqual(report["retained_atom_lines"], 3)

            stripped_lines = apo_p.read_text(encoding="utf-8").splitlines()
            orig_atom_lines = [l for l in sample_holo.splitlines() if l.startswith("ATOM")]
            new_atom_lines = [l for l in stripped_lines if l.startswith("ATOM")]
            self.assertEqual(orig_atom_lines, new_atom_lines)
            self.assertFalse(any("ZN" in l for l in stripped_lines))
            self.assertEqual(stripped_lines[-1], "END")

    def test_prepare_crystal_2ocj_holo_and_stripped_apo(self) -> None:
        pdb_2ocj = PILOT_DIR / "structures" / "2OCJ.pdb"
        self.assertTrue(pdb_2ocj.is_file(), "Expected structures/2OCJ.pdb to be present")
        with tempfile.TemporaryDirectory() as tmp:
            holo_p, strip_p, n_zn = ZNP.prepare_crystal_holo_and_stripped(pdb_2ocj, pathlib.Path(tmp), chain_id="A")
            self.assertEqual(n_zn, 1)
            holo_txt = holo_p.read_text(encoding="utf-8").splitlines()
            strip_txt = strip_p.read_text(encoding="utf-8").splitlines()
            self.assertEqual(
                [l for l in holo_txt if l.startswith("ATOM")],
                [l for l in strip_txt if l.startswith("ATOM")],
            )
            self.assertEqual(sum(1 for l in holo_txt if l.startswith("HETATM") and "ZN" in l), 1)
            self.assertEqual(sum(1 for l in strip_txt if l.startswith("HETATM")), 0)


class TestAdjudicationGates(unittest.TestCase):
    def _mock_arm1_df(self, *, fail_specificity: bool = False, fail_rescue: bool = False) -> pd.DataFrame:
        rows = [
            {"mutation": "C253S", "role": "pathogenic_control", "ddg_af3_apo": 1.40, "ddg_stripped_apo": 1.35, "ddg_holo": 1.80 if fail_rescue else 3.60, "ddg_bind_holo": None},
            {"mutation": "H281Y", "role": "pathogenic_control", "ddg_af3_apo": -0.40, "ddg_stripped_apo": -0.30, "ddg_holo": 2.90, "ddg_bind_holo": None},
            {"mutation": "T323M", "role": "pathogenic_control", "ddg_af3_apo": 0.45, "ddg_stripped_apo": 0.40, "ddg_holo": 0.65, "ddg_bind_holo": 3.80},
            {"mutation": "S402P", "role": "pathogenic_control", "ddg_af3_apo": -1.50, "ddg_stripped_apo": -1.40, "ddg_holo": -1.10, "ddg_bind_holo": 5.20},
            {"mutation": "K405E", "role": "pathogenic_control", "ddg_af3_apo": -0.05, "ddg_stripped_apo": 0.00, "ddg_holo": 0.15, "ddg_bind_holo": 3.90},
        ]
        for i in range(8):
            holo_val = 2.60 if (fail_specificity and i < 2) else 0.15 + 0.05 * i
            rows.append({
                "mutation": f"N{i}",
                "role": "negative_control",
                "ddg_af3_apo": 0.10 + 0.05 * i,
                "ddg_stripped_apo": 0.10 + 0.05 * i,
                "ddg_holo": holo_val,
                "ddg_bind_holo": None,
            })
        return pd.DataFrame(rows)

    def _mock_arm2_df(self, *, holo_improves: bool = True) -> pd.DataFrame:
        rows = []
        for s_idx, sys_id in enumerate(("ZNF292", "ZNF711", "FEZF1", "TP53_DBD")):
            # 4 Zn ligands (strongly destabilizing experimentally; missed in apo, rescued in holo)
            for j in range(4):
                exp = 0.70 + 0.12 * j + 0.02 * s_idx
                apo = 0.20 + 0.05 * ((j + s_idx) % 3)  # weak/noisy in stripped-apo
                holo = (2.80 + 0.60 * j + 0.05 * s_idx) if holo_improves else apo
                rows.append({
                    "arm_subcohort": "arm2a_domainome_c2h2" if s_idx < 3 else "arm2b_crystal_2ocj",
                    "system_id": sys_id,
                    "is_zn_ligand": True,
                    "exp_destabilization": exp,
                    "is_destabilizing_exp": True,
                    "ddg_stripped_apo": apo,
                    "ddg_holo": holo,
                })
            # 6 non-ligands (well-ordered in both apo and holo)
            for j in range(6):
                exp = -0.20 + 0.18 * j
                base = -0.10 + 0.45 * j
                rows.append({
                    "arm_subcohort": "arm2a_domainome_c2h2" if s_idx < 3 else "arm2b_crystal_2ocj",
                    "system_id": sys_id,
                    "is_zn_ligand": False,
                    "exp_destabilization": exp,
                    "is_destabilizing_exp": exp >= 0.50,
                    "ddg_stripped_apo": base,
                    "ddg_holo": base + 0.02,
                })
        return pd.DataFrame(rows)

    def test_gate_z1_pass_and_technical_halt(self) -> None:
        z1_ok = ZNP.evaluate_gate_z1(
            cif_report={"all_5_zn_canonical_pass": True},
            preflight_report={
                "zn_retained_in_repair": True,
                "z1_preflight_pass": True,
                "mutations": {
                    "ZIC3_C253S": {"partial_covalent_bonds_ddg": 1.85},
                    "ZIC3_T323M": {"partial_covalent_bonds_ddg": 0.0},
                },
            },
            max_replicate_sd=0.22,
            zf_ca_rmsd=0.68,
        )
        self.assertTrue(z1_ok["passed"])

        z1_fail = ZNP.evaluate_gate_z1(
            cif_report={"all_5_zn_canonical_pass": True},
            preflight_report={
                "zn_retained_in_repair": False,
                "z1_preflight_pass": False,
                "mutations": {
                    "ZIC3_C253S": {"partial_covalent_bonds_ddg": 0.0},
                    "ZIC3_T323M": {"partial_covalent_bonds_ddg": 0.0},
                },
            },
            max_replicate_sd=0.22,
            zf_ca_rmsd=0.68,
        )
        self.assertFalse(z1_fail["passed"])
        adj = ZNP.adjudicate_adr0022(z1_fail, None, None)
        self.assertEqual(adj["decision"], "HALT_TECHNICAL_BLOCK_Z1")

    def test_gate_z2_pass_and_fail_modes(self) -> None:
        z2_ok = ZNP.evaluate_gate_z2(self._mock_arm1_df())
        self.assertTrue(z2_ok["passed"])
        self.assertEqual(z2_ok["metrics"]["negative_specificity"], 1.0)

        z2_bad_spec = ZNP.evaluate_gate_z2(self._mock_arm1_df(fail_specificity=True))
        self.assertFalse(z2_bad_spec["passed"])
        self.assertFalse(z2_bad_spec["criteria"]["benign_specificity_pass"])

        z2_bad_rescue = ZNP.evaluate_gate_z2(self._mock_arm1_df(fail_rescue=True))
        self.assertFalse(z2_bad_rescue["passed"])
        self.assertFalse(z2_bad_rescue["criteria"]["primary_ligand_rescue_pass"])

    def test_gate_z3_pass_and_scoped_annotation_fallback(self) -> None:
        z1_ok = {"gate": "Z1", "passed": True, "criteria": {}, "outcome_if_fail": ""}
        z2_ok = {"gate": "Z2", "passed": True, "criteria": {}, "outcome_if_fail": ""}

        z3_pass = ZNP.evaluate_gate_z3(self._mock_arm2_df(holo_improves=True), n_bootstrap=300, seed=42)
        self.assertTrue(z3_pass["passed"])
        self.assertGreater(z3_pass["metrics"]["delta_rho"], 0.0)
        self.assertGreater(z3_pass["metrics"]["delta_rho_ci95"][0], 0.0)
        self.assertGreaterEqual(z3_pass["metrics"]["auroc_holo"], 0.75)

        adj_promote = ZNP.adjudicate_adr0022(z1_ok, z2_ok, z3_pass)
        self.assertEqual(adj_promote["decision"], "PROMOTE_HOLO_ZN_AXIS_ADR0022")

        z3_fail = ZNP.evaluate_gate_z3(self._mock_arm2_df(holo_improves=False), n_bootstrap=300, seed=42)
        self.assertFalse(z3_fail["passed"])
        adj_scoped = ZNP.adjudicate_adr0022(z1_ok, z2_ok, z3_fail)
        self.assertEqual(adj_scoped["decision"], "SCOPED_ANNOTATION_ONLY_Z2B")

        with tempfile.TemporaryDirectory() as tmp:
            jp, mp = ZNP.write_adjudication_outputs(adj_promote, pathlib.Path(tmp))
            self.assertTrue(jp.is_file() and mp.is_file())
            self.assertEqual(json.loads(jp.read_text(encoding="utf-8"))["decision"], "PROMOTE_HOLO_ZN_AXIS_ADR0022")
            self.assertIn("PROMOTE_HOLO_ZN_AXIS_ADR0022", mp.read_text(encoding="utf-8"))


class TestFrozenBenchmarkSchemasAndChecksums(unittest.TestCase):
    def test_arm1_zic3_variants_csv_schema(self) -> None:
        df = pd.read_csv(PILOT_DIR / "arm1_zic3_variants.csv")
        self.assertEqual(len(df), 17)
        path = df[df["role"] == "pathogenic_control"]
        neg = df[df["role"] == "negative_control"]
        self.assertEqual(len(path), 9)
        self.assertEqual(len(neg), 8)

        lig_muts = set(path[path["is_zn_ligand"] == True]["mutation"])  # noqa: E712
        nonlig_muts = set(path[path["is_zn_ligand"] == False]["mutation"])  # noqa: E712
        self.assertEqual(lig_muts, {"C253S", "H281Y", "C297F", "H318N"})
        self.assertEqual(nonlig_muts, {"H286R", "T323M", "R350G", "S402P", "K405E"})

        # All negative controls strictly inside 251-415, non-ligand, verified WT
        self.assertTrue((neg["position"].between(251, 415)).all())
        self.assertTrue((neg["is_zn_ligand"] == False).all())  # noqa: E712
        self.assertTrue((df["wt_verified_against_cif"] == True).all())  # noqa: E712
        self.assertTrue(set(neg["control_source"]).issubset({"clinvar_benign", "gnomad", "conservative_surface_control"}))

        surf = neg[neg["control_source"] == "conservative_surface_control"]
        self.assertGreaterEqual(len(surf), 1)
        self.assertTrue((surf["rsasa_apo_cif"] > 0.45).all())
        self.assertTrue((surf["min_zn_pocket_dist_angstrom"] > 8.0).all())
        self.assertTrue((surf["grantham_distance"] <= 45).all())

    def test_arm2a_domainome_csv_and_af3_json_schema(self) -> None:
        df = pd.read_csv(PILOT_DIR / "arm2_experimental_benchmark.csv")
        self.assertEqual(len(df), 30)
        self.assertEqual(int(df["is_zn_ligand"].sum()), 12)
        self.assertEqual(int((~df["is_zn_ligand"]).sum()), 18)
        self.assertEqual(set(df["gene"]), {"ZNF292", "ZNF711", "FEZF1"})
        for _, r in df.iterrows():
            self.assertAlmostEqual(float(r["exp_destabilization_proxy"]), -float(r["mavedb_score"]), places=5)
            self.assertEqual(str(r["domain_sequence"])[int(r["position"]) - 1], str(r["wt_aa"]))

        af3 = json.loads((PILOT_DIR / "af3_inputs" / "arm2_domainome_c2h2_apo_vs_holo.json").read_text(encoding="utf-8"))
        self.assertEqual(len(af3), 6)
        for job in af3:
            self.assertEqual(job["dialect"], "alphafoldserver")
            self.assertEqual(job["version"], 1)
            self.assertEqual(job["modelSeeds"], ["42"])
            self.assertTrue(all(isinstance(s, str) for s in job["modelSeeds"]))

    def test_arm2b_crystal_csv_and_checksums(self) -> None:
        df = pd.read_csv(PILOT_DIR / "arm2b_crystal_zn_benchmark.csv")
        self.assertGreaterEqual(len(df), 20)
        self.assertLessEqual(len(df), 30)
        self.assertIn("C242S", set(df[df["is_zn_ligand"] == True]["mutation"]))  # noqa: E712
        for _, r in df.iterrows():
            self.assertAlmostEqual(float(r["ddg_exp_kcal_mol"]), -float(r["raw_source_ddg_kcal_mol"]), places=5)

        manifest = json.loads((PILOT_DIR / "benchmark_provenance_checksums.json").read_text(encoding="utf-8"))
        checks = [
            (PILOT_DIR / "arm1_zic3_variants.csv", manifest["arm1"]["sha256"]),
            (PILOT_DIR / "arm2_experimental_benchmark.csv", manifest["arm2a_domainome_c2h2"]["sha256"]),
            (PILOT_DIR / "arm2b_crystal_zn_benchmark.csv", manifest["arm2b_crystal_2ocj"]["sha256"]),
            (PILOT_DIR / "af3_inputs" / "arm2_domainome_c2h2_apo_vs_holo.json", manifest["arm2a_domainome_c2h2"]["af3_json_sha256"]),
            (PILOT_DIR / "structures" / "2OCJ.pdb", manifest["arm2b_crystal_2ocj"]["pdb_sha256"]),
        ]
        for path, expected_sha in checks:
            actual_sha = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertEqual(actual_sha, expected_sha, f"SHA-256 mismatch for {path.name}")


class TestAnalyseComplexInterChainClashParser(unittest.TestCase):
    def test_parses_interaction_fxout_and_rejects_summary_intraclashes(self) -> None:
        summary_txt = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\tStabilityGroup1\tStabilityGroup2\n"
            "./wt.pdb\tA\tB\t75.7882\t135.953\t-31.6403\t353.066\t492.898\n"
        )
        interaction_wt_txt = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\t"
            "Van der Waals clashes\tInterface Residues Clashing\n"
            "./wt.pdb\tA\tB\t75.7882\t135.953\t-31.6403\t2.7346\t0\n"
        )
        interaction_mut_txt = (
            "FoldX 5.1\n"
            "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\tInteraction Energy\t"
            "Van der Waals clashes\tInterface Residues Clashing\n"
            "./mut.pdb\tA\tB\t75.9000\t135.953\t-30.0802\t2.7500\t0\n"
        )
        dif_txt = (
            "FoldX 5.1\n"
            "Pdb\ttotal energy\tPartial Covalent Bonds\n"
            "wt_1_0.pdb\t1.22\t0.0\n"
            "wt_1_1.pdb\t1.24\t0.0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            sum_p = root / "Summary_wt_AC.fxout"
            int_wt = root / "Interaction_wt_AC.fxout"
            sum_p.write_text(summary_txt, encoding="utf-8")
            int_wt.write_text(interaction_wt_txt, encoding="utf-8")

            # Must parse inter-chain Van der Waals clashes (2.7346), NOT IntraclashesGroup1 (75.7882)
            ie, vdw, clash_n = ZNP.parse_analyse_complex_interaction(int_wt)
            self.assertAlmostEqual(ie, -31.6403, places=4)
            self.assertAlmostEqual(vdw, 2.7346, places=4)
            self.assertEqual(clash_n, 0)

            # Must explicitly reject Summary_*_AC.fxout (IntraclashesGroup1 fallback banned)
            with self.assertRaises(ValueError):
                ZNP.parse_analyse_complex_interaction(sum_p)
            with self.assertRaises(ValueError):
                ZNP._parse_analyse_complex_summary(sum_p)

            # Offline reparse_only=True with foldx_bin=None recovers unmasked ddg_bind_mean
            wdir = root / "work"
            wdir.mkdir()
            (wdir / "Dif_mock_BM.fxout").write_text(dif_txt, encoding="utf-8")
            for idx in (0, 1):
                ac = wdir / f"ac_{idx}"
                ac.mkdir()
                (ac / "Summary_wt_AC.fxout").write_text(summary_txt, encoding="utf-8")
                (ac / "Interaction_wt_AC.fxout").write_text(interaction_wt_txt, encoding="utf-8")
                (ac / "Interaction_mut_AC.fxout").write_text(interaction_mut_txt, encoding="utf-8")

            res = ZNP.run_foldx_buildmodel_and_optional_ac(
                root / "mock_Repair.pdb",
                "K405E",
                "A",
                wdir,
                foldx_bin=None,
                replicates=2,
                analyse_complex_chains="A,B",
                reparse_only=True,
            )
            self.assertEqual(res["wt_clash_qc_status"], "pass")
            self.assertTrue(res["binding_axis_retained"])
            self.assertAlmostEqual(res["wt_vdw_clash"], 2.7346, places=4)
            self.assertAlmostEqual(res["ddg_bind_mean"], 1.5601, places=4)


if __name__ == "__main__":
    unittest.main()
