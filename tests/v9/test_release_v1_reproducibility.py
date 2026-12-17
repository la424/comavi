"""Release v1.0.0 reproducibility gaps: structure paths, pinned checkpoints, locked inputs, cutoff sweep."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from comavi import paths as cpaths
from comavi.backends import stab_ddg

REPO = Path(__file__).resolve().parents[2]


class StructuresRootTests(unittest.TestCase):
    def test_cli_beats_environment_beats_repo_default(self) -> None:
        with tempfile.TemporaryDirectory() as env_dir, tempfile.TemporaryDirectory() as cli_dir:
            with patch.dict(os.environ, {cpaths.STRUCTURES_ENV: env_dir}):
                self.assertEqual(cpaths.structures_root(cli_dir), Path(cli_dir).resolve())
                self.assertEqual(cpaths.structures_root(), Path(env_dir).resolve())
            with patch.dict(os.environ, {}, clear=False):
                os.environ.pop(cpaths.STRUCTURES_ENV, None)
                self.assertEqual(cpaths.structures_root(), REPO / "structures")

    def test_find_structure_prefers_subdir_then_root(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / cpaths.TABLE1_SUBDIR).mkdir()
            (root / "x.pdb").write_text("root\n")
            self.assertEqual(cpaths.find_structure("x.pdb", root, cpaths.TABLE1_SUBDIR), root / "x.pdb")
            (root / cpaths.TABLE1_SUBDIR / "x.pdb").write_text("sub\n")
            self.assertEqual(
                cpaths.find_structure("x.pdb", root, cpaths.TABLE1_SUBDIR), root / cpaths.TABLE1_SUBDIR / "x.pdb"
            )

    def test_no_validation_script_hardcodes_a_home_directory(self) -> None:
        offenders = []
        for rel in (
            "validation/zn_pilot/build_zn_pilot_benchmarks.py",
            "validation/zn_pilot/run_zn_pilot.py",
            "validation/open_backend_benchmark/run_open_benchmark.py",
        ):
            text = (REPO / rel).read_text(encoding="utf-8")
            for needle in ("Path.home()", "Desktop", "mavis_v8", "comavi_panel_ab", "mavis_release"):
                if needle in text:
                    offenders.append(f"{rel}: {needle}")
        self.assertEqual(offenders, [])


class PinnedCheckpointTests(unittest.TestCase):
    def test_pins_are_the_paper_values(self) -> None:
        self.assertEqual(stab_ddg.THERMOMPNN_COMMIT, "370f76ec62bd929f7425e311d8df04a0d094990f")
        self.assertEqual(stab_ddg.STABDDG_COMMIT, "b19a5d72637a6b581b16f38af39383658e5ae1a5")
        self.assertEqual(
            stab_ddg.PINNED_CHECKPOINT_SHA256,
            {
                "ThermoMPNN/models/thermoMPNN_default.pt": "af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a",
                "StaB-ddG/model_ckpts/stability_finetuned.pt": "dc645acee165a7d6072699e9ff6278f695fa5f88a0f85cfb42c28cd2380a32eb",
                "StaB-ddG/model_ckpts/stabddg.pt": "51a0feb6f9e4f296dbd31db2470c2b8d917d10f64f1302ae63650f43095e348f",
            },
        )

    def test_verify_reports_ok_missing_and_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            rel_bad = stab_ddg.STABDDG_BINDING_CKPT
            (root / rel_bad).parent.mkdir(parents=True)
            (root / rel_bad).write_bytes(b"not a checkpoint")
            with patch.dict(
                stab_ddg.PINNED_CHECKPOINT_SHA256,
                {stab_ddg.THERMOMPNN_DEFAULT_CKPT: hashlib.sha256(b"ok").hexdigest()},
            ):
                (root / stab_ddg.THERMOMPNN_DEFAULT_CKPT).parent.mkdir(parents=True)
                (root / stab_ddg.THERMOMPNN_DEFAULT_CKPT).write_bytes(b"ok")
                report = stab_ddg.verify_pinned_checkpoints(root)
        self.assertEqual(report[stab_ddg.THERMOMPNN_DEFAULT_CKPT], "ok")
        self.assertEqual(report[stab_ddg.STABDDG_STABILITY_CKPT], "missing")
        self.assertTrue(report[rel_bad].startswith("mismatch:"))


class DnaAxisLockedInputsTests(unittest.TestCase):
    def test_locked_script_and_inputs_verify(self) -> None:
        proc = subprocess.run(
            [sys.executable, str(REPO / "validation/dna_axis_beta1/run_locked_analysis.py"), "--verify-only"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("PASS", proc.stdout)

    def test_inputs_dir_override_is_honoured(self) -> None:
        with tempfile.TemporaryDirectory() as d:
            proc = subprocess.run(
                [
                    sys.executable,
                    str(REPO / "validation/dna_axis_beta1/run_locked_analysis.py"),
                    "--verify-only",
                    "--inputs-dir",
                    d,
                ],
                capture_output=True,
                text=True,
                check=False,
            )
        self.assertEqual(proc.returncode, 1)
        self.assertIn("missing", proc.stderr)


class ThresholdSweepRecordTests(unittest.TestCase):
    def setUp(self) -> None:
        path = REPO / "validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json"
        self.data = json.loads(path.read_text(encoding="utf-8"))

    def test_sweep_is_appended_after_every_existing_section(self) -> None:
        # append-only record: homology (v13.0) -> cutoff sweep (v13.1) -> ablation + disagreements (v13.3)
        keys = list(self.data)
        self.assertEqual(keys[-4:], ["homology_sensitivity", "threshold_sweep", "complex_ablation_2_5",
                                     "detection_disagreements_2_5"])

    def test_complex_ablation_matches_manuscript_counts(self) -> None:
        ab = self.data["complex_ablation_2_5"]
        got = {(m, t): tuple(ab[m][t][k].split("/")[0] for k in (
                   "detected_n29", "localized_n29", "complex_detected_n21", "complex_localized_n21",
                   "nondisruptive_false_positives_n27"))
               for m in ("foldx51", "mit_uniform2x") for t in ("isolated_subunit_only", "all_3_terms")}
        self.assertEqual(got, {("foldx51", "isolated_subunit_only"): ("7", "5", "2", "0", "2"),
                               ("foldx51", "all_3_terms"): ("19", "19", "14", "14", "4"),
                               ("mit_uniform2x", "isolated_subunit_only"): ("9", "6", "4", "1", "3"),
                               ("mit_uniform2x", "all_3_terms"): ("16", "15", "11", "10", "4")})
        pt = self.data["threshold_sweep"]["points"]["2.5"]
        for m in ("foldx51", "mit_uniform2x"):
            self.assertEqual(ab[m]["all_3_terms"]["detected_n29"], pt[m]["sensitivity_TP_n29"])
            self.assertEqual(ab[m]["all_3_terms"]["localized_n29"], pt[m]["attribution_n29"])

    def test_nine_detection_disagreements(self) -> None:
        dd = self.data["detection_disagreements_2_5"]
        by = {(d["gene"].upper(), d["variant"]): d for d in dd}
        self.assertEqual(sorted(k for k, d in by.items() if d["detected_by"] == "mit_uniform2x"),
                         [("BRCA1", "L1664P"), ("HBB", "N102T"), ("PIK3CA", "E545K")])
        missed = [d for d in dd if d["detected_by"] == "foldx51"]
        self.assertEqual(len(missed), 6)
        rec = [d for d in missed if d["missed_engine_first_recovery_cutoff"] is not None]
        self.assertEqual(len(rec), 6)
        mx = [d["missed_engine_max_abs_ddg"] for d in rec]
        self.assertEqual((round(min(mx), 2), round(max(mx), 2)), (1.78, 2.45))
        self.assertEqual({d["missed_engine_first_recovery_cutoff"] for d in rec}, {1.5, 2.0})
        self.assertNotIn(("TNNI3", "R145G"), by)
        r755 = by[("MLH1", "R755W")]
        self.assertEqual(r755["calls_2_5"]["foldx51"], {"fold_complex": "stab", "binding": "stab"})
        self.assertTrue(r755["localized_2_5"]["foldx51"])
        self.assertEqual(round(min(r755["ddg_kcal_mol"]["foldx51"]["binding"]), 2), -3.28)

    def test_sweep_points_and_foldx_manuscript_values(self) -> None:
        pts = self.data["threshold_sweep"]["points"]
        self.assertEqual(list(pts), ["1.0", "1.5", "2.0", "2.5", "3.0", "3.5", "foldx_pi_2.9_2.9_3.5"])
        self.assertEqual(round(pts["2.5"]["foldx51"]["MC_n56"], 3), 0.679)
        self.assertEqual(pts["2.5"]["foldx51"]["MC_n56"], self.data["MC_n56"]["foldx51"]["value"])
        self.assertEqual(pts["2.5"]["mit_uniform2x"]["MC_n56"], self.data["MC_n56"]["mit_uniform2x"]["value"])
        self.assertEqual(pts["foldx_pi_2.9_2.9_3.5"]["foldx51"]["measured_destab_recovery_n42"], 8)


if __name__ == "__main__":
    unittest.main()


class SidecarDiscoveryTests(unittest.TestCase):
    def test_env_var_wins_then_conventional_venv_then_current_interpreter(self) -> None:
        import os
        import sys
        import tempfile
        from unittest.mock import patch

        from comavi.backends import stab_ddg

        src = (REPO / "src/comavi/backends/stab_ddg.py").read_text(encoding="utf-8")
        self.assertNotIn("/Users/", src)
        self.assertNotIn('Path.home() / "Documents"', src)
        with tempfile.TemporaryDirectory() as tmp:
            py = Path(tmp) / "python"
            py.write_text("")
            with patch.dict(os.environ, {"COMAVI_OPEN_DDG_PYTHON": str(py)}):
                self.assertEqual(stab_ddg.discover_sidecar_python(), str(py))
                self.assertEqual(stab_ddg.StaBddGBackend().python_executable, str(py))
            with patch.dict(os.environ, {"COMAVI_OPEN_DDG_PYTHON": ""}), \
                 patch.object(stab_ddg, "_sidecar_venv_candidates", return_value=[py]):
                self.assertEqual(stab_ddg.discover_sidecar_python(), str(py))
            with patch.dict(os.environ, {"COMAVI_OPEN_DDG_PYTHON": ""}), \
                 patch.object(stab_ddg, "_sidecar_venv_candidates", return_value=[Path(tmp) / "missing"]):
                self.assertEqual(stab_ddg.discover_sidecar_python(), sys.executable)

    def test_zn_provenance_manifest_has_no_machine_paths(self) -> None:
        text = (REPO / "validation/zn_pilot/benchmark_provenance_checksums.json").read_text(encoding="utf-8")
        self.assertNotIn("/Users/", text)
        self.assertNotIn("copied_to_desktop", text)
