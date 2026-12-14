"""User-configurable energy cutoff: propagates into mechanism calls, never into ISDS-v2."""
from __future__ import annotations

import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from comavi.cli import main as cli_main
from comavi.multimer import (
    DEFAULT_ENERGY_CUTOFF_KCAL,
    ENERGY_CUTOFF_PRESETS,
    MultimerRunConfig,
    run_multimer_pipeline,
    validate_energy_cutoff,
)
from comavi.multimer.pipeline import _classify_multimer_mechanism

try:  # python -m unittest tests.v9.test_energy_cutoff
    from tests.v9.test_multimer_pipeline import _write_synthetic_complex_pdb
except ImportError:  # unittest discover -s tests/v9
    from test_multimer_pipeline import _write_synthetic_complex_pdb


def _mock_stab(**_kw):
    # Raw values; the uniform 2x calibration doubles them.
    return {
        "zic3_K405E": {  # binding 2.70 kcal/mol calibrated
            "raw_ddg_monomer": 0.15,
            "raw_ddg_complex_folding": 0.40,
            "raw_ddg_complex_folding_sd": 0.05,
            "raw_ddg_binding": 1.35,
            "raw_ddg_binding_sd": 0.08,
        },
        "zic3_C253S": {  # isolated-subunit stability 3.20, assembled-complex 3.50 calibrated
            "raw_ddg_monomer": 1.60,
            "raw_ddg_complex_folding": 1.75,
            "raw_ddg_complex_folding_sd": 0.06,
            "raw_ddg_binding": 0.10,
            "raw_ddg_binding_sd": 0.04,
        },
        "zic3_S402P": {  # isolated-subunit stability 1.40 calibrated
            "raw_ddg_monomer": 0.70,
            "raw_ddg_complex_folding": 0.60,
            "raw_ddg_complex_folding_sd": 0.05,
            "raw_ddg_binding": 0.05,
            "raw_ddg_binding_sd": 0.02,
        },
    }


class ClassifierCutoffTests(unittest.TestCase):
    def _call(self, cut, **ddg):
        base = dict(ddg_monomer=None, ddg_complex_folding=None, ddg_binding=None)
        base.update(ddg)
        return _classify_multimer_mechanism(
            backend_name="stab_ddg", evaluable=True, is_interface=True, metal_coordinating=False,
            energy_cutoff_kcal=cut, **base,
        )[0]

    def test_default_is_uniform_2p5_for_all_three_terms(self) -> None:
        self.assertEqual(DEFAULT_ENERGY_CUTOFF_KCAL, 2.5)
        self.assertEqual(ENERGY_CUTOFF_PRESETS, {"exploratory": 1.0, "balanced": 2.5, "high_confidence": 3.0})
        # Binding used to fire at 2.0; it now uses the same 2.5 cutoff as stability.
        self.assertEqual(self._call(2.5, ddg_binding=2.2), "interface_variant_ddg_neutral")
        self.assertEqual(self._call(2.5, ddg_binding=2.5), "monomer_silent_ppi_disruption")
        self.assertEqual(self._call(2.5, ddg_monomer=2.49), "interface_variant_ddg_neutral")
        self.assertEqual(self._call(2.5, ddg_monomer=2.5), "folding_destabilization")

    def test_cutoff_moves_calls_both_ways(self) -> None:
        self.assertEqual(self._call(1.0, ddg_monomer=1.2), "folding_destabilization")
        self.assertEqual(self._call(3.0, ddg_monomer=2.8), "interface_variant_ddg_neutral")
        self.assertEqual(self._call(1.0, ddg_binding=-1.5), "ppi_stabilization")
        self.assertEqual(self._call(2.5, ddg_binding=-1.5), "interface_variant_ddg_neutral")

    def test_invalid_cutoffs_rejected(self) -> None:
        for bad in (0, -1.0, float("nan"), float("inf"), "abc", None):
            with self.assertRaises(ValueError):
                validate_energy_cutoff(bad)
        self.assertEqual(validate_energy_cutoff("3"), 3.0)


class PipelineCutoffPropagationTests(unittest.TestCase):
    def _run(self, pdb: Path, cut: float | None):
        kwargs = {} if cut is None else {"energy_cutoff_kcal": cut}
        return run_multimer_pipeline(
            MultimerRunConfig(
                structure_path=pdb, target_chain="A", partner_chains=["B"],
                variants=["K405E", "C253S", "S402P"], gene="ZIC3", backend_name="stab_ddg",
                offline=True, stab_ddg_runner=_mock_stab, **kwargs,
            )
        )

    def test_calls_change_with_cutoff_and_isds_v2_does_not(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_synthetic_complex_pdb(Path(tmp) / "complex.pdb")
            runs = {cut: self._run(pdb, cut) for cut in (None, 1.0, 2.5, 3.0)}

        calls = {cut: {r.variant: r.mechanism_call for r in res.records} for cut, res in runs.items()}
        self.assertEqual(calls[None], calls[2.5])  # default == balanced preset
        self.assertEqual(runs[None].energy_cutoff_kcal, 2.5)
        self.assertEqual(calls[1.0]["S402P"], "folding_destabilization")
        self.assertNotEqual(calls[2.5]["S402P"], "folding_destabilization")
        self.assertEqual(calls[2.5]["K405E"], "monomer_silent_ppi_disruption")
        self.assertNotEqual(calls[3.0]["K405E"], "monomer_silent_ppi_disruption")
        self.assertEqual(calls[3.0]["C253S"], "folding_destabilization")

        def scores(res):
            return {r.variant: r.to_dict().get("isds_v2") for r in res.records}

        baseline = scores(runs[2.5])
        self.assertTrue(any(v is not None for v in baseline.values()))
        for cut in (1.0, 3.0):
            self.assertEqual(scores(runs[cut]), baseline, f"ISDS-v2 must not depend on the cutoff ({cut})")
            ddg = {r.variant: (r.ddg_monomer, r.ddg_complex_folding, r.ddg_binding) for r in runs[cut].records}
            self.assertEqual(ddg, {r.variant: (r.ddg_monomer, r.ddg_complex_folding, r.ddg_binding)
                                   for r in runs[2.5].records})

        df = runs[1.0].to_dataframe()
        self.assertEqual(set(df["energy_cutoff_kcal"]), {1.0})
        self.assertEqual(runs[3.0].to_dict()["energy_cutoff_kcal"], 3.0)

    def test_pipeline_rejects_bad_cutoff(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_synthetic_complex_pdb(Path(tmp) / "complex.pdb")
            with self.assertRaises(ValueError):
                self._run(pdb, 0.0)


class CliCutoffTests(unittest.TestCase):
    def test_cli_cutoff_reaches_the_pipeline(self) -> None:
        captured = {}

        def fake_run(cfg):
            captured["cut"] = cfg.energy_cutoff_kcal
            raise RuntimeError("stop after capture")

        with tempfile.TemporaryDirectory() as tmp:
            pdb = _write_synthetic_complex_pdb(Path(tmp) / "complex.pdb")
            base = ["multimer", "--structure", str(pdb), "--target-chain", "A", "--partner-chains", "B",
                    "--variants", "K405E", "--offline"]
            with patch("comavi.multimer.run_multimer_pipeline", side_effect=fake_run):
                for argv, expected in ((base, 2.5), (base + ["--cutoff", "1.0"], 1.0), (base + ["--cutoff", "3"], 3.0)):
                    with redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
                        cli_main(argv)
                    self.assertEqual(captured["cut"], expected)

            out = io.StringIO()
            with redirect_stdout(out):
                rc = cli_main(base + ["--cutoff", "1.0", "--json"])
        self.assertEqual(rc, 0)
        self.assertEqual(json.loads(out.getvalue())["energy_cutoff_kcal"], 1.0)

    def test_cli_rejects_nonpositive_cutoff(self) -> None:
        err = io.StringIO()
        with redirect_stderr(err), self.assertRaises(SystemExit):
            cli_main(["multimer", "--structure", "x.pdb", "--target-chain", "A", "--partner-chains", "B",
                      "--variants", "A1V", "--cutoff", "0"])
        self.assertIn("positive", err.getvalue())


if __name__ == "__main__":
    unittest.main()
