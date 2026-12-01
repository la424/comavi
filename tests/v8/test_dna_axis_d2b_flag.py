"""D2b reporting contract: directional flag only, magnitudes withheld (ADR 0021)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from comavi.dna.binding_axis import (
    DNA_AXIS_SPECIFICATION,
    DnaAxisDisabledError,
    DnaAxisMode,
    compute_dna_binding_axis,
    flag_scope,
    load_adjudication,
    min_heavy_atom_distance_to_dna,
)

from test_dna_binding_axis import FakeFoldX, _spec

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "dna_axis_beta1" / "results" / "DNA_AXIS_BETA1_ADJUDICATION.json"


def _atom(serial, name, resname, chain, resnum, x, y, z, element):
    return (f"ATOM  {serial:5d} {name:<4s} {resname:>3s} {chain}{resnum:>4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n")


class DnaAxisD2bTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.binary = self.root / "foldx"
        self.binary.write_text("")
        self.record = self.root / "adjudication.json"
        self.record.write_text(RECORD.read_text())

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _view(self, dna_x: float) -> Path:
        view = self.root / f"view_{dna_x}.pdb"
        view.write_text(
            _atom(1, "CA", "ARG", "A", 183, 0.0, 0.0, 0.0, "C")
            + _atom(2, "NH1", "ARG", "A", 183, 1.0, 0.0, 0.0, "N")
            + _atom(3, "HH11", "ARG", "A", 183, 1.5, 0.0, 0.0, "H")
            + _atom(4, "CA", "ARG", "B", 183, 40.0, 0.0, 0.0, "C")
            + _atom(5, "P", "DA", "C", 1, dna_x, 0.0, 0.0, "P")
            + "END\n")
        return view

    def _run(self, fake, view, spec=None):
        return compute_dna_binding_axis(
            spec or _spec(), view_pdb=view, binary=self.binary, enabled=True,
            mode=DnaAxisMode.PRODUCTION, adjudication_path=self.record, runner=fake)

    def test_repository_record_enables_d2b_with_complete_scope(self) -> None:
        record = load_adjudication(RECORD)
        self.assertEqual(record["decision"], "D2b")
        self.assertEqual(record["specification"], DNA_AXIS_SPECIFICATION)
        scope = flag_scope(record)
        self.assertEqual(scope.interface_cutoff_angstrom, 4.5)
        self.assertEqual(scope.flag_threshold_kcal_mol, 1.0)
        self.assertEqual(scope.eligible_mutant_residues, frozenset("A"))

    def test_heavy_atom_distance_ignores_hydrogens_and_uses_every_copy(self) -> None:
        d = min_heavy_atom_distance_to_dna(self._view(4.0), residue_number="183",
                                           mutated_chains="AB", dna_chains="C")
        self.assertAlmostEqual(d, 3.0)

    def test_interface_alanine_emits_flag_without_magnitudes(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        result = self._run(fake, self._view(4.0))
        self.assertEqual(result.flag.status, "flag")
        self.assertTrue(result.flag.predicted_weaker_dna_binding)
        record = result.to_json()
        text = json.dumps(record)
        self.assertTrue(record["magnitudes_withheld"])
        for key in ("dna_binding_ddg_kcal_mol", "dna_binding_ddg_sd_kcal_mol",
                    "complex_folding_with_dna_ddg_kcal_mol", "replicates",
                    "companion_fold_ddg_replicates"):
            self.assertNotIn(key, record)
        self.assertNotIn("interaction_energy", text)
        self.assertIn("not a pathogenicity call", record["flag"]["label"])
        self.assertFalse(record["isds_v1_eligible"])

    def test_below_threshold_is_a_negative_call(self) -> None:
        fake = FakeFoldX([-41.5] * 3, [-42.0] * 3)
        result = self._run(fake, self._view(4.0))
        self.assertFalse(result.flag.predicted_weaker_dna_binding)

    def test_distal_residue_is_not_interpretable_and_foldx_is_not_run(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        result = self._run(fake, self._view(30.0))
        self.assertEqual(result.flag.status, "not_interpretable_distal")
        self.assertIsNone(result.flag.predicted_weaker_dna_binding)
        self.assertEqual(fake.calls, [])

    def test_non_alanine_substitution_is_not_interpretable(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        result = self._run(fake, self._view(4.0), _spec(mutant_residue="K"))
        self.assertEqual(result.flag.status, "not_interpretable_substitution_class")
        self.assertEqual(fake.calls, [])
        self.assertNotIn("dna_binding_ddg_kcal_mol", result.to_json())

    def test_d2b_without_scope_is_refused(self) -> None:
        self.record.write_text(json.dumps({"specification": DNA_AXIS_SPECIFICATION, "decision": "D2b"}))
        with self.assertRaises(DnaAxisDisabledError):
            self._run(FakeFoldX([-40.0] * 3, [-42.0] * 3), self._view(4.0))


if __name__ == "__main__":
    unittest.main()
