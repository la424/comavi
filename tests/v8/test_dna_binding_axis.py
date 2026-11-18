"""dna-axis-beta1 contract tests (ADR 0020; locked pre-registration)."""

from __future__ import annotations

import json
import statistics
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from comavi.dna.binding_axis import (
    DNA_AXIS_SPECIFICATION,
    CoordinateState,
    DnaAxisDisabledError,
    DnaAxisError,
    DnaAxisMode,
    DnaBindingSpecification,
    compute_dna_binding_axis,
)

HEADER = (
    "FoldX 5.1 (2011)\nby the FoldX Consortium \n"
    "------------------------------------------------------\n\n"
    "PDB file analysed: batch\n"
)
ENERGY_COLUMNS = "Pdb\ttotal energy\tBackbone Hbond\n"


class FakeFoldX:
    """Writes real-format FoldX 5.1 outputs and records every invocation."""

    def __init__(self, mutant_ie, wildtype_ie, input_ie=-50.0, fold_dg=(1.0, 1.2, 0.8),
                 groups=("AB", "CD")):
        self.mutant_ie = mutant_ie
        self.wildtype_ie = wildtype_ie
        self.input_ie = input_ie
        self.fold_dg = fold_dg
        self.groups = groups
        self.calls = []

    def __call__(self, binary, arguments, *, working_directory, step_id, command_name,
                 timeout_seconds):
        work = Path(working_directory)
        args = dict(a[2:].split("=", 1) for a in arguments if "=" in a)
        self.calls.append((command_name, args, work))
        pdb = args.get("pdb", "")
        stem = pdb[:-4]
        if command_name == "RepairPDB":
            (work / f"{stem}_Repair.pdb").write_text((work / pdb).read_text())
        elif command_name == "BuildModel":
            self.individual_list = (work / "individual_list.txt").read_text()
            runs = int(args["numberOfRuns"])
            names = [f"{stem}_1_{i}.pdb" for i in range(runs)]
            dif = [HEADER + "Output type: BuildModel\n" + ENERGY_COLUMNS]
            raw = [HEADER + "Output type: BuildModel\n" + ENERGY_COLUMNS]
            for i, name in enumerate(names):
                (work / name).write_text("MUT\n")
                (work / f"WT_{name}").write_text("WT\n")
                dif.append(f"{name}\t{self.fold_dg[i]:.4f}\t0\n")
                raw.append(f"{name}\t{100 + self.fold_dg[i]:.4f}\t0\n")
                raw.append(f"WT_{name}\t100.0000\t0\n")
            (work / f"Dif_{stem}.fxout").write_text("".join(dif))
            (work / f"Raw_{stem}.fxout").write_text("".join(raw))
            (work / f"PdbList_{stem}.fxout").write_text(
                "".join(f"{n}\nWT_{n}\n" for n in names)
            )
        elif command_name == "AnalyseComplex":
            if pdb.startswith("WT_"):
                value = self.wildtype_ie[int(stem.rsplit("_", 1)[1])]
            elif "_1_" in pdb:
                value = self.mutant_ie[int(stem.rsplit("_", 1)[1])]
            else:
                value = self.input_ie
            group1, group2 = self.groups
            (work / f"Interaction_{stem}_AC.fxout").write_text(
                HEADER + "Output type: AnalyseComplex\n"
                "Pdb\tGroup1\tGroup2\tIntraclashesGroup1\tIntraclashesGroup2\t"
                "Interaction Energy\tBackbone Hbond\n"
                f"./{pdb}\t{group1}\t{group2}\t1.0\t1.0\t{value}\t0\n"
            )
        return SimpleNamespace(record=SimpleNamespace(status="success"))


def _spec(**overrides):
    values = dict(variant_id="T1", protein_chains="AB", dna_chains="CD",
                  wild_type_residue="R", residue_number="183", mutant_residue="A",
                  mutated_chains="AB", number_of_runs=3)
    values.update(overrides)
    return DnaBindingSpecification(**values)


class DnaBindingAxisTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.view = self.root / "view.pdb"
        self.view.write_text("ATOM\n")
        self.binary = self.root / "foldx"
        self.binary.write_text("")

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def _run(self, fake, spec=None, **kwargs):
        options = dict(view_pdb=self.view, binary=self.binary, enabled=True,
                       mode=DnaAxisMode.VALIDATION, runner=fake)
        options.update(kwargs)
        return compute_dna_binding_axis(spec or _spec(), **options)

    def test_disabled_by_default_and_never_calls_foldx(self) -> None:
        fake = FakeFoldX([0, 0, 0], [0, 0, 0])
        with self.assertRaises(DnaAxisDisabledError):
            self._run(fake, enabled=False)
        self.assertEqual(fake.calls, [])

    def test_production_requires_an_enabling_adjudication(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        with self.assertRaises(DnaAxisDisabledError):
            self._run(fake, mode=DnaAxisMode.PRODUCTION)
        record = self.root / "adjudication.json"
        for decision in ("D3", None):
            record.write_text(json.dumps({"specification": DNA_AXIS_SPECIFICATION,
                                          "decision": decision}))
            with self.assertRaises(DnaAxisDisabledError):
                self._run(fake, mode=DnaAxisMode.PRODUCTION, adjudication_path=record)
        record.write_text(json.dumps({"specification": "other", "decision": "D1"}))
        with self.assertRaises(DnaAxisDisabledError):
            self._run(fake, mode=DnaAxisMode.PRODUCTION, adjudication_path=record)
        record.write_text(json.dumps({"specification": DNA_AXIS_SPECIFICATION,
                                      "decision": "D1"}))
        result = self._run(fake, mode=DnaAxisMode.PRODUCTION, adjudication_path=record)
        self.assertEqual(result.interpretation, "quantitative")
        self.assertEqual(result.adjudication_decision, "D1")

    def test_replicates_use_matched_wild_type_models_not_the_input(self) -> None:
        mutant = [-40.0, -41.0, -39.5]
        wildtype = [-42.0, -42.5, -41.0]
        fake = FakeFoldX(mutant, wildtype, input_ie=-100.0)
        result = self._run(fake)
        deltas = [m - w for m, w in zip(mutant, wildtype)]
        self.assertEqual([r.delta for r in result.replicates], deltas)
        self.assertAlmostEqual(result.dna_binding_ddg, statistics.fmean(deltas))
        self.assertAlmostEqual(result.dna_binding_ddg_sd, statistics.stdev(deltas))
        analysed = [args["pdb"] for name, args, _ in fake.calls if name == "AnalyseComplex"]
        self.assertTrue(all(p.startswith(("view_Repair_1_", "WT_view_Repair_1_"))
                            for p in analysed))
        self.assertEqual(len(analysed), 6)
        self.assertGreater(result.dna_binding_ddg, 0)  # weaker binding is positive
        self.assertEqual(result.interpretation,
                         "unvalidated_validation_run_not_interpretable")
        self.assertAlmostEqual(result.complex_folding_with_dna_ddg, 1.0)

    def test_every_copy_is_mutated_and_parameters_are_fixed(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        self._run(fake)
        self.assertEqual(fake.individual_list, "RA183A,RB183A;\n")
        for name, args, _ in fake.calls:
            self.assertEqual(args["temperature"], "298")
            self.assertEqual(args["pH"], "7")
            self.assertEqual(args["ionStrength"], "0.05")
            if name == "AnalyseComplex":
                self.assertEqual(args["analyseComplexChains"], "AB,CD")
            if name == "BuildModel":
                self.assertEqual(args["moveNeighbours"], "1")

    def test_prepared_state_skips_repair(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        result = self._run(fake, spec=_spec(coordinate_state=CoordinateState.PREPARED))
        self.assertNotIn("RepairPDB", [name for name, _, _ in fake.calls])
        self.assertEqual(result.coordinate_state, "prepared")

    def test_supplied_repaired_view_is_reused_without_repair(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3)
        result = self._run(fake, repaired_view_supplied=True)
        self.assertNotIn("RepairPDB", [name for name, _, _ in fake.calls])
        self.assertTrue(result.repair_reused)
        with self.assertRaises(DnaAxisError):
            self._run(FakeFoldX([-40.0] * 3, [-42.0] * 3),
                      spec=_spec(coordinate_state=CoordinateState.PREPARED),
                      repaired_view_supplied=True)

    def test_group_mismatch_in_output_is_rejected(self) -> None:
        fake = FakeFoldX([-40.0] * 3, [-42.0] * 3, groups=("A", "CD"))
        with self.assertRaises(Exception):
            self._run(fake)

    def test_invalid_specifications_are_rejected(self) -> None:
        for overrides in (
            dict(dna_chains="BC"),                 # overlapping groups
            dict(mutated_chains="AE"),             # chain outside protein group
            dict(mutant_residue="R"),              # no change
            dict(number_of_runs=1),                # no replicate SD
            dict(residue_number="18x3"),
        ):
            with self.subTest(**overrides), self.assertRaises(DnaAxisError):
                _spec(**overrides)

    def test_result_is_never_an_isds_input(self) -> None:
        result = self._run(FakeFoldX([-40.0] * 3, [-42.0] * 3))
        record = result.to_json()
        self.assertFalse(record["isds_v1_eligible"])
        self.assertEqual(record["specification"], DNA_AXIS_SPECIFICATION)
        self.assertEqual(record["axis"], "dna_binding")
        self.assertEqual(record["sign_convention"], "positive = weaker DNA binding")


class DnaBindingCliTests(unittest.TestCase):
    def test_cli_refuses_without_the_feature_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "v.pdb").write_text("ATOM\n")
            (root / "foldx").write_text("")
            result = subprocess.run(
                [sys.executable, "-m", "comavi", "dna", "binding-beta1",
                 "--pdb", str(root / "v.pdb"), "--variant-id", "T1",
                 "--protein-chains", "A", "--dna-chains", "CD", "--mutation", "R183A",
                 "--mutated-chains", "A", "--foldx", str(root / "foldx"),
                 "--out", str(root / "out.json"), "--validation-run"],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 3, result.stderr)
            self.assertIn("disabled", result.stderr)
            self.assertFalse((root / "out.json").exists())


if __name__ == "__main__":
    unittest.main()
