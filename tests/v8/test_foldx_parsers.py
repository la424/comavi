from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from comavi.foldx import (
    FoldXExecutionError,
    parse_buildmodel_dif,
    parse_buildmodel_pdb_list,
    parse_interaction_energy,
    parse_stability_energy,
)


class FoldXParserTests(unittest.TestCase):
    def _file(self, root: Path, name: str, text: str) -> Path:
        path = root / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_buildmodel_named_total_energy_column(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = self._file(
                Path(tmp),
                "Dif_test.fxout",
                "Pdb\tBackbone Hbond\ttotal energy\n"
                "mutant_1.pdb\t0.0\t1.1\n"
                "mutant_2.pdb\t0.0\t1.3\n",
            )
            table = parse_buildmodel_dif(path, expected_runs=2)
        self.assertEqual(table.values, (1.1, 1.3))
        self.assertEqual(table.column_name, "total energy")
        self.assertFalse(table.legacy_fallback_used)

    def test_buildmodel_requires_exact_replicate_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = self._file(
                Path(tmp),
                "Dif_test.fxout",
                "Pdb\ttotal energy\nmutant_1.pdb\t1.1\n",
            )
            with self.assertRaisesRegex(FoldXExecutionError, "expected exactly 2"):
                parse_buildmodel_dif(path, expected_runs=2)

    def test_buildmodel_does_not_guess_headerless_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = self._file(
                Path(tmp),
                "Dif_test.fxout",
                "mutant_1.pdb\t1.1\n",
            )
            with self.assertRaisesRegex(FoldXExecutionError, "recognized energy header"):
                parse_buildmodel_dif(path, expected_runs=1)

    def test_stability_and_interaction_legacy_second_column_are_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            stability = self._file(root, "x_ST.fxout", "x.pdb\t-10.5\n")
            interaction = self._file(
                root,
                "Interaction_x_AC.fxout",
                "x.pdb\tA\tB\t0.0\t0.0\t-20.25\n",
            )
            st = parse_stability_energy(stability)
            ie = parse_interaction_energy(interaction)
        self.assertEqual(st.values, (-10.5,))
        self.assertEqual(ie.values, (-20.25,))
        self.assertTrue(st.legacy_fallback_used)
        self.assertTrue(ie.legacy_fallback_used)

    def test_nonfinite_energies_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = self._file(
                Path(tmp),
                "x_ST.fxout",
                "Pdb\ttotal energy\nx.pdb\tNaN\n",
            )
            with self.assertRaisesRegex(FoldXExecutionError, "no numeric rows"):
                parse_stability_energy(path)

    def test_pdb_list_extracts_exact_mutant_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = self._file(
                Path(tmp),
                "PdbList_test.fxout",
                "WT_input.pdb\tinput_1_0.pdb\n"
                "WT_input.pdb\tinput_1_1.pdb\n",
            )
            names = parse_buildmodel_pdb_list(path, expected_runs=2)
        self.assertEqual(names, ("input_1_0.pdb", "input_1_1.pdb"))


class RealFoldX51ParserContractTests(unittest.TestCase):
    @property
    def fixture(self) -> Path:
        return Path(__file__).parent / "fixtures" / "real_foldx51_contract"

    def test_real_monomer_buildmodel_contract(self) -> None:
        from comavi.foldx import parse_buildmodel_contract

        contract = parse_buildmodel_contract(
            self.fixture / "monomer_Dif.fxout",
            self.fixture / "monomer_Raw.fxout",
            self.fixture / "monomer_PdbList.fxout",
            expected_runs=1,
        )
        self.assertEqual(contract.differences, (13.1689,))
        self.assertEqual(
            contract.mutant_labels,
            ("fold_zic3_model_0_Repair_1.pdb",),
        )
        self.assertLessEqual(contract.maximum_raw_difference_error, 0.002)

    def test_real_complex_buildmodel_contract(self) -> None:
        from comavi.foldx import parse_buildmodel_contract

        contract = parse_buildmodel_contract(
            self.fixture / "complex_Dif.fxout",
            self.fixture / "complex_Raw.fxout",
            self.fixture / "complex_PdbList.fxout",
            expected_runs=1,
        )
        self.assertEqual(contract.differences, (18.2999,))
        self.assertEqual(
            contract.mutant_labels,
            ("fold_zic3_mdfi_model_0_Repair_1.pdb",),
        )

    def test_real_analysecomplex_contract(self) -> None:
        from comavi.foldx import parse_interaction_record

        wildtype = parse_interaction_record(
            self.fixture / "binding_wildtype_Interaction.fxout",
            expected_groups=("A", "B"),
        )
        mutant = parse_interaction_record(
            self.fixture / "binding_mutant_Interaction.fxout",
            expected_groups=("A", "B"),
        )
        self.assertAlmostEqual(wildtype.interaction_energy, -21.0248, places=4)
        self.assertAlmostEqual(mutant.interaction_energy, -20.9355, places=4)
        self.assertAlmostEqual(
            mutant.interaction_energy - wildtype.interaction_energy,
            0.0893,
            places=4,
        )

    def test_real_analysecomplex_rejects_wrong_pair(self) -> None:
        from comavi.foldx import FoldXExecutionError, parse_interaction_record

        with self.assertRaisesRegex(FoldXExecutionError, "requested pair"):
            parse_interaction_record(
                self.fixture / "binding_wildtype_Interaction.fxout",
                expected_groups=("A", "C"),
            )


if __name__ == "__main__":
    unittest.main()


class FoldXStabilityRealFormatTests(unittest.TestCase):
    def test_real_foldx5_headerless_24_column_stability_is_recognized(self) -> None:
        fixture = (
            Path(__file__).parent
            / "fixtures"
            / "foldx5_stability_headerless_24.fxout"
        )
        parsed = parse_stability_energy(fixture)
        self.assertEqual(parsed.values, (674.608,))
        self.assertFalse(parsed.legacy_fallback_used)
        self.assertEqual(parsed.format_name, "foldx5_headerless_24_column")
        self.assertEqual(parsed.column_name, "Total Energy")

    def test_malformed_24_column_stability_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "bad_ST.fxout"
            tokens = ["not_a_pdb"] + ["0"] * 22 + ["1794"]
            path.write_text("\t".join(tokens) + "\n", encoding="utf-8")
            with self.assertRaises(FoldXExecutionError):
                parse_stability_energy(path)
