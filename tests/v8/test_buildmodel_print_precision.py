"""BuildModel Raw/Dif cross-check honours FoldX six-significant-digit printing."""
from pathlib import Path

import pytest

from comavi.foldx.parsers import FoldXExecutionError, parse_buildmodel_contract, printed_rounding_bound

HEADER = "Pdb\ttotal energy\tBackbone Hbond\n"


def _write(tmp: Path, raw_rows, dif_rows):
    (tmp / "Raw_view.fxout").write_text("FoldX header\n" + HEADER + "".join(f"{a}\t{b}\t0\n" for a, b in raw_rows))
    (tmp / "Dif_view.fxout").write_text("FoldX header\n" + HEADER + "".join(f"{a}\t{b}\t0\n" for a, b in dif_rows))
    (tmp / "PdbList_view.fxout").write_text("".join(f"{a}\n" for a, _ in dif_rows))
    return tmp / "Dif_view.fxout", tmp / "Raw_view.fxout", tmp / "PdbList_view.fxout"


def test_rounding_bound():
    assert printed_rounding_bound(1748.78) == pytest.approx(0.005)
    assert printed_rounding_bound(-523.412) == pytest.approx(0.0005)
    assert printed_rounding_bound(0.62487) == pytest.approx(5e-7)
    assert printed_rounding_bound(0.0) == 0.0


def test_large_positive_totals_pass(tmp_path):
    # Real FoldX 5.1 values from the prepared 2HMI view (W24F), error 0.00487 > 0.002.
    paths = _write(tmp_path, [("view_1_4.pdb", "1748.78"), ("WT_view_1_4.pdb", "1748.16")],
                   [("view_1_4.pdb", "0.62487")])
    contract = parse_buildmodel_contract(*paths, expected_runs=1)
    assert contract.maximum_raw_difference_error == pytest.approx(0.00487, abs=1e-6)


def test_genuine_disagreement_still_fails(tmp_path):
    paths = _write(tmp_path, [("view_1_0.pdb", "1748.78"), ("WT_view_1_0.pdb", "1748.16")],
                   [("view_1_0.pdb", "0.65")])
    with pytest.raises(FoldXExecutionError, match="disagree"):
        parse_buildmodel_contract(*paths, expected_runs=1)


def test_small_totals_keep_fixed_tolerance(tmp_path):
    paths = _write(tmp_path, [("view_1_0.pdb", "-523.415"), ("WT_view_1_0.pdb", "-524.012")],
                   [("view_1_0.pdb", "0.6")])
    with pytest.raises(FoldXExecutionError):
        parse_buildmodel_contract(*paths, expected_runs=1)
