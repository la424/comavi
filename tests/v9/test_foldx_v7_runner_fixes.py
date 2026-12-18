from __future__ import annotations

import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))

from comavi_v7 import foldx_runner  # noqa: E402


def _write_mock_foldx(path: Path, body: str) -> Path:
    path.write_text("#!/bin/sh\nset -eu\n" + body + "\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


class LegacyFoldXRunnerFixTests(unittest.TestCase):
    def setUp(self) -> None:
        foldx_runner._REPAIRED_CACHE.clear()

    def tearDown(self) -> None:
        foldx_runner._REPAIRED_CACHE.clear()

    def test_repair_pdb_raises_on_nonzero_exit_never_falls_back(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "complex.pdb"
            pdb.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 90.00           N\nEND\n")
            mock_fx = _write_mock_foldx(root / "mock_fx.sh", "echo 'boom' >&2; exit 2")
            with self.assertRaisesRegex(RuntimeError, "RepairPDB failed"):
                foldx_runner.repair_pdb(pdb, root / "work", mock_fx)
            self.assertNotIn(str(pdb.resolve()), foldx_runner._REPAIRED_CACHE)

    def test_repair_pdb_raises_when_repair_output_missing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "complex.pdb"
            pdb.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 90.00           N\nEND\n")
            mock_fx = _write_mock_foldx(root / "mock_fx.sh", "exit 0")
            with self.assertRaisesRegex(RuntimeError, "did not produce non-empty"):
                foldx_runner.repair_pdb(pdb, root / "work", mock_fx)

    def test_repair_pdb_raises_on_timeout_never_falls_back(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "complex.pdb"
            pdb.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 90.00           N\nEND\n")
            mock_fx = _write_mock_foldx(root / "mock_fx.sh", "sleep 2")
            with self.assertRaisesRegex(RuntimeError, "timed out"):
                foldx_runner.repair_pdb(pdb, root / "work", mock_fx, timeout=1)

    def test_compute_three_axis_ddg_uses_matched_wt_replicates(self) -> None:
        """Verify IE(mut_i) - IE(WT_i) cancels a +6.0 kcal/mol pre-BuildModel offset."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sdir = root / "structures"
            sdir.mkdir()
            (sdir / "mono.pdb").write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n")
            (sdir / "comp.pdb").write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n")

            mock_fx = _write_mock_foldx(
                root / "mock_fx.sh",
                """
cmd=""
pdb=""
runs="1"
for arg in "$@"; do
  case "$arg" in
    --command=*) cmd=${arg#--command=} ;;
    --pdb=*) pdb=${arg#--pdb=} ;;
    --numberOfRuns=*) runs=${arg#--numberOfRuns=} ;;
  esac
done
stem=${pdb%.pdb}
case "$cmd" in
  RepairPDB)
    cp "$pdb" "${stem}_Repair.pdb"
    ;;
  BuildModel)
    printf 'Pdb\\ttotal energy\\n' > "Dif_${stem}.fxout"
    i=0
    while [ "$i" -lt "$runs" ]; do
      m="${stem}_1_${i}.pdb"
      cp "$pdb" "$m"
      cp "$pdb" "WT_${m}"
      printf '%s\\t1.500\\n' "$m" >> "Dif_${stem}.fxout"
      i=$((i + 1))
    done
    ;;
  AnalyseComplex)
    # Pre-BuildModel repaired PDB has IE = +20.0 (e.g. unrelaxed interface),
    # whereas BuildModel matched WT_*_1_i has IE = +14.0 and mut_*_1_i has IE = +16.5.
    # True matched binding DDG = +2.500; buggy unmatched DDG would be -3.500!
    case "$stem" in
      WT_*) ie="14.000" ;;
      *_1_*) ie="16.500" ;;
      *) ie="20.000" ;;
    esac
    printf 'Pdb\\tGroup1\\tGroup2\\tIntraclashesGroup1\\tIntraclashesGroup2\\tInteraction Energy\\n' > "Interaction_${stem}_AC.fxout"
    printf '%s\\tA\\tB\\t0.0\\t0.0\\t%s\\n' "$pdb" "$ie" >> "Interaction_${stem}_AC.fxout"
    ;;
esac
""",
            )

            sys_cfg = SimpleNamespace(
                monomers={"genea": SimpleNamespace(pdb_file="mono.pdb", chain_id="A")},
                multimer=SimpleNamespace(
                    structure_type="AF",
                    pdb_file="comp.pdb",
                    chain_map={"genea": "A"},
                    pairwise_partners={"genea": ["B"]},
                ),
            )
            var = {
                "system": "testsys",
                "gene": "genea",
                "ref_aa": "A",
                "alt_aa": "V",
                "position_mono": 1,
                "position_multi": 1,
            }
            res = foldx_runner.compute_three_axis_ddg(
                var,
                sys_cfg,
                structure_dir=sdir,
                preprocessed_dir=sdir,
                foldx_work_dir=root / "work",
                foldx_binary=mock_fx,
                n_runs=3,
                verbose=False,
            )

        self.assertEqual(res["foldx_errors"], [])
        self.assertAlmostEqual(res["ddg_monomer"], 1.5)
        self.assertAlmostEqual(res["ddg_binding_by_partner"]["B"], 2.5)
        self.assertAlmostEqual(res["wt_ie_repaired_by_partner"]["B"], 20.0)

    def test_build_model_raises_when_fewer_than_n_runs_replicates_complete(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pdb = root / "mono_Repair.pdb"
            pdb.write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n")
            mock_fx = _write_mock_foldx(
                root / "mock_fx.sh",
                """
pdb=""
for arg in "$@"; do
  case "$arg" in --pdb=*) pdb=${arg#--pdb=} ;; esac
done
stem=${pdb%.pdb}
printf 'Pdb\\ttotal energy\\n%s_1_0.pdb\\t1.200\\n%s_1_1.pdb\\t1.300\\n' "$stem" "$stem" > "Dif_${stem}.fxout"
cp "$pdb" "${stem}_1_0.pdb"
cp "$pdb" "${stem}_1_1.pdb"
""",
            )
            with self.assertRaisesRegex(RuntimeError, "returned 2 valid Dif_.*expected 5"):
                foldx_runner.build_model(pdb, "A", "A", 1, "V", root / "work", mock_fx, n_runs=5)

    def test_compute_three_axis_ddg_raises_when_matched_ac_pairs_incomplete(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sdir = root / "structures"
            sdir.mkdir()
            (sdir / "mono.pdb").write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n")
            (sdir / "comp.pdb").write_text("ATOM      1  N   ALA A   1       0.000   0.000   0.000\nEND\n")
            mock_fx = _write_mock_foldx(
                root / "mock_fx.sh",
                """
cmd=""
pdb=""
runs="5"
for arg in "$@"; do
  case "$arg" in
    --command=*) cmd=${arg#--command=} ;;
    --pdb=*) pdb=${arg#--pdb=} ;;
    --numberOfRuns=*) runs=${arg#--numberOfRuns=} ;;
  esac
done
stem=${pdb%.pdb}
case "$cmd" in
  RepairPDB) cp "$pdb" "${stem}_Repair.pdb" ;;
  BuildModel)
    printf 'Pdb\\ttotal energy\\n' > "Dif_${stem}.fxout"
    i=0
    while [ "$i" -lt "$runs" ]; do
      m="${stem}_1_${i}.pdb"
      cp "$pdb" "$m"
      # Deliberately omit WT_* for replicate 4 to simulate partial attrition
      if [ "$i" -lt 4 ]; then cp "$pdb" "WT_${m}"; fi
      printf '%s\\t1.500\\n' "$m" >> "Dif_${stem}.fxout"
      i=$((i + 1))
    done
    ;;
  AnalyseComplex)
    printf 'Pdb\\tGroup1\\tGroup2\\tIntraclashesGroup1\\tIntraclashesGroup2\\tInteraction Energy\\n' > "Interaction_${stem}_AC.fxout"
    printf '%s\\tA\\tB\\t0.0\\t0.0\\t-10.0\\n' "$pdb" >> "Interaction_${stem}_AC.fxout"
    ;;
esac
""",
            )
            sys_cfg = SimpleNamespace(
                monomers={"genea": SimpleNamespace(pdb_file="mono.pdb", chain_id="A")},
                multimer=SimpleNamespace(
                    structure_type="AF",
                    pdb_file="comp.pdb",
                    chain_map={"genea": "A"},
                    pairwise_partners={"genea": ["B"]},
                ),
            )
            var = {
                "system": "testsys",
                "gene": "genea",
                "ref_aa": "A",
                "alt_aa": "V",
                "position_mono": 1,
                "position_multi": 1,
            }
            with self.assertRaisesRegex(RuntimeError, "completed 4/5 valid .*replicate pairs"):
                foldx_runner.compute_three_axis_ddg(
                    var,
                    sys_cfg,
                    structure_dir=sdir,
                    preprocessed_dir=sdir,
                    foldx_work_dir=root / "work",
                    foldx_binary=mock_fx,
                    n_runs=5,
                    verbose=False,
                )


if __name__ == "__main__":
    unittest.main()
