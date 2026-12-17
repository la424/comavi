# COMAVI v1.2.0

FoldX 5.1 `RepairPDB` completion and matched-WT `AnalyseComplex` binding-energy remediation (see
`docs/v9/ADR_0026_v12_repairpdb_and_matched_wt_binding.md`). The curated `n = 53` evidence ledger
(96 committed rows) and all MIT-licensed ML energies (`ThermoMPNN` + `StaB-ddG`) are held 100%
unchanged from `v1.1.3`.

## Fixed

- **FoldX 5.1 matched-WT `AnalyseComplex` (`src/comavi/foldx/execution.py` & `scripts/comavi_v7/foldx_runner.py`):**
  Every `BuildModel` replicate's binding energy is now referenced against its matched `BuildModel`
  wild-type replicate (`IE(mut_i) − IE(WT_i)`) rather than a single pre-BuildModel wild-type
  structure, eliminating baseline relaxation drift in complex binding ΔΔG.
- **Hard failure on `RepairPDB` (`scripts/comavi_v7/foldx_runner.py`):** Removed the silent 600 s
  timeout fallback to unrepaired PDBs; `repair_pdb` now defaults to `timeout=None` and raises a
  `RuntimeError` if `RepairPDB` fails or omits `*_Repair.pdb`. Added regression unit tests in
  `tests/v8/test_foldx_execution.py` and `tests/v9/test_foldx_v7_runner_fixes.py`.
- **Clean FoldX 5.1 recompute on all 5 previously timed-out AF3 structures & uniform matched-WT binding:**
  Completed `RepairPDB` + 5-replicate `BuildModel` + matched-WT `AnalyseComplex` on
  `fold_pik3ca_model_0`, `pi3k`, `mlh1_pms2`, `cam_cav12`, and `msh2_msh6`; updated all 8
  already-repaired complexes to exact matched-WT `IE(mut_i) − IE(WT_i)`; verified `2WII` (`cfh_c3b`)
  independently; synced the 5 `2HHB` binding points in the 63-variant calibration table. Archived
  the pre-recompute snapshot (`reference_outputs/scored_61var_canonical_pre_v12_20261217.csv`) and
  per-variant audit (`reference_outputs/v12_foldx_repair_matched_wt_audit.csv`).

## Benchmark summary (`v1.2.0`, `n = 53` graded)

| Metric | v1.1.3 | v1.2.0 (current) |
| --- | --- | --- |
| mechanism-pattern agreement | 0.6792 (36.0/53) | **0.6792 (36.0/53)** |
| graded for whole-variant localization | 53 of 61 | **53 of 61** |
| committed axis expectations | 96 rows | **96 rows** |
| four-output continuity aggregate | 85/120 = 0.708 | **78/114 = 0.684** |
| prioritization population | 43 (21 / 22) | **43 (21 / 22)** |
| priority-score ROC AUC | 0.838 | **0.829** |
| top-20 recovery | 17/21 | **16/21** |
| committed axes / total gradeable | 94 / 120 | **94 / 114** |
| E1–E2 quantitative evidence | 20/32 = 0.625 | **19/31 = 0.613** |
| E3–E5 qualitative or inferred | 37/45 = 0.822 | **31/40 = 0.775** |
| crude contrast, Fisher p | 0.0670 | **0.1908** |
| Mantel-Haenszel OR | 0.676 (p = 0.868) | **0.620 (p = 0.763)** |
| E1 quantitative energetic axes | 18/25 = 0.720 | **17/23 = 0.739** |

Whole-target system-cluster 95% interval for mechanism-pattern agreement: 0.583–0.788. FoldX 5.1
and MIT ML (`ThermoMPNN` + `StaB-ddG`, 2× calibrated) tie on FoldX-matched directional agreement
(`50/71 = 0.704`, `p = 1.00`), raw-sign directional agreement (`71/94 = 0.755`, `p = 1.00`),
non-disruptive specificity (`20/24 = 83.3%`), and benign false positives (`0/13`), with
indistinguishable `P43` prioritization ROC AUC (`ISDS-v1 0.829` vs. `ISDS-v2 0.805`, `p = 0.382`,
`ρ = 0.944`).

## Archives

Software: DOI `10.5281/zenodo.21284083`. Structures, inputs and outputs: DOI `10.5281/zenodo.25200570`.
