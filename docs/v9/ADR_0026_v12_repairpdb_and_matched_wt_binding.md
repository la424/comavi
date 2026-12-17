# ADR 0026 — v1.2.0 FoldX `RepairPDB` Completion & Matched-WT `AnalyseComplex` Remediation

- **Status:** Accepted
- **Date:** 2026-12-17
- **Branch / Release:** `fix/v12-repairpdb-matched-wt` → `v1.2.0` (manuscript snapshot `PLOS_submission_v14.2/`)
- **Supersedes (FoldX execution & canonical energies):** FoldX 5.1 energies from `v1.0.0`–`v1.1.3` (`753025c`) on the 5 timed-out AF3 structures and unmatched-WT binding energies across all 12 benchmark complexes
- **Strictly frozen:** `reference_outputs/COMAVI_evidence_ledger.csv` (96 rows, `n = 53` graded: `29 D / 24 ND`), `reference_outputs/citation_registry.csv`, all structural-context tiers (`comavi_tier`), and all MIT ML (`ThermoMPNN` / `StaB-ddG`, `open_*`) predicted energies

---

## 1. Context & Root-Cause Discovery

During a diagnostic audit of the legacy FoldX benchmark driver (`scripts/comavi_v7/foldx_runner.py`), two interacting execution defects were identified:

1. **Silent `RepairPDB` timeout fallback (Bug a):** `scripts/comavi_v7/foldx_runner.py::repair_pdb` imposed a hardcoded `timeout=600` s and silently cached and returned the original unrepaired PDB on `TimeoutExpired`, non-zero exit, or absent `*_Repair.pdb`. In the original Paper 1 run, 5 of the largest AlphaFold 3 structures (`>1,000` residues) exceeded 600 s and were killed mid-repair (`*_Repair.fxout` truncated mid-line, no `*_Repair.pdb` written):
   - Monomer: `fold_pik3ca_model_0.pdb` (`1,068` residues; `PIK3CA E542K`, `E545K`, `H1047R`)
   - Complexes: `fold_pik3ca_pik3r1_model_0.pdb` (`pi3k`, `1,792` res), `fold_mlh1_pms2_model_0.pdb` (`mlh1_pms2`, `1,618` res), `fold_calm1_cacna1c_model_0.pdb` (`cam_cav12`, `2,370` res), `fold_msh2_msh6_model_0.pdb` (`msh2_msh6`, `1,763` res)
2. **Unmatched pre-`BuildModel` WT subtraction in `AnalyseComplex` (Bug b):** Both `scripts/comavi_v7/foldx_runner.py::compute_three_axis_ddg` and `src/comavi/foldx/execution.py::_run_binding_pair` (plus secondary `_run_stability_crosscheck`) subtracted a single pre-`BuildModel` wild-type `Interaction Energy` from each `BuildModel` mutant replicate instead of pairing each mutant replicate with its matched `BuildModel` wild-type replicate (`IE(mut_i) − IE(WT_i)`). On unrepaired structures, `BuildModel` neighbor relaxation shifted local wild-type interface energies by up to `−7 kcal/mol`, producing wrong-sign artifacts (e.g., `PIK3CA E545K` `−4.635`, `PIK3CA E542K` `−0.616`, `MLH1 R755W` `−9.664`, and a constant `+0.959 kcal/mol` offset across all 5 `msh2_msh6` variants).

Note: `src/comavi/multimer/pipeline.py`, `src/comavi/monomer/pipeline.py`, and `src/comavi/dna/binding_axis.py` were already clean on both counts.

---

## 2. Code Fixes & Regression Tests

1. **`src/comavi/foldx/execution.py`:** Updated `_run_build_model`, `_run_binding_pair`, and `_run_stability_crosscheck` to resolve every replicate's matched `WT_<mutant>.pdb` and compute `IE(mut_i) − IE(WT_i)` per replicate. Updated mock FoldX fixtures (`tests/v8/fixtures/mock_foldx_scoring.sh`, `mock_foldx_dynamic_groups.sh`, `pr07_runtime`) and added `test_binding_and_stability_subtract_matched_wt_replicates` in `tests/v8/test_foldx_execution.py` verifying invariance to a `−4.5 kcal/mol` pre-`BuildModel` relaxation shift.
2. **`scripts/comavi_v7/foldx_runner.py`:** Removed the 600 s default timeout and silent fallback in `repair_pdb` (now defaults to `timeout=None` and raises `RuntimeError` on failure, timeout, or missing/empty `*_Repair.pdb`), and updated `compute_three_axis_ddg` to compute matched `IE(mut_i) − IE(WT_i)` per replicate while retaining a single repaired-WT `AnalyseComplex` call exclusively for WT clash QC. Added regression suite `tests/v9/test_foldx_v7_runner_fixes.py`.

---

## 3. Post-Repair WT QC (`FoldX 5.1 RepairPDB` + `AnalyseComplex`)

All 5 timed-out AF3 PDBs (byte-for-byte verified against Zenodo DOI `10.5281/zenodo.25200570` `SHA256SUMS.txt`) completed `RepairPDB` cleanly with no timeout kill, and `2WII` (`cfh_c3b`) was independently verified on full protein-only chains A, B, C:

| Structure / System | Repair Time | Pre-Repair `WT IE` | Pre-Repair `VdW clash` | Post-Repair `WT IE` | Post-Repair `VdW clash` |
|---|---:|---:|---:|---:|---:|
| `fold_pik3ca_model_0.pdb` (`pi3k` monomer) | 1,297 s | *(unrepaired)* | — | *(repaired monomer)* | — |
| `fold_pik3ca_pik3r1_model_0.pdb` (`pi3k`) | 3,041 s | +38.170 | 66.51 | −70.197 | 26.42 |
| `fold_mlh1_pms2_model_0.pdb` (`mlh1_pms2`) | 1,540 s | −74.241 | 30.57 | −153.560 | 4.62 |
| `fold_calm1_cacna1c_model_0.pdb` (`cam_cav12`) | 2,874 s | +10.241 | 31.41 | −46.576 | 1.65 |
| `fold_msh2_msh6_model_0.pdb` (`msh2_msh6`) | 2,285 s | −24.516 | 6.35 | −55.909 | 1.88 |
| `2WII_ABC` (`cfh_c3b` verification, C vs AB) | 1,809 s | *(no local raw)* | — | −23.782 | 1.28 |

Fresh 5-replicate `BuildModel` + matched-WT `AnalyseComplex` runs were executed on the 5 newly repaired AF3 structures (23 variant runs: 3 `PIK3CA` monomers + 20 complex variants), and exact matched-WT `IE(mut_i) − IE(WT_i)` binding energies were collected from the cached `WT_*_1_0..4.pdb` files for the 8 already-repaired complexes (`1JM7`, `2HHB` dimer & tetramer, `6XI7`, `smad4_smad3`, `troponin_ic`, `vhl_elonginc`, `1SQ0`). Full `2WII_ABC_Repair` confirmed identical calls on all 3 `cfh_c3b` variants (`R78G`, `R53H`, `I62V`), so `2WII_trim.pdb` stored energies were retained unchanged. The 5 `2HHB` rows in `inputs/calibration_measured_values.csv`, `reference_outputs/COMAVI_delta_calibration_points.csv`, and `validation/open_backend_benchmark/results/calibration_63_open_vs_foldx.csv` were synced to their matched-WT values for exact internal uniformity (`cal63` Spearman `ρ = 0.4678` unchanged; `r = 0.5340`).

---

## 4. Before (`v1.1.3`) vs. After (`v1.2.0`) Benchmark Summary (`n = 53`, `29 D / 24 ND`, Ledger & MIT ML Frozen)

Pre-remediation canonical energies are archived at `reference_outputs/scored_61var_canonical_pre_v12_20261217.csv`; all 79 per-variant old-vs-new energy updates are recorded in `reference_outputs/v12_foldx_repair_matched_wt_audit.csv`.

| Metric (`t25 = 2.5 kcal/mol` unless noted) | `v1.1.3` (Before) | `v1.2.0` (After) |
|---|---:|---:|
| FoldX MC (`n = 53`) | `0.6792` (`36.0/53`) | `0.6792` (`36.0/53`) *(peaks at `0.7075` at `t20`)* |
| FoldX MC cluster 95% CI / strongest of 31 constant labels | `[0.583, 0.788]` / `0.4623` (`+0.217`) | `[0.583, 0.788]` / `0.4623` (`+0.217`, CI `[0.000, 0.286]`, `P(≤0) = 0.032`) |
| Detection / Attribution (magnitude / sign-aware) | `20/29` / `18/29` / `17/29` | `19/29` / `19/29` / `18/29` |
| Non-disruptive specificity (`TN / 24`) / Benign controls (`13`) | `21/24` (`87.5%`, 3 FPs) / `0/13` | `20/24` (`83.3%`, 4 FPs; `H1047R +2.54`) / `0/13` |
| 4-stage ablation ladder (TP / loc mag / FP) | `7/2` → `15/13/3` → `18/15/3` → `20/18/3` | `7/2` → `16/14/3` → `19/16/4` → `19/19/4` |
| Directional agreement — FoldX-matched (FoldX vs MIT) | `57/77` (`0.740`) vs `56/77` (`0.727`), `p = 1.00` | `50/71` (`0.704`) vs `50/71` (`0.704`), `p = 1.00` |
| Directional agreement — raw sign (`n = 94`, FoldX vs MIT) | `71/94` (`0.755`) vs `71/94` (`0.755`), `p = 1.00` | `71/94` (`0.755`) vs `71/94` (`0.755`), `p = 1.00` |
| 4-output SA (graded / all-row) | `85/120` (`0.708`) / `85/121` (`0.702`) | `78/114` (`0.684`) / `78/115` (`0.678`) |
| `P43` Priority (`ISDS-v1` vs `ISDS-v2`) ROC AUC | `0.838` vs `0.805` (`Δ = −0.033`, `p = 0.226`) | `0.829` vs `0.805` (`Δ = −0.024`, `p = 0.382`, `ρ = 0.944`) |
| `P43` AP / Top-10 / Top-20 / Gates I2 & I3 | `0.789` vs `0.788` / `9` vs `8` / `17` vs `16` / PASS | `0.779` vs `0.788` / `9` vs `8` / `16` vs `16` / PASS (5/5, 5/5) |
| `AM36` `Max \|ΔΔG\|` ROC AUC (FoldX vs MIT) | `0.808` vs `0.873` (`p = 0.393`) | `0.850` vs `0.873` (`p = 0.768`) |
| `AM36` `ISDS-v1` vs `ISDS-v2` vs AlphaMissense | `0.812` / `0.831` (`p = 0.469`) / `0.881` | `0.819` / `0.831` (`p = 0.696`) / `0.881` |
| `either_axis` lift (`n = 53`, `t25`) | `0.679` vs `0.623` (`Δ = +0.057`, `+3.0` pts) | `0.679` vs `0.642` (`Δ = +0.038`, `+2.0` pts) |
| MAVISp 2025-10-16 monomer (`n = 31` / `n = 20`) | `ρ = 0.743`, `r = 0.794`, `mean\|Δ\| = 0.97` (`13/20`) | `ρ = 0.742`, `r = 0.810`, `mean\|Δ\| = 0.95` (`13/20`) |

---

## 5. Governance & Boundary Pinning

Per ADR 0019 / ADR 0025 governance, tag `v7.7-finalize` (`7f60a4e`) remains completely untouched as the historical v7 archive, while `validation/benchmark/v14_0_rebaseline_drift_gate.json` and `docs/v8/frozen_v7_paths.json` are rebound to the `v1.2.0` remediation commit so `scripts/verify_frozen_v7_boundary.py` and `scripts/verify_paper1_reproducibility.py` enforce `v1.2.0` integrity going forward.
