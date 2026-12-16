# ADR 0025: v14.0 Citation Provenance Audit, Code Fixes, and Benchmark Rebaseline (`n = 54`)

## Status

Accepted (v14.0, branch `rebaseline/v14-audit-remediation`). Amends ADR 0019, ADR 0023, and ADR 0024 for Paper 1 benchmark numbers while holding all FoldX 5.1 energies, MIT ML energies (ThermoMPNN + StaB-ddG), structural-context features, tiers, and ISDS-v1/ISDS-v2 formulas strictly fixed. Historical baseline `v7.7-finalize` (`7f60a4e`) and `research/chd-study` remain untouched.

## Context

An end-to-end citation, provenance, code, and antisymmetry audit of the v13.3 submission identified:

1. **Five ground-truth expectation corrections (F7–F15)** verified directly against primary experimental papers:
   - `mlh1_pms2 K618E` (`binding`: `neutral -> unknown`, withdrawn): primary functional data show reduced/conflicting expression and partial PMS2 interaction loss rather than cleanly preserved binding; variant moves to `structurally_uncommitted` (ungraded; removed from graded benign controls `14 -> 13`).
   - `pi3k N564D` (`fold_complex`: `neutral -> unknown`, withdrawn; `binding`: `neutral -> destab`): Wu et al. 2009 PNAS (`doi:10.1073/pnas.0902369106`) and Jaiswal et al. 2009 Cancer Cell (`doi:10.1016/j.ccr.2009.10.016`) establish disruption of the autoinhibitory p85 iSH2–p110α C2 inter-subunit contact (same interface-activation class as PIK3CA E542K/E545K). Direct non-`either_axis` binding commitment.
   - `troponin_ic R145G` (`binding`: `neutral -> destab`): Lindhout et al. 2002 Biochemistry (`doi:10.1021/bi020100c`) 2D NMR titration of human cTnI inhibitory peptide against cTnC C-domain shows ~4-fold reduced affinity ($K_d = 122 \pm 17\,\mu\text{M}$ vs. $\sim 30\,\mu\text{M}$ WT; $\Delta\Delta G \approx +0.8\text{ kcal/mol}$). Direct non-`either_axis` binding commitment (`E1_quantitative_energetic`, `direct`).
   - `troponin_ic R145Q` (`binding`: `neutral -> unknown`, withdrawn): no direct cTnI–cTnC binding affinity or stability assay exists for R145Q; prior neutral commitment conflated R145Q with R145G; variant moves to `structurally_uncommitted` (ungraded).
   - `mlh1_pms2 L749P` & `Q542L` (`binding` assay label clarified to `PMS2 stabilization / co-IP`; `either_axis` scope remains the exact 6 complex-amount variants `V11G`, `Q542L`, `L749P`, `D351H`, `R361C`, `I500V`).
   - Zero-score-impact DOI/PMID repairs across the full 96-row evidence ledger + ClinVar VCV accessions (`VCV000036691`, `VCV000041632`, `VCV000135039`, `VCV000012421`) recorded on database-backed controls.

2. **Code & CI verification hardening (non-benchmark paths):**
   - Fixed FoldX 5.1 `Average_*.fxout` parser in `src/comavi/monomer/pipeline.py` (`_parse_buildmodel_average_fxout`) where FoldX 5.1 omits the `.pdb` suffix in the `Pdb` column; regression test added in `tests/v9/test_monomer_and_features.py`.
   - Fixed pandas-3 NA comparison defect via `verification/column_compare.py::comavi_same_column` (normalising genuine `None`/`np.nan`/`pd.NA` before stringifying) plus `_cell`/`blank` in `apply_ledger_corrections_v76.py` and `apply_rubric_table3_v11.py`, with unit tests in `verification/test_column_compare.py`.
   - Fixed pandas-3 merge-suffix collision in `scripts/analyze_evidence_stratified_agreement.py`.
   - Added automated citation-provenance gate (`scripts/check_citation_provenance.py --check` against `reference_outputs/citation_registry.csv`) into `scripts/verify_paper1_reproducibility.py` and `.github/workflows/verify.yml`.

3. **Direct/reverse antisymmetry evaluation (63 external calibration comparisons):**
   - Committed FoldX 5.1 (`validation/antisymmetry/out/foldx_antisymmetry_63.csv`), CPU-only deterministic ThermoMPNN + StaB-ddG (`seed=42`, `mc_samples=20`, 146 calls in `validation/antisymmetry/out/ml_antisymmetry_146.jsonl`), and the verified two-stratum summary (`validation/antisymmetry/out/antisymmetry_two_stratum_summary.csv`, verified by `validation/antisymmetry/verify_antisymmetry_summary.py`).

## Decision

1. Archive pre-v14.0 snapshots (`COMAVI_evidence_ledger_pre_v14_20261216.csv` and `scored_61var_canonical.pre_v14_20261216.csv`) to preserve the complete P1 frozen-formula drift record (`pre_v76` through `v14.0`).
2. Apply the 5 approved token updates via `scripts/apply_ledger_corrections_v14.py` while holding all FoldX 5.1 and MIT ML energies strictly fixed (`n = 54` graded: `31` structurally disruptive / `23` non-disruptive; `44` complex variants: `23` structural / `21` no modeled lesion; `96` committed axes in the ledger).
3. Regenerate all downstream `reference_outputs/`, `validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json`, `validation/isds_v2/results/ADR0024_evaluation_summary.json`, `reference_outputs/ground_truth_drift_v14.csv`, `reference_outputs/either_axis_sensitivity_n54.csv`, MAVISp comparator sync tables (`validation/mavisp/`), submission figures (`Fig2`–`Fig8`, `S1`–`S5 Fig` + `SHA256SUMS.txt`), and supplementary tables/text (`S1`–`S3 Table`, `S4 Text`).
4. Update the frozen-v7 boundary manifest (`docs/v8/frozen_v7_paths.json`) per ADR 0019 convention to point at the audited v14.0 rebaseline while preserving `v7.7-finalize` (`7f60a4e`) as the immutable historical archive.

## Consequences

- At the `2.5 kcal/mol` reference cutoff (`n = 54`), FoldX 5.1 yields `MC = 0.6852` (`37.0/54`; balanced `0.7146`), `SA = 87/121 = 0.7190` graded (`87/122 = 0.7131` all-row), detection `22/31`, attribution `19/31`, correct rejection `21/23`.
- Because class balance shifts to `31 D / 23 ND`, the strongest of the 31 structure-blind constant baselines shifts from `"No structural effect detected"` (`0.4259`) to `"Both fold + PPI destabilization"` (`0.4815`), yielding margin `+0.2037` (95% cluster CI `[+0.013, +0.284]`).
- Net P1 frozen-formula ground-truth drift from `pre_v76` (`0.7193`) to `v14.0` (`0.6852`) remains downward (`-0.0341` on MC; `0.7537 -> 0.7131`, `-0.0406` on all-row SA).
- `ISDS-v1` vs. `ISDS-v2` on `P44` (`23` structural / `21` no lesion): ROC AUC `0.8406` vs. `0.7950` (`p = 0.0383`), AP `0.8074` vs. `0.7956`; `AM37` pathogenicity AUROC `0.8111` vs. `0.8185` (`Max|ddG|`: `0.8148` vs. `0.8593`); benign controls `0/13` FP for both (`0/11` tier-bearing, `0/10` AM37), with `BRCA1 P1806A` (`1.7362 kcal/mol`, margin `0.7638`) replacing withdrawn `MLH1 K618E` as the closest MIT benign control.
- **Stress-test permutation fix & manuscript package (`PLOS_submission_v14.0/`):** Added `evidence_axes` to `gt_cols` in `verification/stress_tests.py` so whole-variant non-disruptive controls (`CALM1 D96V`, `N98S`, `F142L`; `SMAD4 I500T`) retain their `structurally_silent` class during label permutation (eliminating 160/2,916 `N/A` drops; null MC `0.3375` → `0.3430 ± 0.0557`, matching independent re-derivation `0.344`). Rebuilt `S1_Text`–`S4_Text`, `S1`–`S3_Table`, `Fig1`–`Fig8`/`S1`–`S5_Fig`, `COMAVI_manuscript_v14.0.docx`, and `docs/COMAVI_manuscript_current.txt` (`35/35` independent headline checks passing).
