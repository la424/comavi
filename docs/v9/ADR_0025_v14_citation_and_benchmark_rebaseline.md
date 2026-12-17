# ADR 0025: v14.0 Citation Provenance Audit, Code Fixes, and Benchmark Rebaseline (`n = 54`)

## Status

Accepted (v14.0, branch `rebaseline/v14-audit-remediation`). Amends ADR 0019, ADR 0023, and ADR 0024 for Paper 1 benchmark numbers while holding all FoldX 5.1 energies, MIT ML energies (ThermoMPNN + StaB-ddG), structural-context features, tiers, and ISDS-v1/ISDS-v2 formulas strictly fixed. Historical baseline `v7.7-finalize` (`7f60a4e`) and `research/chd-study` remain untouched.

## Context

An end-to-end citation, provenance, code, and antisymmetry audit of the v13.3 submission identified:

1. **Five ground-truth expectation corrections (F7–F15)** verified directly against primary experimental papers:
   - `mlh1_pms2 K618E` (`binding`: `neutral -> unknown`, withdrawn): MLH1 K618E lacks a direct human MLH1–PMS2 binding assay (earlier citations characterized K618T and K618A rather than K618E); variant moves to `structurally_uncommitted` (ungraded; removed from graded benign controls `14 -> 13`).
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

## Addendum (v1.1.2 / v14.1 Audit Remediation, `n = 53`)

A follow-up primary-literature and erratum audit of the `v1.1.1` / `v14.0` package identified two ground-truth adjustments and additional provenance/presentation fixes, applied strictly on frozen FoldX 5.1 and MIT ML energies (pre-v1.1.2 ledger archived at `reference_outputs/COMAVI_evidence_ledger_pre_v112_20261216.csv`):

1. **Ground-truth & ledger updates (D1, D2, D4, D5, D9, D10, D13):**
   - `troponin_ic R145G` (`binding`: `destab -> unknown`, withdrawn): Lindhout et al. 2002 carried a published 2003 erratum (*Biochemistry* `42(1):238`, `doi:10.1021/bi0251788`) establishing that the mutated peptide carried UniProt R146G rather than clinical R145G. Withdrawing `R145G` treats `R145G` and `R145Q` symmetrically (`8` excluded candidates total) and removes Lindhout et al. 2002 from the ledger, `citation_registry.csv`, and manuscript references.
   - `pi3k N564D` (`binding`: `destab -> neutral`, `E3_qualitative_experimental`, `direct`; `fold_complex`: restored `neutral`, `E5_inferred_no_axis_assay`, `inferred`): reverted to its v13.3 commitment structure because `N564D` retains global p110α binding and stabilization while relieving C2–iSH2 autoinhibition (Wu et al. 2009; Jaiswal et al. 2009), and the 3-state `destab/neutral/stab` vocabulary gap for relief of autoinhibition is now stated explicitly in Discussion (D12).
   - `gnomAD v4.1.0 (accessed 2026-12-16)` and ClinVar VCV provenance recorded on `E4` rows (`MLH1 V384D` updated from tumor-cohort `~8.9%` to gnomAD v4.1.0 EAS AF `~3.3%`, `VCV000041632`; `TNNI3 P82S` updated to gnomAD v4.1.0 AFR AF `~2.3%`, `VCV000012421`; `PMS2 G857A`, `PIK3R1 M326I`); `Miled 2007` deduplicated in `citation_registry.csv` (`26` distinct citations); `VHL L158Q` directness updated `direct -> inferred` (`Ohh 1999` synthetic-peptide competition tested `L158A/V/P`); `MLH1 R755W` basis refined with Larsen-Ledet 2025 Y2H `+0.617` and DHFR-PCA `-0.334`.

2. **Recomputed `n = 53` benchmark (`29 D / 24 ND`; `P43: 21 D / 22 ND`; `AM36: 26 P / 10 B`; `13/11/10` benign controls):**
   - FoldX 5.1 (`2.5 kcal/mol`): `MC = 0.6792` (`36.0/53`, 95% cluster CI `0.583–0.788`, balanced `0.6961`; strongest structure-blind baseline `"Both fold + PPI destabilization"` `0.4623` [`24.5/53`], margin `+0.2170`, 95% CI `[0.000, +0.286]`, `P(≤0) = 0.032`); detection `20/29`, attribution `18/29` (sign-aware `17/29`, excluding `PIK3CA E545K` predicted at `-4.63 kcal/mol`; D3), correct rejection `21/24` (`87.5%`, `3` FP: `MSH2 A636P`, `MSH2 C697F`, `PIK3R1 N564D`); `0/13` benign FPs; `either_axis` sensitivity `0.6792` vs `0.6226` (`Δ = +0.0566`, `+3.0` pts); net P1 frozen-formula drift from `pre_v76` (`0.7193`) to `v1.1.2` (`0.6792`) is `-0.0401` (`-0.0512` on all-row SA).
   - `ISDS-v1` vs `ISDS-v2` on `P43`: ROC AUC `0.8377` vs `0.8052` (`ΔAUC = -0.0325`, paired permutation `p = 0.2264`, gate `I2 = PASS`), AP `0.7890` vs `0.7884`, Spearman `ρ = 0.9387`, Top-10 `9/21` vs `8/21`, Top-20 `17/21` vs `16/21`, `ISDS-v1` exceeds both components in `13/13` LOSO folds; `AM36` pathogenicity AUC `0.8115` vs `0.8308` (`p = 0.4689`; `Max|ddG|`: `0.8077` vs `0.8731`, `p = 0.3926`).
   - Added `adjudication_disposition` note in `ADR0024_evaluation_summary.json`, dynamic manuscript-reference resolver in `scripts/build_supplement.py` (`0` stale `S1_Table.xlsx` reference numbers), `Fig 8C` label spacing fix (D7), `check_citation_provenance.py` scope statement in `S3 Text` Section 5 (D8), `StaB-ddG` `1JTG` chunk-split note in `S4 Text` Section 6 + `PMLR 267:13129–13151; 2025` citation update, and assembled `PLOS_submission_v14.1/`.
