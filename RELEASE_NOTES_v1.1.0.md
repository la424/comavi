# COMAVI v1.1.0

Paper 1 release documenting the pre-submission primary-source citation audit, benchmark rebaseline
(`n = 54` graded variants; ADR 0025), FoldX 5.1 monomer parser and pandas 2/3 fixes, and the
two-stratum thermodynamic antisymmetry audit. This is the release named in `CITATION.cff`.

The original FoldX-only baseline remains immutably preserved at branch/tag `v7.7-finalize`
(`7f60a4e`), and the CHD application study remains preserved at `research/chd-study`
(`chd-study-archive`). All FoldX 5.1 and open-source ML energies (`ThermoMPNN` and `StaB-ddG`)
are held strictly fixed from `v1.0.2`; every benchmark change reflects primary-source ground-truth
remediation documented in `docs/v9/ADR_0025_v14_citation_and_benchmark_rebaseline.md`.

## Headline comparison (v1.0.2 to v1.1.0, 2.5 kcal/mol reference cutoff)

Holding FoldX 5.1 energies fixed across all five historical curation snapshots (from `pre-v7.6`
through `v1.0.2` to `v1.1.0`) moved performance net downward (`0.7193` to `0.6852` on
mechanism-pattern agreement; `reference_outputs/ground_truth_drift_v14.csv`). On the `n = 54`
rebaselined benchmark (`31` structurally disruptive / `23` non-disruptive), the system-cluster 95%
interval on mechanism-pattern agreement is **0.603–0.780**.

| Metric | v1.0.2 | v1.1.0 |
| --- | --- | --- |
| graded for whole-variant localization | 56 of 61 | **54 of 61** |
| committed axis expectations | 99 rows | **96 rows** |
| mechanism-pattern agreement | 0.6607 (37.0/56) | **0.6852 (37.0/54)** |
| four-output continuity aggregate | 89/125 = 0.712 | **87/121 = 0.719** |
| prioritization population | 46 (21 / 25) | **44 (23 / 21)** |
| priority-score ROC AUC | 0.834 | **0.841** |
| top-20 recovery | 17/21 | **18/23** |
| committed axes / total gradeable | 97 / 125 | **94 / 121** |
| E1–E2 quantitative evidence | 22/34 = 0.647 | **20/33 = 0.606** |
| E3–E5 qualitative or inferred | 37/45 = 0.822 | **38/44 = 0.864** |
| crude contrast, Fisher p | 0.1161 | **0.0153** |
| Mantel-Haenszel OR | 0.795 (p = 0.976) | **0.489 (p = 0.539)** |
| E1 quantitative energetic axes | 18/25 = 0.720 | **18/26 = 0.692** |

## Open-source MIT ML predictors (`ISDS-v2`, uniform 2× calibration)

- **Mechanism-pattern score:** `0.639` (`34.5/54`) vs. FoldX 5.1 `0.685` (`37.0/54`, paired
  permutation `p = 0.527`).
- **Directional agreement:** `57/77` (`0.740`) vs. FoldX 5.1 `58/77` (`0.753`, `p = 1.00`); exact
  raw-sign tie on all `94` committed expectations (`72/94`).
- **Benign controls:** `0/13` false positives across all graded benign controls (`0/11` in
  multi-chain complexes, `0/10` in the `AM37` clinical subset) for both FoldX 5.1 and MIT ML;
  closest MIT benign control is `BRCA1 P1806A` (`1.74 kcal/mol`, margin `0.76 kcal/mol`).
- **Prioritization (`P44`):** `ISDS-v2` ROC AUC `0.795` vs. `ISDS-v1` `0.841`
  (`ΔAUC = −0.046`, `p = 0.038`; Spearman `ρ = 0.940`; average precision `0.796` vs. `0.807`).

## New & Fixed

- **Primary-source citation provenance gate (`96/96` verified):** Added
  `reference_outputs/citation_registry.csv` and `scripts/check_citation_provenance.py --check`,
  wired into `scripts/verify_paper1_reproducibility.py` (now `13` checks) and `.github/workflows/verify.yml`.
- **Evidence ledger audit remediation (ADR 0025):** Withdrew `MLH1 K618E` (no direct human
  MLH1–PMS2 binding assay; earlier citations tested `K618T`/`K618A`) and `TNNI3 R145Q` (no direct
  cTnI–cTnC affinity assay), corrected `PIK3R1 N564D` and `TNNI3 R145G` binding expectations,
  recorded frozen-formula drift (`reference_outputs/ground_truth_drift_v14.csv`), and exported
  canonical `n = 54` `either_axis` sensitivity (`reference_outputs/either_axis_sensitivity_n54.csv`).
- **Two-stratum thermodynamic antisymmetry audit (`validation/antisymmetry/`):** Committed FoldX 5.1
  (`63` pairs: `r = −0.981`, mean sum `+0.059 kcal/mol`, `p = 0.202`) and deterministic CPU
  ThermoMPNN + StaB-ddG (`146` calls, `seed = 42`) reverse-mutation results and summary
  (`antisymmetry_two_stratum_summary.csv`; documented in `S4 Text`, Section 6 and Table H).
- **FoldX 5.1 `Average_*.fxout` monomer parser fix (`src/comavi/monomer/pipeline.py`):** Fixed
  parsing of FoldX 5.1 `Average_*.fxout` output tables and added regression tests in
  `tests/v9/test_monomer_and_features.py`.
- **Pandas 2/3 NA comparison fix:** Normalized genuine NA/NaN values alongside `"nan"`/`"n/a"`
  strings in `comavi_same_column` so missing values compare consistently under pandas 2 and pandas 3.
- **Stress-test permutation fix (`verification/stress_tests.py`):** Included `evidence_axes` in the
  permuted ground-truth block so whole-variant non-disruptive controls retain their class during
  label permutation (`null MC = 0.3430 ± 0.0557`, matching independent re-derivation `0.344`).

## Archives

Software: DOI `10.5281/zenodo.21284083`. Structures, inputs and outputs: DOI `10.5281/zenodo.25200570`.
