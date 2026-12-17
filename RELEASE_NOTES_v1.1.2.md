# COMAVI v1.1.2

Paper 1 audit remediation release (`n = 53` graded variants; ADR 0025 Addendum) built strictly on
frozen FoldX 5.1 and open-source MIT ML (`ThermoMPNN` + `StaB-ddG`) energies. This is the release
named in `CITATION.cff`.

The original FoldX-only baseline remains immutably preserved at `v7.7-finalize` (`7f60a4e`), and
`research/chd-study`, `v1.0.0`, `v1.0.2`, `v1.1.0`, and `v1.1.1` remain untouched. Every benchmark
change reflects primary-source erratum verification and ground-truth provenance remediation
documented in `docs/v9/ADR_0025_v14_citation_and_benchmark_rebaseline.md`.

## Headline comparison (v1.1.1 to v1.1.2, 2.5 kcal/mol reference cutoff)

Holding FoldX 5.1 energies fixed across all six historical curation snapshots (from `pre-v7.6`
through `v1.1.1` to `v1.1.2`) moved performance net downward (`0.7193` to `0.6792` on
mechanism-pattern agreement; `reference_outputs/ground_truth_drift_v14.csv`). On the `n = 53`
benchmark (`29` structurally disruptive / `24` non-disruptive), the system-cluster 95% interval on
mechanism-pattern agreement is **0.583–0.788**.

| Metric | v1.1.1 | v1.1.2 |
| --- | --- | --- |
| graded for whole-variant localization | 54 of 61 | **53 of 61** |
| committed axis expectations | 96 rows | **96 rows** |
| mechanism-pattern agreement | 0.6852 (37.0/54) | **0.6792 (36.0/53)** |
| four-output continuity aggregate | 87/121 = 0.719 | **85/120 = 0.708** |
| prioritization population | 44 (23 / 21) | **43 (21 / 22)** |
| priority-score ROC AUC | 0.841 | **0.838** |
| top-20 recovery | 18/23 | **17/21** |
| committed axes / total gradeable | 94 / 121 | **94 / 120** |
| E1–E2 quantitative evidence | 20/33 = 0.606 | **20/32 = 0.625** |
| E3–E5 qualitative or inferred | 38/44 = 0.864 | **37/45 = 0.822** |
| crude contrast, Fisher p | 0.0153 | **0.0670** |
| Mantel-Haenszel OR | 0.489 (p = 0.539) | **0.676 (p = 0.868)** |
| E1 quantitative energetic axes | 18/26 = 0.692 | **18/25 = 0.720** |

## Open-source MIT ML predictors (`ISDS-v2`, uniform 2× calibration)

- **Mechanism-pattern score:** `0.632` (`33.5/53`) vs. FoldX 5.1 `0.679` (`36.0/53`, paired
  permutation `p = 0.520`).
- **Directional agreement:** `56/77` (`0.727`) vs. FoldX 5.1 `57/77` (`0.740`, `p = 1.00`); exact
  raw-sign tie on all `94` committed expectations (`71/94`).
- **Benign controls:** `0/13` false positives across all graded benign controls (`0/11` in
  multi-chain complexes, `0/10` in the `AM36` clinical subset) for both FoldX 5.1 and MIT ML;
  closest MIT benign control is `BRCA1 P1806A` (`1.74 kcal/mol`, margin `0.76 kcal/mol`).
- **Prioritization (`P43`):** `ISDS-v2` ROC AUC `0.805` vs. `ISDS-v1` `0.838`
  (`ΔAUC = −0.033`, `p = 0.226`; gate `I2 = PASS`; Spearman `ρ = 0.939`; average precision `0.788`
  vs. `0.789`).

## New & Fixed

- **Erratum & ground-truth remediation (ADR 0025 Addendum):** Withdrew `troponin_ic / R145G` after
  primary-source erratum verification established that Lindhout et al. 2002 carried a 2003 erratum
  (*Biochemistry* `42(1):238`, `doi:10.1021/bi0251788`) identifying the assayed residue as UniProt
  `R146G` rather than clinical `R145G`; reverted `pi3k / N564D` to `neutral` (`binding` +
  `fold_complex`) while noting the 3-state vocabulary gap for relief of autoinhibition in Discussion;
  recorded `gnomAD v4.1.0` (`accessed 2026-12-16`) and ClinVar VCV accessions on `E4` rows
  (updating `MLH1 V384D` to gnomAD EAS AF `~3.3%` and `TNNI3 P82S` to AFR AF `~2.3%`); deduplicated
  `Miled 2007` in `reference_outputs/citation_registry.csv` (`26` distinct citations); updated
  `VHL L158Q` directness to `inferred`; refined `MLH1 R755W` MAVE basis.
- **Dynamic `S1_Table.xlsx` reference resolver (`scripts/manuscript_ref_resolver.py`):** Replaced
  the legacy hardcoded reference map in `scripts/build_supplement.py` and
  `scripts/verify_si_derived_sheets.py` with dynamic DOI/author-year lookup against
  `docs/COMAVI_manuscript_current.txt` (`98/98` `S1_Table.xlsx` rows verified, `0` mismatches).
- **Figure & governance polish:** Adjusted `Fig 8C` non-alanine missense label placement to clear
  the row-label gutter; added `adjudication_disposition` note to
  `validation/isds_v2/results/ADR0024_evaluation_summary.json`; documented magnitude-only
  attribution (`17/29` sign-aware), `check_citation_provenance.py` scope, and `StaB-ddG` `1JTG`
  chunk-split scatter in manuscript and SI (`PLOS_submission_v14.1/`).

## Archives

Software: DOI `10.5281/zenodo.21284083`. Structures, inputs and outputs: DOI `10.5281/zenodo.25200570`.
