# dna-axis-beta1 validation: adjudication record

Analysis ID COMAVI-DNA-axis-beta1-2026-11-17. Plan `analysis_plans/DNA_axis_beta1_analysis_plan.yaml` (SHA-256 1444e03d…, unchanged),
amendments A1-A4 in `analysis_plans/DNA_axis_beta1_LOCK.json` (A1/A2 approved by the PI before any result existed).
Frozen set SHA-256 `e2eb975d2f35c2ccd48bac5d2e16f1626315ed0d48f515aa343721206d72dec9` (542 variants, 86 systems, 116 structures).
Analysis script SHA-256 `01cb76f6a7e84076e0879b648e065de80908c57b8316c629a45b8dda684e6b7d` (written and tested on synthetic data before the run; run unchanged).
FoldX 5.1 SHA-256 f8bf3984…; results archive comavi_dna_axis_validation_20261201_143716.zip (SHA-256 8c4cef21…1bdece).
Engine: commit edf0876 for the repaired, single-copy and 513 prepared runs; 4bf3c1e (PR-17b) for 29 prepared re-runs.
Completeness: repaired 542/542, prepared 542/542, single-copy 200/200; 0 failures in the final state.

## Pre-registered outcome: D2b, directional flag only
The decision rule was applied as written; amendment A1 did not change the outcome (`literal_plan_reading_agrees: true`).

| Population | n (systems) | Spearman ρ [95% CI] | AUROC at 1.0 [95% CI] | R1 | R2 | R3 | G6 | Tier |
|---|---|---|---|---|---|---|---|---|
| Primary (all variants) | 542 (86) | 0.213 [0.114, 0.309] | 0.617 [0.554, 0.680] | pass (min ρ 0.197) | pass (ρ 0.862) | pass (median SD 0.032) | pass (LB 0.007) | **weak** |
| Interface ≤ 4.5 Å | 294 (73) | 0.202 [0.071, 0.323] | 0.615 [0.534, 0.691] | pass | pass (ρ 0.914) | pass | fail (LB -0.013) | **none** (weak, lowered by provenance policy) |

- The primary population meets the weak thresholds (ρ ≥ 0.15, AUROC ≥ 0.58; lower bounds > 0 and > 0.5). It is threshold-stable: AUROC 0.620 at 1.5 and 0.670 at 2.0 kcal/mol.
- Primary-provenance only (215 variants, 46 systems): ρ 0.207 [0.050, 0.346], AUROC 0.619, also weak, so no downgrade.
- The interface stratum is weak on all entries, but its primary-provenance subset (133 variants, 40 systems) has an AUROC lower bound of 0.483. Under the plan's provenance policy the interface tier is therefore none, so D2 cannot apply.
- Pearson r 0.220, RMSE 1.51 kcal/mol, average precision 0.405 (base rate 0.282). Sign agreement for |ΔΔG_exp| ≥ 1 is 0.642.

## What FoldX adds beyond geometry
- Paired AUROC difference, FoldX minus DNA contact count: 0.004 [-0.042, 0.054]. Contact count alone reaches AUROC 0.614, so FoldX discriminates no better than counting DNA contacts.
- Partial Spearman ρ given contact count: 0.098 [0.007, 0.188]. The lower bound is only just above 0: a small amount of ranking information beyond geometry.
- Other comparators (AUROC): minimum distance to DNA 0.597, interface membership 0.581, Arg/Lys charge loss 0.594, Grantham 0.550.

## Descriptive strata (not decision-making)
| Stratum | n (units) | ρ [95% CI] | AUROC [95% CI] |
|---|---|---|---|
| interface 3.5 A | 239 (70) | 0.208 [0.082, 0.329] | 0.618 [0.536, 0.700] |
| distal (> 4.5 A) | 248 (59) | 0.126 [-0.002, 0.258] | 0.551 [0.467, 0.637] |
| alanine substitutions | 373 (78) | 0.265 [0.153, 0.372] | 0.632 [0.555, 0.703] |
| non-alanine substitutions | 169 (43) | 0.014 [-0.151, 0.192] | 0.516 [0.424, 0.615] |
| all variants, systems merged at >= 30 % identity | 542 (70) | 0.213 [0.099, 0.320] | 0.617 [0.546, 0.684] |

- **Non-alanine substitutions show no association** (ρ 0.014). The signal comes from the alanine scans (ρ 0.265). CHD missense variants are almost all non-alanine.
- Homology-merged bootstrap (86 systems into 70 clusters at ≥ 30 % identity): unchanged.
- Single-copy versus all-copies mutation in homo-oligomers (n = 200): ρ with measurement 0.184 vs 0.217; single vs all ρ = 0.904.
- Exploratory: adding complex_folding_with_dna lowers ρ (0.177 vs 0.213).
- Per-system ρ: median 0.182; 48 positive, 30 negative, 2 undefined (constant FoldX values).
- Interface flags recomputed on the repaired views agree with the frozen flags for 96.7 % of variants.
- Descriptive D2b operating point (interface residues, FoldX ≥ 1.0 → "weaker binding"): 133 flagged, PPV 0.47 against a base rate of 0.35, sensitivity 0.60, specificity 0.63.

## Interpretation
FoldX 5.1 mutant-minus-WT protein–DNA interaction energy has a weak, robust rank association with measured binding changes. It sits at the low end of published structure-based predictors (SAMPDI-3D r = 0.17; PremPDI 0.36–0.51), passes every robustness gate, and does not exceed DNA-contact geometry in discrimination. The evidence comes from alanine scans; no association is detectable for other substitutions. Under the locked plan, the axis may emit only a qualitative flag for interface residues, with no magnitudes.

## PI adjudication (recorded 2026-12-01)
1. Pre-registered outcome D2b: **accepted** by the PI.
2. Flag labelling: **adopted** by the PI. Every flag carries the validation label from DNA_AXIS_BETA1_ADJUDICATION.json.
3. Non-alanine suppression: **adopted** under PI delegation. This was decided after the results and is conservative (it only removes output); rationale: rho 0.014, AUROC 0.516 for non-alanine substitutions.
4. CHD application: ZIC3 zinc-finger alleles are reported with **DNA contact geometry only**, no flag (non-alanine; 53 %-identity template).

Machine-readable record: DNA_AXIS_BETA1_ADJUDICATION.json (enables production use). Decision document: docs/v8/adr/0021-dna-axis-beta1-adjudication-D2b.md.

Signed: Luke Arnce (PI), 2026-12-01 (approved in review; decisions 3 and 4 delegated)
