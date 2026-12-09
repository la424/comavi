# ADR 0023 — Open Neural Energetics Benchmark Adjudication Summary

- **Devices:** ThermoMPNN `cpu` | StaB-ddG `mps` (`mc_samples=20`, `seed=42`)
- **Total Runtime:** `487.36s` (ThermoMPNN `0.0s`, StaB-ddG fold `0.0s`, StaB-ddG bind `484.57s`)
- **Structure Mapping:** `63/63` calibration + `61/61` benchmark (`0` skips)
- **Pre-Registered Verdict (Primary `exp=2.5 kcal/mol` calibrated):** **`O2_LIMITED_EXPERIMENTAL_ONLY`**
- **Secondary Check (`exp=2.0 kcal/mol` calibrated):** **`O2_LIMITED_EXPERIMENTAL_ONLY`**

## 1. External Experimental Calibration (`n = 63`)

| Subset | n | FoldX 5.1 ρ (slope) | Open MIT Raw ρ (slope) | Ensemble 50/50 ρ |
|---|---:|---:|---:|---:|
| All calibration | 63 | 0.4678 (0.413) | 0.5189 (0.279) | 0.5668 |
| Excl. Glu73 | 56 | 0.6076 (0.417) | 0.6509 (0.281) | 0.7105 |
| BRCA1 BRCT (monomer) | 10 | 0.7212 (0.591) | 0.4545 (0.228) | 0.7333 |
| Barnase–barstar (all) | 24 | 0.2988 (0.265) | 0.4005 (0.337) | 0.4123 |
| Barnase–barstar (ex-Glu73) | 17 | 0.5628 (0.226) | 0.6953 (0.301) | 0.7407 |
| TEM1–BLIP | 24 | 0.5026 (0.374) | 0.5217 (0.357) | 0.5522 |
| Hemoglobin tetramer | 5 | 0.8000 (0.720) | 0.9000 (0.324) | 1.0000 |
| All Binding (ex-Glu73) | 46 | 0.5852 (0.382) | 0.6423 (0.283) | 0.6909 |

### Strictly External OLS Calibration Parameters (`ddg_pred = slope * ddg_exp + intercept`)

| Axis / Model | n | Slope | Intercept | Cutoff @ exp=1.0 | Cutoff @ exp=2.0 | Cutoff @ exp=2.5 |
|---|---:|---:|---:|---:|---:|---:|
| Monomer fold (`ThermoMPNN`, `1JNX`) | 10 | 0.2284 | 0.9914 | 1.2197 | 1.4481 | 1.5623 |
| Complex fold (`StaB-ddG stability_finetuned`, `1JNX`) | 10 | 0.2205 | 0.5328 | 0.7533 | 0.9738 | 1.0840 |
| Binding (`StaB-ddG stabddg`, ex-Glu73) | 46 | 0.2827 | 0.5284 | 0.8111 | 1.0938 | 1.2351 |

## 2. Frozen COMAVI Benchmark Head-to-Head (`n = 61` / `56` gradeable)

| Regime | MC (n=56) | SA Energetic (FoldX-matched / All) | Mono / Cx / Bind SA | AUROC AM39 (Max / ISDS) | AUROC P46 Mech (ISDS) | Benign FP (n=14 / n=11) |
|---|---:|---:|---:|---:|---:|---:|
| Frozen FoldX 5.1 (t=2.5 canonical) | 0.6607 (37.0/56) | 0.7468 (59/79) / 0.7629 (74/97) | 19/26 / 17/22 / 19/25 | 0.815 / 0.795 | 0.834 | 0/14 (0/11) |
| Open MIT Raw (t=2.5) | 0.5625 (31.5/56) | 0.6329 (50/79) / 0.6804 (66/97) | 16/26 / 17/22 / 16/25 | 0.812 / 0.766 | 0.804 | 0/14 (0/11) |
| Open MIT Raw (t=2.0) | 0.6250 (35.0/56) | 0.6835 (54/79) / 0.7216 (70/97) | 19/26 / 18/22 / 16/25 | 0.812 / 0.766 | 0.804 | 0/14 (0/11) |
| Open MIT Raw (t=1.0) | 0.6875 (38.5/56) | 0.7722 (61/79) / 0.7938 (77/97) | 21/26 / 15/22 / 21/25 | 0.812 / 0.766 | 0.804 | 1/14 (1/11) |
| Open MIT External-Calibrated (exp=2.5 kcal/mol) | 0.4286 (24.0/56) | 0.6076 (48/79) / 0.6289 (61/97) | 11/26 / 15/22 / 19/25 | 0.653 / 0.731 | 0.823 | 8/14 (6/11) |
| Open MIT External-Calibrated (exp=2.0 kcal/mol) | 0.3661 (20.5/56) | 0.5443 (43/79) / 0.5464 (53/97) | 9/26 / 13/22 / 17/25 | 0.653 / 0.731 | 0.823 | 11/14 (9/11) |
| Open MIT External-Calibrated (ThermoMPNN cx-fold, exp=2.5) | 0.3750 (21.0/56) | 0.5063 (40/79) / 0.5258 (51/97) | 11/26 / 7/22 / 19/25 | 0.526 / 0.711 | 0.859 | 9/14 (7/11) |
| Post-hoc Ensemble (50/50 FoldX + Cal Open MIT, t=2.5) | 0.6964 (39.0/56) | 0.7468 (59/79) / 0.7732 (75/97) | 18/26 / 17/22 / 20/25 | 0.776 / 0.737 | 0.838 | 1/14 (1/11) |

## 3. Pre-Registered Sequential Gate Verdict (`ADR 0023`)

- **O1 (Technical/Sign/Reproducibility):** `PASS`
- **O2 (External Calibration n=63):** `FAIL` — `{'all_63_rho_ge_0p45': True, 'ex_glu73_56_rho_ge_0p55': True, 'brct_10_rho_ge_0p60_and_p_lt_0p05': False, 'binding_ex73_46_rho_ge_0p50_and_p_lt_0p001': True}`
- **O3 (Benchmark Parity @ exp=2.5):** `FAIL` — `{'MC_56_ge_0p60': False, 'SA_energetic_ge_0p70': False, 'AUROC_AM_ge_0p78': False, 'benign_14_fp_le_1': False}`
- **O3 (Secondary Check @ exp=2.0):** `FAIL` — `{'MC_56_ge_0p60': False, 'SA_energetic_ge_0p70': False, 'AUROC_AM_ge_0p78': False, 'benign_14_fp_le_1': False}`
- **Adjudication Outcome:** **`O2_LIMITED_EXPERIMENTAL_ONLY`**
