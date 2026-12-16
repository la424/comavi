# ADR 0024 Evaluation Summary — `ISDS-v2` (Open MIT Backend Composite Score)

- **Timestamp (UTC):** `2026-12-16T18:25:48Z`
- **Automated Pre-Registered Gate Verdict:** **`I1_HALT_DO_NOT_PROMOTE`** (`I1=FAIL`, `I2=FAIL`, `I3=PASS`)
- **Frozen FoldX `ISDS-v1` Reproduction Max `|diff|`:** `4.99e-09`

## 1. Head-to-Head Comparison (`P46`, `AM39`, & Benign Specificity)

| Method | `P46` AUROC (95% Cluster CI) | `P46` AP | `ΔAUC(ISDS−E)` | `p` vs FoldX (`P46`) | Top-10 / Top-20 (`/21`) | `ρ` vs FoldX | LOSO Min–Max | `AM39` AUROC (`p` vs FX) | Benign Max / Med (`>=0.65` / `>=0.70`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **FoldX_ISDS_v1** | `0.8406` (`0.7057–0.9514`) | `0.8074` | `+0.0269` | `1.0000` | `9/21` / `18/21` | `1.0000` | `0.8120–0.8875` | `0.8111` (`1.0000`) | `0.5024` / `0.3131` (`0` / `0`) |
| **V2-Primary** | `0.7950` (`0.6509–0.9226`) | `0.7956` | `+0.0393` | `0.0383` | `8/21` / `17/21` | `0.9395` | `0.7593–0.8310` | `0.8185` (`0.8125`) | `0.4808` / `0.2570` (`0` / `0`) |
| **V2-S1** | `0.7909` (`0.6496–0.9202`) | `0.7846` | `+0.0518` | `0.0395` | `8/21` / `17/21` | `0.9384` | `0.7544–0.8262` | `0.8185` (`0.8125`) | `0.4659` / `0.2465` (`0` / `0`) |
| **V2-S2** | `0.7950` (`0.6560–0.9149`) | `0.8028` | `+0.0393` | `0.0365` | `8/21` / `17/21` | `0.9102` | `0.7594–0.8310` | `0.8222` (`0.7564`) | `0.5071` / `0.2570` (`0` / `0`) |
| **V2-S3** | `0.7888` (`0.6267–0.9181`) | `0.8133` | `+0.0331` | `0.0259` | `8/21` / `17/21` | `0.8932` | `0.7519–0.8310` | `0.8222` (`0.7692`) | `0.4251` / `0.2341` (`0` / `0`) |

## 2. Top-3 Highest-Scoring Benign Controls (Tier-Bearing `n = 12` of `14` Ledger Benign; `2` BRCT Rows Lack Tier)

- **FoldX_ISDS_v1** (`MLH1 K618E = 0.4774`): `msh2_msh6:N127S`=0.5024 (Tier 2, E=0.338, C=0.667, monomer); `mlh1_pms2:G857A`=0.4565 (Tier 2, E=0.246, C=0.667, complex_context); `cfh_c3b:I62V`=0.4321 (Tier 2, E=0.198, C=0.667, monomer)
- **V2-Primary** (`MLH1 K618E = 0.5750`): `msh2_msh6:N127S`=0.4808 (Tier 2, E=0.295, C=0.667, monomer); `mlh1_pms2:G857A`=0.4654 (Tier 2, E=0.264, C=0.667, monomer); `vwf_gpiba:A1381T`=0.4585 (Tier 2, E=0.250, C=0.667, monomer)
- **V2-S1** (`MLH1 K618E = 0.5566`): `msh2_msh6:N127S`=0.4659 (Tier 2, E=0.265, C=0.667, monomer); `mlh1_pms2:G857A`=0.4515 (Tier 2, E=0.236, C=0.667, monomer); `vwf_gpiba:A1381T`=0.4451 (Tier 2, E=0.224, C=0.667, monomer)
- **V2-S2** (`MLH1 K618E = 0.4917`): `mlh1_pms2:G857A`=0.5071 (Tier 2, E=0.264, C=0.750, monomer); `vwf_gpiba:A1381T`=0.4585 (Tier 2, E=0.250, C=0.667, monomer); `cfh_c3b:I62V`=0.4142 (Tier 2, E=0.162, C=0.667, monomer)
- **V2-S3** (`MLH1 K618E = 0.5476`): `msh2_msh6:N127S`=0.4251 (Tier 2, E=0.295, C=0.667, monomer); `mlh1_pms2:G857A`=0.4051 (Tier 2, E=0.264, C=0.667, monomer); `vwf_gpiba:A1381T`=0.3961 (Tier 2, E=0.250, C=0.667, monomer)

## 3. `P46` Score-Band Enrichment (`FoldX ISDS-v1` vs. `V2-Primary`)

| Score Band | FoldX `ISDS-v1` (`pos/n`, rate) | `V2-Primary` (`pos/n`, rate) |
|---|---:|---:|
| `[0.0, 0.2)` | 0/6 (0.0%) | 1/7 (14.3%) |
| `[0.2, 0.4)` | 4/9 (44.4%) | 4/8 (50.0%) |
| `[0.4, 0.6)` | 4/13 (30.8%) | 2/11 (18.2%) |
| `[0.6, 0.8)` | 7/7 (100.0%) | 14/15 (93.3%) |
| `[0.8, 1.0]` | 8/9 (88.9%) | 2/3 (66.7%) |

## 4. Out-of-Sample Monomer-Only Sanity Check (`2OCJ` Crystal p53 DBD, `n = 28`)

- **All 28 (`1` Zn + `27` non-Zn):** `ThermoMPNN` signed `ρ = 0.7811` (AUROC `>=2.0` = `0.8722`) vs. monomer **`V2-Primary` `ρ = 0.5846`** (`p = 1.09e-03`, AUROC `>=2.0` = **`0.8444`**).
- **Non-Zn 27:** `ThermoMPNN` signed `ρ = 0.8516` (AUROC `>=2.0` = `0.9506`) vs. monomer **`V2-Primary` `ρ = 0.6007`** (`p = 9.22e-04`, AUROC `>=2.0` = **`0.8765`**).
- **Direct Zn-Ligand `C242S` (`ddg_exp = +3.07`):** `comavi_tier = Tier 2` (score `4.0`), `ThermoMPNN raw = -0.3489` (`2x cal = -0.6979`), `isds_v2 = 0.4424` (`E = 0.2182`, `C = 0.6667`), `metal_coordinating = True` (`hetatm_direct`), **`isds_v2_metal_caveat = True`**.

## 5. Gate Breakdown

- **I1 (`FAIL`):** `{"foldx_isds_v1_exact_reproduction": true, "p46_all_finite_bounded": true, "am39_all_finite_bounded": true, "2ocj_all28_rho_ge_0p65": false, "2ocj_nonzn27_rho_ge_0p65": false, "2ocj_c242s_metal_caveat_flagged": true}`
- **I2 (`FAIL`):** `{"p46_auroc_ge_0p78": true, "p46_delta_vs_foldx_ge_neg0p055": true, "p46_perm_p_ge_0p05": false, "p46_composite_beats_energy_alone": true, "p46_spearman_rho_vs_foldx_ge_0p75": true}`
- **I3 (`PASS`):** `{"am39_auroc_ge_0p75": true, "am39_perm_p_ge_0p05": true, "benign_ge_0p65_within_fx_plus_1": true, "benign_ge_0p70_zero": true, "benign_max_within_fx_plus_0p10": true}`
