# ADR-0022 Holo-Zn²⁺ Pilot Adjudication Summary

- **Pre-Registered Automated Decision:** `HALT_TECHNICAL_BLOCK_Z1`
- **Rationale:** HALT (Technical Block): FoldX 5.1 did not reliably parameterize AF3 ZN coordinates.

## Pre-Registered Gate Status (Exact, Unmodified)

| Gate | Status | Key Criteria |
|---|---|---|
| **Z1** | `FAIL` | all_5_zn_within_1p9_2p6A=False, all_5_zn_retained_in_repair=True, preflight_partial_cov_pass=True, replicate_sd_le_0p5=False, zf_ca_rmsd_le_1p5A=False |
| **Z2** | `FAIL` | primary_ligand_rescue_pass=True, non_ligand_preservation_pass=False, benign_specificity_pass=True |
| **Z3** | `FAIL` | delta_rho_gt_0_and_ci95_low_gt_0=False, holo_auroc_ge_0p75=True, non_ligand_delta_rho_ge_neg0p03=True |

## Post-Hoc Diagnostic Breakdown (Explicitly Separated from Pre-Registered Gates)

- **Signed Scope Resolution:** `Z2-Scoped` (see `docs/v9/ADR_0022_zn_cofactor_axis.md`)
- **Per-finger Cα RMSD (holo vs. AF3-apo):** full ZF1–ZF5 = `9.7539 Å` (inter-finger linker hinge); individual fingers `ZF2=0.1337 Å`, `ZF3=0.1098 Å`, `ZF4=0.2265 Å`, `ZF5=0.539 Å`, `ZF1=1.6512 Å`.
- **Post-`RepairPDB` ZN Coordination:** monomer `20/20` within `1.9–2.6 Å` (`20/20` within `1.9–2.7 Å`); `ZIC3+GLI3` `19/20` within `1.9–2.6 Å` (`20/20` within `1.9–2.7 Å`).
- **Unmasked `zic3_gli3` Inter-Chain Binding (`Interaction_*_AC.fxout`):** WT IE = `-31.6481 kcal/mol`, true inter-chain VdW clash = `2.7347 kcal/mol` (`qc=pass`); `K405E` `ddg_bind_holo = 1.5601 ± 0.0754` (vs. `-0.0019` apo).
- **Replicate SD > 0.5 kcal/mol records:** `24` across all Arm 1 & Arm 2 states (all large-effect holo hits have relative SD `3.8%–16.5%` and pass the `1.96×SE` CI gate).
- **`2OCJ` OLS Calibration:** non-ligands (`n=27`) holo slope = `1.1195`; `C242S` exp `3.07` vs. holo `6.72` (`2.19×` `pcov` overscaling) vs. stripped-apo `-0.5633`.
- **Post-Hoc Paired Variant-Level Inference (`B = 10,000`):**
  - Pooled All (`n=58`): `Δρ = 0.1508` (`95% CI [-0.0479, 0.3661]`, `p_2s = 0.11029`); `ΔAUROC = 0.177` (`95% CI [0.0393, 0.325]`, `p_2s = 0.0184`).
  - Arm 2A C2H2 (`n=30`): `Δρ = 0.5397` (`95% CI [0.1447, 0.8931]`, `p_2s = 0.0313`); `ΔAUROC = 0.3565` (`95% CI [0.1111, 0.6111]`, `p_2s = 0.0213`).
