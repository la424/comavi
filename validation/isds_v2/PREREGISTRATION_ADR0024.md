# Pre-Registration — ADR 0024: Open-Backend Integrated Structural-Disruption Score (`ISDS-v2`)

**Status:** Locked prior to empirical evaluation (`2026-12-09`, branch `comavi-v9`, `9.1.0a1`).  
**Governance Lineage:** Follows the falsifiable pre-registration standard of `analysis_plans/ISDS_v1_analysis_plan.json` (`COMAVI-ISDS-v1-2026-08-21`), ADR 0021 (`DNA` axis), ADR 0022 (`holo_zn` cofactor axis), and ADR 0023 (`ThermoMPNN` + `StaB-ddG` MIT open neural backend, uniform `2.0×` zero-intercept scale `k = 0.50`).  
**Frozen Boundaries:** `scripts/comavi_v7/isds.py`, `reference_outputs/`, `results/v8/`, `docs/v8/frozen_v7_paths.json`, and canonical FoldX 5.1 `ISDS-v1` are **strictly unmodified**.

---

## 1. Strategic Motivation & Epistemic Firewall

Under ADR 0023 (`O3-Scoped`), COMAVI's MIT-licensed neural backend (`ThermoMPNN` monomer folding + `StaB-ddG` complex folding and PPI binding under uniform `2.0×` zero-intercept calibration `k = 0.50`) achieves statistical parity with FoldX 5.1 across mechanism concordance, per-axis directional agreement, and pathogenicity ranking, ensuring open-source continuity beyond FoldX 5.1's `2027-01-31` license expiration. However, `ISDS-v1` is strictly locked to apo FoldX 5.1 (`isds_v1_eligible = False` for `stab_ddg`), leaving open-backend users without a validated integrated prioritization index.

`ISDS-v2` defines a **separately versioned, zero-parameter composite prioritization index** specifically for the validated MIT neural backend (`stab_ddg` + `uniform_2x_adr0023`) designed from Day 1 to score both `monomer_only` and `multimer_complex` runs cleanly with identical metadata and `comavi summarize` aggregation.

**Non-negotiable Epistemic Firewall:**
- `ISDS-v2` is **never** pooled into or aliased with `isds_v1` / `clean_max_isds_v1`.
- `isds_v2_eligible = True` **strictly** when `energy_backend == "stab_ddg"` AND `calibration_mode == "uniform_2x_adr0023"` (and `evaluable == True` / `pLDDT >= 50` with at least one valid energetic axis and valid `comavi_tier`).
- Every `ISDS-v2` output row carries explicit `isds_v2_scope` (`"monomer_only"` vs. `"multimer_complex"`) and `isds_v2_metal_caveat` (warning when `metal_coordinating == True` because neural backends omit coordinated `HETATM` metal ions per ADR 0022 & ADR 0023).
- Like `ISDS-v1`, `ISDS-v2` is a **unitless structural-disruption prioritization index in `[0, 1)`** — NOT a calibrated pathogenicity probability and NOT a replacement for the signed 3-axis mechanism profile. No binary `ISDS-v2` pathogenicity cutoff is fitted or claimed.

---

## 2. Frozen Dataset Provenance & SHA-256 Checksums

All evaluation inputs are frozen prior to execution (zero new training, zero threshold fitting on benchmark labels, zero training-set leakage across all 14 COMAVI benchmark systems and `2OCJ` per ADR 0023 §2.2):

| Artifact | Scope & Size | SHA-256 |
|---|---|---|
| `validation/open_backend_benchmark/results/benchmark_61_open_vs_foldx.csv` | Cached ADR 0023 open-backend predictions (`ThermoMPNN` + `StaB-ddG`, `seed = 42`, `mc_samples = 20`) merged onto canonical 61-variant / 14-system benchmark (`61 × 1,417`). | `a35cdf1cf94dd5a81243eeacad3876ac87dc470b9c0053c995e992801263c3bb` |
| `reference_outputs/scored_61var_canonical.csv` | Frozen canonical FoldX 5.1 benchmark table (`61 × 1,358`, `14` systems). | `a6ca415c2d333f05beb618bd31248ca24588ae9f697b63688fa203a35be20da4` |
| `reference_outputs/isds_v1/ISDS_v1_per_variant.csv` | Locked `P46` primary structural-mechanism prioritization set (`n = 46` tier-bearing multimer variants across `13` tier-bearing systems from the 14-system resource; `21` committed structural mechanism vs. `25` no modeled lesion). | `c70f52cb02bbd9d55f9eaf2d41337d607be87311116060494b83d7c4ab8a1660` |
| `reference_outputs/isds_v1/ISDS_v1_alphamissense_common_set.csv` | Locked `AM39` canonical v11 pathogenicity comparison set (`n = 39`: `28` pathogenic / `11` benign). | `c3a9665f97753d7f1ba18ff4d94ef6e0d7a89daf182919048923a50a4de4e1f4` |
| `validation/zn_pilot/results/arm2_calibration_apo_vs_holo.csv` | Frozen ADR 0022 Arm 2 experimental benchmark (`n = 58` total; contains Arm 2B `TP53_DBD_P04637` / `2OCJ` `n = 28` Fersht-lab urea denaturation set: `1` direct `Zn` ligand `C242S` + `27` non-ligands). | `df3f578a62ba2bb72ad72968cf82d1a1d28bf51e07ff1d48b54fdc272d4aa8c3` |
| `validation/zn_pilot/structures/2OCJ.pdb` | Native holo crystal structure of human p53 DNA-binding domain (`2OCJ`, chain A) used for out-of-sample monomer-only `ISDS-v2` verification. | `77dca9ab340b140cdf1a504d4b29a247ddee49af1a8da6129497e46a2b3cf4af` |

---

## 3. Locked Zero-Parameter Formulas

### 3.1 Primary Pre-Registered Formula (`V2-Primary`)
- **Energetic inputs:** `ADR 0023` locked uniform `2.0×` zero-intercept calibrated MIT energies:
  $$\Delta\Delta G_{\text{cal},a} = \frac{\Delta\Delta G_{\text{raw},a}}{0.50} = 2.0 \cdot \Delta\Delta G_{\text{raw},a}$$
  using `ThermoMPNN` (`thermoMPNN_default.pt`) on `monomer`, `StaB-ddG` (`stability_finetuned.pt`) on `complex_context`, and `StaB-ddG` (`stabddg.pt`, `mc_samples = 20`, `seed = 42`) on each partner `binding` axis, restricted to the exact `pLDDT >= 50` / confidence-gated partner-axis set used by frozen `ISDS-v1` (in `monomer_only` scope, only `monomer` enters `R`).
- **Symmetric operating-cutoff anchor (`τ = 2.5 kcal/mol` on all 3 axes):**
  Because ADR 0023's uniform `2.0×` calibration aligns all three neural axes to the single physical `2.5 kcal/mol` COMAVI operating threshold (without axis-specific FoldX `2.9 / 2.9 / 3.5` asymmetries), `V2-Primary` uses a symmetric, zero-free-parameter anchor `τ = 2.5 kcal/mol` on every axis:
  $$R = \max_{a \in \text{valid axes}} \frac{|\Delta\Delta G_{\text{cal},a}|}{2.5}$$
  $$E = \frac{R}{1 + R} \in [0, 1)$$
  $$C = \frac{4 - \text{tier\_number}}{3} \in [0, 1]$$
  $$\text{ISDS-v2} = 0.5 \cdot E + 0.5 \cdot C \in [0, 1)$$
  where `tier_number ∈ {1, 2, 3, 4}` from `comavi_tier` (Tier 1 → `1.0`, Tier 2 → `2/3`, Tier 3 → `1/3`, Tier 4 → `0.0`). At the `2.5 kcal/mol` operating cutoff (`raw = 1.25`), `R = 1.0` and `E = 0.50` identically on all three axes.
- **Availability gate:** `isds_v2_available = True` iff `tier_number is not None` AND `evaluable` (`pLDDT >= 50`) AND at least one valid energetic axis exists; otherwise `isds_v2 = NA`.

### 3.2 Pre-Registered Diagnostic Sensitivity Variants (Non-Overriding)
Evaluated purely as pre-registered diagnostics; they **cannot** retroactively override `V2-Primary` without an explicit scoped amendment:
1. **`V2-S1` (Legacy `ISDS-v1` Anchors):** Identical to `V2-Primary` except `τ = (2.9, 2.9, 3.5)` kcal/mol for `(monomer, complex_context, binding)`.
2. **`V2-S2` (Continuous Structural Context):** Symmetric `τ = 2.5` with `C_cont = min(1.0, max(0.0, comavi_score / 6.0))`, `0.5 * E + 0.5 * C_cont`.
3. **`V2-S3` (Energy-Weighted Blend):** Symmetric `τ = 2.5` with discrete tier `C` and weights `0.65 * E + 0.35 * C`.

---

## 4. Pre-Registered Statistical Protocol & Sequential Decision Gates (`I1 / I2 / I3`)

- **Bootstrap & Permutation Spec (matching `ISDS_v1_analysis_plan.json`):**
  - `10,000`-draw `protein_system`-cluster percentile bootstrap (`seed = 20260821`; omit single-class draws and report valid draw count) for `P46` AUROC 95% CIs.
  - `10,000`-draw two-sided paired sign-flip permutation test (`seed = 20260821`) on `ΔAUROC = AUROC(candidate) − AUROC(Frozen FoldX ISDS-v1)` for `P46` and `AM39`.
  - Leave-One-System-Out (LOSO) min/max AUROC on `P46`, Top-10 and Top-20 mechanism recovery (`/21`), Spearman `ρ` vs. Frozen FoldX `ISDS-v1`, and 5-bin score-band enrichment (`[0.0, 0.2)`, `[0.2, 0.4)`, `[0.4, 0.6)`, `[0.6, 0.8)`, `[0.8, 1.0]`).

### Sequential Gates

| Gate | Requirement | Pass Criterion |
|---|---|---|
| **I1 — Technical Integrity, Firewall & Out-of-Sample Monomer Sanity** | (a) Exact frozen FoldX `ISDS-v1` reproduction (`max |diff| < 1e-6` vs. `ISDS_v1_per_variant.csv`); `46/46` (`P46`) and `39/39` (`AM39`) finite scores in `[0, 1)`; hard separation from `ISDS-v1`.<br>(b) Out-of-sample monomer-only `2OCJ` (`n = 28`) check via `run_monomer_evaluation` + `ThermoMPNN`: monotonic correlation with experimental `ddg_exp` (`ρ >= 0.65`, `p < 1e-3`) on all 28 and non-Zn 27 variants, AND `C242S` triggers `metal_coordinating = True` + `isds_v2_metal_caveat`. | All technical, firewall, and `2OCJ` checks pass. |
| **I2 — Primary Mechanism Prioritization Parity & Composite Additivity (`P46`)** | On `P46` (`n = 46`, `21` positive / `25` negative):<br>(a) `V2-Primary` AUROC achieves statistical parity with Frozen FoldX `ISDS-v1` (`0.8343`): point AUROC `>= 0.78` (`ΔAUROC >= -0.055`) AND paired permutation `p >= 0.05`.<br>(b) Composite additivity: `AUROC(V2-Primary) > AUROC(E_open)` (context `C` adds value over energy `E` alone).<br>(c) Strong concordance with Frozen FoldX `ISDS-v1`: Spearman `ρ >= 0.75` on `P46`. | All three `P46` criteria pass. |
| **I3 — Secondary Pathogenicity Ranking (`AM39`) & Benign Specificity Guardrail (`n = 14`)** | (a) On `AM39` (`n = 39`), `V2-Primary` AUROC achieves parity with Frozen FoldX `ISDS-v1` (`0.7955`): point AUROC `>= 0.75` AND paired permutation `p >= 0.05`.<br>(b) On the `n = 14` ledger benign set (`n = 12` tier-bearing benign subset): `count(V2-Primary >= 0.65) <= count(FoldX_ISDS_v1 >= 0.65) + 1`, `count(V2-Primary >= 0.70) == 0`, and `max(benign V2-Primary) <= max(benign FoldX ISDS-v1) + 0.10`. | Both `AM39` parity and benign high-band guardrails pass. |

### Pre-Specified Adjudication Outcomes
- **`I3_APPROVED_OPEN_COMPOSITE`:** `I1 = PASS`, `I2 = PASS`, `I3 = PASS` → Adopt `V2-Primary` as canonical `ISDS-v2` for `stab_ddg + uniform_2x_adr0023` across `monomer_only` and `multimer_complex` pipelines and `comavi summarize`.
- **`I2_SCOPED_WITH_CAVEATS`:** `I1 = PASS`, `I2 = PASS`, `I3 = FAIL` → Review specific `AM39` or benign-margin failure (e.g., `MLH1 K618E`); promote only with explicit scoped caveats or formally adjudicate a sensitivity variant.
- **`I1_HALT_DO_NOT_PROMOTE`:** `I1 = FAIL` or `I2 = FAIL` → Do NOT ship `ISDS-v2`; retain 3-axis ΔΔG + COMAVI Tier without a neural composite score.
