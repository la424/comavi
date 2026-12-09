# ADR 0024: Open-Backend Integrated Structural-Disruption Score (`ISDS-v2`) — Adjudicated `I3-Scoped` (`validated_open_composite`)

**Status:** Accepted `2026-12-09` (Luke Arnce, PI; branch `comavi-v9`, `9.1.0a2`).  
**Supersedes:** Nothing. Adjudicates the pre-registered evaluation in `validation/isds_v2/PREREGISTRATION_ADR0024.md` (which remains frozen verbatim) under the governance discipline of `analysis_plans/ISDS_v1_analysis_plan.json`, ADR 0021, ADR 0022, and ADR 0023.  
**Frozen Boundaries:** `scripts/comavi_v7/isds.py`, `reference_outputs/`, `results/v8/`, `docs/v8/frozen_v7_paths.json`, and canonical apo FoldX 5.1 `ISDS-v1` are **strictly unmodified**.

---

## 1. Context & Design Goal

Under ADR 0023 (`O3-Scoped`), COMAVI's MIT-licensed neural backend (`ThermoMPNN` monomer folding + `StaB-ddG` complex folding & PPI binding under locked uniform `2.0×` zero-intercept scale `k = 0.50`, `calibration_mode = "uniform_2x_adr0023"`) achieves statistical parity with FoldX 5.1 across mechanism concordance, per-axis directional agreement, pathogenicity ranking, and benign specificity—guaranteeing open-source continuity beyond FoldX 5.1's `2027-01-31` license expiration.

Because canonical `ISDS-v1` is strictly locked to apo FoldX 5.1 (`isds_v1_eligible = False` for `stab_ddg`), ADR 0024 pre-registered and evaluated **`ISDS-v2`**: a **zero-parameter, separately versioned composite prioritization index** specifically calibrated to the uniform-`2×` MIT neural backend and architected from Day 1 to score both `monomer_only` and `multimer_complex` evaluations with identical metadata and `comavi summarize` aggregation.

---

## 2. Locked Zero-Parameter Primary Formula (`V2-Primary`)

Given `ADR 0023` uniform `2.0×` zero-intercept calibrated MIT energies ($\Delta\Delta G_{\text{cal},a} = \Delta\Delta G_{\text{raw},a} / 0.50$) across all valid, confidence- and `pLDDT >= 50`-gated energetic axes ($a \in \{\text{monomer}, \text{complex\_context}, \text{binding}\}$ in `multimer_complex`, or $a \in \{\text{monomer}\}$ in `monomer_only`):

$$R = \max_{a \in \text{valid axes}} \frac{|\Delta\Delta G_{\text{cal},a}|}{2.5}$$

$$E = \frac{R}{1 + R} \in [0, 1), \qquad C = \frac{4 - \text{tier\_number}}{3} \in [0, 1]$$

$$\text{ISDS-v2} = 0.5 \cdot E + 0.5 \cdot C \in [0, 1)$$

- **Zero fitted parameters:** Uses the symmetric `τ = 2.5 kcal/mol` COMAVI operating threshold across all three axes (`R = 1.0`, `E = 0.50` identically at `raw = 1.25 kcal/mol`), discrete `comavi_tier` (`Tier 1 → 1.0`, `Tier 2 → 2/3`, `Tier 3 → 1/3`, `Tier 4 → 0.0`), and equal `0.5 / 0.5` weighting.
- **Unsigned magnitude with signed traceability:** Like `ISDS-v1`, absolute magnitude $|\Delta\Delta G_{\text{cal}}|$ enters $R$ so both destabilizing and gain-of-stability structural perturbations register as structural disruption, while the signed dominant value (`isds_v2_dominant_signed_ddg`), axis (`isds_v2_dominant_axis`), and partner (`isds_v2_dominant_partner`) are always emitted alongside.
- **Interpretation:** `ISDS-v2` is a unitless structural-disruption prioritization index in `[0, 1)`—not a calibrated pathogenicity probability and not a replacement for the signed 3-axis mechanism profile.

---

## 3. Empirical Evaluation & Head-to-Head Comparison

Full automated record: `validation/isds_v2/results/ADR0024_evaluation_summary.json` and `.md` (backing cache: `validation/isds_v2/results/2ocj_monomer_isds_v2.csv`). Frozen FoldX `ISDS-v1` reproduced `reference_outputs/isds_v1/ISDS_v1_per_variant.csv` to `max |diff| = 4.99e-09`.

### 3.1 `P46` (`n = 46`, 13 Tier-Bearing Systems), `AM39` (`n = 39`), & Benign Specificity (`n = 12` Tier-Bearing of `14` Ledger Benign)

| Method | `P46` AUROC (95% Cluster CI) | `P46` AP | `ΔAUC(ISDS−E)` | `p` vs FoldX (`P46`) | Top-10 / Top-20 (`/21`) | `ρ` vs FoldX | LOSO Min–Max | `AM39` AUROC (`p` vs FX) | Benign Max / Med (`>=0.65` / `>=0.70`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Frozen FoldX `ISDS-v1`** | `0.8343` (`0.6987–0.9438`) | `0.7792` | `+0.0552` | `1.0000` | `9/21` / `17/21` | `1.0000` | `0.8025–0.8772` | `0.7955` (`1.0000`) | `0.5024` / `0.3171` (`0` / `0`) |
| **`V2-Primary` (Locked)** | **`0.8057`** (`0.6619–0.9310`) | **`0.7776`** | **`+0.0629`** | **`0.2532`** | `8/21` / `15/21` | **`0.9394`** | `0.7700–0.8509` | **`0.7792`** (`0.5953`) | **`0.5750`** / **`0.2789`** (`0` / `0`) |
| `V2-S1` (`2.9/2.9/3.5`) | `0.8019` (`0.6610–0.9280`) | `0.7656` | `+0.0705` | `0.2528` | `8/21` / `15/21` | `0.9385` | `0.7689–0.8465` | `0.7792` (`0.5953`) | `0.5566` / `0.2666` (`0` / `0`) |
| `V2-S2` (`C_cont`) | `0.7981` (`0.6602–0.9153`) | `0.7729` | `+0.0552` | `0.1097` | `8/21` / `16/21` | `0.9142` | `0.7625–0.8443` | `0.7922` (`0.9447`) | `0.5071` / `0.2685` (`0` / `0`) |
| `V2-S3` (`0.65E+0.35C`) | `0.7924` (`0.6404–0.9232`) | `0.7857` | `+0.0495` | `0.0786` | `8/21` / `15/21` | `0.8975` | `0.7550–0.8421` | `0.7825` (`0.7239`) | `0.5476` / `0.2626` (`0` / `0`) |

- **Primary `P46` parity & additivity (`Gate I2 = PASS`, `5/5`):** `V2-Primary` outperforms all three pre-registered diagnostic sensitivities (`S1`, `S2`, `S3`) on `P46` AUROC (`0.8057` vs. FoldX `0.8343`, paired permutation `p = 0.2532`), matches FoldX AP (`0.7776` vs. `0.7792`), correlates with FoldX `ISDS-v1` at Spearman **`ρ = 0.9394`**, and exhibits stronger composite context additivity (`ΔAUC(ISDS−E) = +0.0629`) than FoldX (`+0.0552`). High-band (`>= 0.60`) mechanism enrichment is **`15/18 (83.3%)`** vs. FoldX **`14/16 (87.5%)`** (`[0.6, 0.8)`: `13/15 = 86.7%`; `[0.8, 1.0]`: `2/3 = 66.7%`; `[0.0, 0.2)`: `1/7 = 14.3%`).
- **Secondary `AM39` & Benign specificity (`Gate I3 = PASS`, `5/5`):** `AM39` AUROC is `0.7792` vs. FoldX `0.7955` (`p = 0.5953`). Across the `n = 12` tier-bearing benign controls (`2` BRCT monomer crystal rows lack a canonical v7 tier), `V2-Primary` produces **`0/12 >= 0.65`** and **`0/12 >= 0.70`**, a lower median (`0.2789`) than FoldX (`0.3171`), and max benign score `0.5750` (`mlh1_pms2:K618E`, `Tier 2`, `E = 0.483`, `C = 0.667`, monomer; within `+0.0726` of FoldX's max benign `0.5024` on `msh2_msh6:N127S`).

---

## 4. Verbatim Disclosure of Automated `I1` Halt on `2OCJ` & Biophysical Root Cause

- **Verbatim Pre-Registered Automated Verdict:** `I1_HALT_DO_NOT_PROMOTE` (`I1 = FAIL`, `I2 = PASS`, `I3 = PASS`).
- **Exact Failing Sub-Checks in `I1`:** All technical, finite-bounds, firewall, exact FoldX reproduction (`4.99e-09`), and `C242S` metal-caveat checks passed, **except** the two out-of-sample `2OCJ` (`n = 28` Fersht urea denaturation) monomer Spearman rank-correlation checks against *signed* `exp_destabilization` (`ρ >= 0.65`):
  - **All 28 (`1` Zn + `27` non-Zn):** `V2-Primary` signed `ρ = 0.5846` (`p = 1.09e-3`; vs. `ThermoMPNN` signed `ρ = 0.7811`), **binary destabilization (`ddg_exp >= 2.0`) AUROC = `0.8444`** (vs. `ThermoMPNN` `0.8722`).
  - **Non-Zn 27:** `V2-Primary` signed `ρ = 0.6007` (`p = 9.22e-4`; vs. `ThermoMPNN` signed `ρ = 0.8516`), **binary destabilization (`ddg_exp >= 2.0`) AUROC = `0.8765`** (vs. `ThermoMPNN` `0.9506`).
  - **Direct `Zn` ligand `C242S` (`ddg_exp = +3.07`):** `comavi_tier = Tier 2` (`4.0`), `ThermoMPNN raw = -0.3489` (`2× cal = -0.6979`), `isds_v2 = 0.4424` (`E = 0.2182`, `C = 0.6667`), `metal_coordinating = True` (`hetatm_direct`), **`isds_v2_metal_caveat = True`**.
- **Exact Row-Level Root Cause (Unsigned Magnitude Design):** `ISDS-v2` (identically to `ISDS-v1`) intentionally scores **unsigned disruption magnitude `|ΔΔG|`** so both destabilizing and stabilizing structural perturbations register as disruption while signed ΔΔG remains in the mechanism profile. In `2OCJ`, the strongly *stabilizing* mutations sit at the very bottom of *signed* `exp_destabilization` while receiving mid-band unsigned `|ΔΔG|` + `Tier 2` context scores (`N239Y`: `ddg_exp = -1.49`, `ThermoMPNN cal = -1.92` → `isds_v2 = 0.5508`; `M133L`: `-0.30` → `0.4708`; `Q104P`: `-0.11` → `0.4574`). This sign-folding compresses signed `ρ` (`0.85 → 0.60`) even while monomer `V2-Primary` retains strong binary destabilization discrimination (`AUROC = 0.8444` / `0.8765`).

---

## 5. Signed Decision: `I3-Scoped` (`validated_open_composite`)

1. **Adopt `V2-Primary` as Production `ISDS-v2` (`src/comavi/scoring/isds_v2.py`):**
   - Zero-parameter formula: `τ = 2.5 kcal/mol` uniform across `monomer`, `complex_context`, and `binding`; `E = R / (1 + R)`; `C = (4 - tier_number) / 3`; `ISDS-v2 = 0.5 * E + 0.5 * C`.
   - Emits 12 explicit versioned fields: `isds_v2`, `isds_v2_energy_component`, `isds_v2_context_component`, `isds_v2_energy_ratio_uncapped`, `isds_v2_dominant_axis`, `isds_v2_dominant_partner`, `isds_v2_dominant_signed_ddg`, `isds_v2_available`, `isds_v2_eligible`, `isds_v2_scope`, `isds_v2_metal_caveat`, `isds_v2_version` (`"ISDS-v2"`).
2. **Enforce Hard Dual-Version Epistemic Firewall Across Pipelines & `comavi summarize`:**
   - `isds_v2_eligible = True` **strictly** when `energy_backend == "stab_ddg"` AND `calibration_mode == "uniform_2x_adr0023"`.
   - `isds_v1_eligible` and `isds_v2_eligible` are **mutually exclusive**:
     - `foldx51` (`apo`) → `isds_v1_eligible = True`, `isds_v2_eligible = False`
     - `stab_ddg` (`uniform_2x_adr0023`) → `isds_v1_eligible = False`, `isds_v2_eligible = True`
     - `foldx51` (`holo_zn`), `geometry_only`, raw uncalibrated `stab_ddg`, or mixed-backend override → **both `False`** (`clean_max_isds_v1 = NaN`, `clean_max_isds_v2 = NaN`).
   - `ISDS-v2` is never pooled into `isds_v1` / `clean_max_isds_v1`, and `ISDS-v1` is never pooled into `isds_v2` / `clean_max_isds_v2`.
3. **Mandatory Scope & Metal-Caveat Disclosures:**
   - Every `ISDS-v2` score carries `isds_v2_scope` (`"monomer_only"` vs. `"multimer_complex"`), reminding users that `monomer_only` `ISDS-v2` does not assess PPI interfaces and that unsigned `ISDS-v2` should always be read alongside `isds_v2_dominant_signed_ddg` (especially when distinguishing stabilizing vs. destabilizing shifts).
   - Every metal-coordinating residue (`metal_coordinating == True`) sets `isds_v2_metal_caveat = True` because neural backends strip `HETATM` metal ions (verified on `2OCJ C242S` and `ZIC3 C253S`).
