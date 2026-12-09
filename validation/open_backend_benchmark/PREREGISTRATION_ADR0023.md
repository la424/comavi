# Pre-Registration Manifest: ADR 0023 — MIT-Licensed Open Neural Energetics Benchmark (`ThermoMPNN` + `StaB-ddG`)

**Status:** Pre-registered (locked **before** any full-benchmark inference is executed)  
**Branch:** `comavi-v9` (`9.0.0a4`, branched from `comavi-v8`; `main` @ `7f60a4e` and `docs/v8/frozen_v7_paths.json` unmodified)  
**Date Locked:** 2026-12-08  
**Governance Basis:** Follows the pre-registration and sequential falsifiable-gate discipline of ADR 0020, ADR 0021 (`dna-axis-beta1`), and ADR 0022 (`zn_pilot`).

---

## 1. Strategic Rationale & License Continuity

The canonical COMAVI energetic backend (`FoldX 5.1`, `foldx_20270131`) is proprietary academic software whose active binary expires **`2027-01-31`**. To ensure long-term open-source reproducibility and unblock non-academic / CI users without diluting COMAVI's validated mechanism-classification standard, this study benchmarks two permissive **MIT-licensed** neural ΔΔG models head-to-head against the frozen FoldX 5.1 baselines across COMAVI's exact calibration and mechanism-benchmark suites:

- **Monomer / Complex Folding Axis:** **`ThermoMPNN`** (Dieckhaus et al., *PNAS* 2024; MIT license; `Kuhlman-Lab/ThermoMPNN`, official Megascale-trained checkpoint) — and optionally `StaB-ddG` monomer-folding proxy if natively supported by the upstream repository.
- **Protein–Protein Binding (`ΔΔG_bind`) Axis:** **`StaB-ddG`** (Deng et al., *Nature Communications* / `LDeng0205/StaB-ddG`; MIT license; official SKEMPI/interface-trained checkpoint).

Both models run in an isolated sidecar Python environment (`~/Documents/comavi-isds-release/venv-open-ddg`, with checkpoints cached in `~/.comavi/models/`), keeping core `comavi` lightweight and free of PyTorch runtime dependencies.

---

## 2. Locked Dataset Manifest & SHA-256 Provenance

All evaluation datasets are frozen prior to inference. No variant, label, or ground-truth annotation may be altered during benchmarking.

| Dataset / Artifact | Role & Exact Size | SHA-256 |
|---|---|---|
| `inputs/calibration_measured_values.csv` | **External Experimental Calibration Set (`n = 63`):** BRCA1 BRCT GdmCl fold (`n = 10`, `1JNX`), Barnase–barstar SPR/ITC bind (`n = 24`, `1BRS`, `7` Glu73 outliers), TEM1–BLIP SPR/ITC bind (`n = 24`, `1JTG`), Hemoglobin tetramer assembly (`n = 5`, `2HHB`). Non-overlapping SKEMPI subset: `n = 48` (`n = 41` ex-Glu73). | `f401b00fa1e006ffb367b53bff3c92eec84c2acba95eacf1ca2a762c1051077b` |
| `reference_outputs/scored_61var_canonical.csv` | **Frozen COMAVI Mechanism Benchmark (`n = 61` variants across `14` systems):** `56` gradeable whole-variant mechanism calls (`MC`), `126` per-axis structural-agreement checks (`SA`), `42` pathogenic / `14` benign / `5` VUS; **`n = 47`** AM-matched AUROC set (`36` pathogenic / `11` benign); **`n = 14`** benign specificity set. | `a6ca415c2d333f05beb618bd31248ca24588ae9f697b63688fa203a35be20da4` |
| `reference_outputs/COMAVI_numbers_ledger.json` | Frozen FoldX 5.1 reference metrics ledger. | `0b63016265dad82f03ef54ba6c1dca55997daa0d68e37a530bd3efa87810c3f2` |
| `configs/benchmark_systems.yaml` | Locked 11-system chain/offset/HETATM configuration (plus `brca1_brct` `1JNX`, `cfh_c3b` `2WII`, `vwf_gpiba` `1SQ0`). | `9bc4d3485bbf86e03966a38697917535bf2209520d0d995e02ea838380d1a5f9` |
| `inputs/raw/benchmark_variants_v6.csv` | Frozen benchmark variant input table. | `b94b973ef0c5bf6a9c4b1c6d3b5917a42aa8d40223828cc3501f743639544c44` |

### 2.1 Structure Inventory Status (Audited Prior to Pre-Flight)
- **33 / 36 structures present locally:** All 11 systems from `configs/benchmark_systems.yaml` (31 PDBs in `~/mavis_v8/structures/`), `1JNX_processed.pdb` (`~/mavis_release/supplement/brct/foldx_job/1JNX_processed.pdb`), and `1SQ0_processed.pdb` (`~/comavi_panel_ab/results/vwf_bridge/_preprocessed/1SQ0_processed.pdb`).
- **3 standard RCSB X-ray crystal PDBs fetched cleanly from RCSB (`files.rcsb.org`) into a gitignored cache:** `1BRS` (Barnase–barstar calibration), `1JTG` (TEM1–BLIP calibration), and `2WII` (`cfh_c3b` benchmark; trimmed identically to `2WII_trim.pdb` chain/residue bounds).

---

## 3. Strict Sign-Convention Verification Rule (Pre-Flight Mandatory)

COMAVI defines **positive `ΔΔG > 0` = destabilizing** on BOTH folding (`ΔΔG_fold > 0` = loss of fold stability) and protein–protein binding (`ΔΔG_bind > 0` = weakened binding / increased `K_d`).

Before running any full-benchmark inference, a mandatory **2-structure pre-flight smoke test** MUST verify sign orientation on:
1. **`1JNX` (BRCA1 BRCT monomer, `ThermoMPNN`):** Strongly destabilizing control (`Y1853C`, `measured = +6.04 kcal/mol`) vs. neutral control (`M1663K`, `measured = −0.03 kcal/mol`). Confirm `pred(Y1853C) > pred(M1663K)` and verify whether raw ThermoMPNN output requires sign negation (`sign_multiplier ∈ {+1, −1}`).
2. **`1BRS` (Barnase–barstar complex, `StaB-ddG`):** Strongly destabilizing binding control (`HA102L` / `RA83Q`, `measured = +7.66` / `+5.42 kcal/mol`) vs. neutral/stabilizing control (`DA54A`, `measured = −0.53 kcal/mol`). Confirm `pred(destab) > pred(neutral)` and lock `sign_multiplier ∈ {+1, −1}` in code BEFORE full-sweep execution.

---

## 4. Strict Anti-Leakage Operating-Threshold Selection Rule

To prevent threshold overfitting on the 61-variant COMAVI mechanism benchmark:
1. Any model-specific operating cutoff `t_fold` (for `ThermoMPNN`) and `t_bind` (for `StaB-ddG`) MUST be selected **exclusively** using:
   - The `n = 63` external calibration set (`inputs/calibration_measured_values.csv`, mapping model raw scale onto the `2.5 kcal/mol` equivalent FoldX operating point via OLS / Youden cutoff on `measured_kcal >= 2.0` vs. `< 1.0`), **OR**
   - Nested **leave-one-system-out cross-validation (LOSO-CV)** across the 14 benchmark systems (recording the out-of-fold score when thresholds are fitted solely on the 13 held-out systems).
2. **Never** tune or cherry-pick `t_fold` or `t_bind` on the full `n = 56` COMAVI benchmark labels to inflate `MC`, `SA`, or AUROC. Both the raw `t = 2.5 kcal/mol` threshold and the calibration-derived operating threshold will be reported side by side.

---

## 5. Frozen FoldX 5.1 Reference Baselines & Sequential Decision Gates (`O1` / `O2` / `O3`)

### 5.1 Frozen FoldX 5.1 Baselines (`COMAVI_numbers_ledger.json` & `calibration_measured_values.csv`)
| Metric | Evaluation Set | Frozen FoldX 5.1 Baseline |
|---|---|---:|
| External calibration Spearman `ρ` (all) | `n = 63` (`1JNX`, `1BRS`, `1JTG`, `2HHB`) | **`0.4678`** (`~0.47`) |
| External calibration Spearman `ρ` (ex-Glu73) | `n = 56` (`7` `1BRS` Glu73 excluded) | **`0.6076`** (`~0.61`) |
| External calibration BRCT monomer `ρ` | `n = 10` (`1JNX`) | **`0.7212`** |
| External calibration binding `ρ` (ex-Glu73) | `n = 46` (`1BRS` + `1JTG` + `2HHB`) | **`0.5852`** |
| Whole-variant mechanism concordance (`MC`) | `n = 56` gradeable (`14` systems) | **`0.6607`** (`0.661`, 95% CI `[0.567, 0.764]`) |
| Per-axis structural agreement (`SA`) | Energetic / canonical `SA` | **`0.747`** (`0.706` all incl. tier; `0.756` at `t=2.5`) |
| Pathogenic vs. benign AUROC (AM-matched) | `n = 47` (`36 P / 11 B`) | **`0.818`** (`max|ΔΔG|`) / **`0.834`** (ISDS-v1) |
| Pathogenic vs. benign AUROC (all labeled) | `n = 56` | **`0.842`** (`max|ΔΔG|`) |
| Benign specificity (false-positive rate) | `n = 14` benign benchmark variants | **`14/14` (`0/14` benign FP)** |

### 5.2 Sequential Pre-Registered Gates (`O1` → `O2` → `O3`)

| Gate | Scope | Exact Quantitative Pass Criteria | Outcome on Fail |
|---|---|---|---|
| **O1 — Technical, Sign & Reproducibility Integrity** | Pre-flight (`1JNX` + `1BRS`) + full 63-cal + 61-bench sweep | 1. Both MIT models (`ThermoMPNN`, `StaB-ddG`) execute deterministically with `0` unrecovered crashes across all `63 + 61` variants.<br>2. Pre-flight sign orientation verified (`destabilizing > neutral` on `1JNX` and `1BRS`).<br>3. All inputs pass `check_construct_and_wt()` with exact WT residue match.<br>4. Runtime & device (CPU/MPS) logged cleanly via `StaBddGBackend` adapter. | **HALT (Technical Block):** Do not proceed to clinical/benchmark promotion; retain `experimental_unbenchmarked` status. |
| **O2 — External Experimental Calibration (`n = 63`)** | `inputs/calibration_measured_values.csv` | 1. Pooled `n = 63` Spearman `ρ >= 0.45` (matching FoldX `0.47`) AND ex-Glu73 (`n = 56`) Spearman `ρ >= 0.55` (within `0.06` of FoldX `0.61`).<br>2. Both axes individually positive & significant: BRCT monomer `ρ >= 0.60` (`p < 0.05`) AND binding ex-Glu73 (`n = 46`) `ρ >= 0.50` (`p < 0.001`).<br>3. Anti-leakage operating thresholds (`t_fold`, `t_bind`) derived strictly on calibration set and locked before `O3`. | **EXPERIMENTAL TRIAGE ONLY (`O2-Limited`):** Retain `experimental_benchmarked_calibration_only` label; do **not** endorse as a FoldX 5.1 replacement. |
| **O3 — COMAVI Mechanism Benchmark Parity (`n = 61`)** | `reference_outputs/scored_61var_canonical.csv` (using locked `O2` thresholds or LOSO-CV) | 1. Whole-variant mechanism concordance `MC >= 0.60` (within `~0.06` of FoldX `0.661`) AND per-axis `SA >= 0.70` (vs. FoldX `0.747`).<br>2. AM-matched AUROC (`n = 47`) `>= 0.78` (vs. FoldX `0.818`/`0.834`).<br>3. Benign specificity **`<= 1/14` false positives** (`>= 92.9%`, vs. FoldX `0/14`). | **SCOPED OPEN ALTERNATIVE (`O3-Scoped`):** Ship as validated secondary/screening open backend with explicit per-axis caveat; keep FoldX 5.1 as primary canonical standard while licensed (`<= 2027-01-31`). |

If **O1 + O2 + O3 all PASS**, promote `ThermoMPNN + StaB-ddG` via final signed ADR 0023 to `validation_status = "validated_open_alternative"` (with frozen `ISDS-v1` remaining untouched and any open-backend composite score explicitly versioned as `ISDS-open-v1`).
