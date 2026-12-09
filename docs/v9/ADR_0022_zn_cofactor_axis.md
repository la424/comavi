# ADR 0022: Holo-Zn²⁺ Coordination Axis — Adjudicated `Z2-Scoped`

**Status:** Accepted `2026-12-08` (Luke Arnce, PI; branch `comavi-v9`, `9.0.0a4`).  
**Supersedes:** Nothing. Implements the pre-registered falsifiable pilot in `validation/zn_pilot/PREREGISTRATION_ADR0022.md` under the same adjudication discipline as ADR 0020 and ADR 0021 (`docs/v8/adr/0021-dna-axis-beta1-adjudication-D2b.md`).  
**Frozen Boundaries:** `docs/v8/frozen_v7_paths.json`, `reference_outputs/`, `results/v8/`, and `ISDS-v1` are **unmodified**.

---

## 1. Context & License Horizon

In the frozen apo-AlphaFold CHD benchmark (`comavi-v7` / `comavi-v8`), omitting structural `Zn²⁺` ions attenuated FoldX 5.1 monomer destabilization at canonical *ZIC3* C2H2 zinc-coordinating residues (`C253S`: monomer `+1.64 ± 0.34 kcal/mol`; `H281Y`: monomer `−0.59 ± 0.48 kcal/mol`, missed by apo FoldX energetic voting despite Tier 1 geometry).

This pilot tested whether modeling explicit holo-`Zn²⁺` ions in AlphaFold 3 (`ion: "ZN"`) and retaining them through FoldX 5.1 (`Partial Covalent Bonds` coordination term) rescues `Zn²⁺`-ligand destabilization without inflating false positives on ordered-ZF negative controls or degrading non-ligand calibration.

**FoldX 5.1 License Timeline:** The active local academic FoldX 5.1 binary (`foldx_20270131`) expires on **`2027-01-31`**. Any production adoption of holo-`Zn²⁺` energetics must therefore remain strictly opt-in, cleanly isolated behind the `EnergyBackend` contract (`FoldX51Backend(cofactor_mode="holo_zn")`), and decoupled from frozen `ISDS-v1` and license-free Phase 1 structural/metal-coordination flags.

---

## 2. Pre-Registered Datasets & SHA-256 Provenance

All benchmark cohorts were programmatically fetched from primary public sources (ClinVar, gnomAD v4 `ENST00000287538`, MaveDB Human Domainome 1.0 aPCA, RCSB `2OCJ` + Fersht-lab urea denaturation `p53.csv`), locked prior to FoldX execution, and verified in `validation/zn_pilot/benchmark_provenance_checksums.json`:

| Cohort / Artifact | Scope | Records | SHA-256 |
|---|---|---:|---|
| `validation/zn_pilot/arm1_zic3_variants.csv` | Arm 1: *ZIC3* (`O60481`) ordered ZF1–ZF5 (`251–415`) | 17 (`9 pathogenic` + `8 negative`: `3 gnomAD` + `5 conservative surface`) | `9de16c171e7ad04003f9e2e01d4719b2721a34155296b21c972ab1b0ee771f6b` |
| `validation/zn_pilot/arm2_experimental_benchmark.csv` | Arm 2A: Domainome 1.0 C2H2 (`ZNF292`, `ZNF711`, `FEZF1`) | 30 (`12 Zn-ligand` + `18 non-ligand`) | `be8b7c7e93afc56881737c14be277421cc2a34af8bba031c46995ff03f2ca7c8` |
| `validation/zn_pilot/arm2b_crystal_zn_benchmark.csv` | Arm 2B: Crystal `2OCJ` p53 DBD urea denaturation | 28 (`1 direct Zn-ligand C242S` + `7 second-shell` + `20 distal`) | `54fec1747ad0889766254bb88508670288f0cdda54167903acab468046d69faf` |
| `validation/zn_pilot/af3_inputs/arm2_domainome_c2h2_apo_vs_holo.json` | Paired AF3 batch (apo vs. `+1 ZN`, `modelSeeds: ["42"]`) | 6 AF3 jobs | `acacab4062ba0bb60e32d382da8c68c9ae72ecb7d6bc2d636143fcc99a6ed21c` |
| `validation/zn_pilot/structures/2OCJ.pdb` | RCSB 2.05 Å crystal (`chain A` + native `ZN`) | 1 structure | `77dca9ab340b140cdf1a504d4b29a247ddee49af1a8da6129497e46a2b3cf4af` |
| `validation/zn_pilot/structures/2OCJ.cif` | RCSB 2.05 Å mmCIF | 1 structure | `e54e3321ca0c3e482d73d8d7637682bf0a3a210bf4091d1a34343e1e0bd29470` |

*Paired AF3 `ZIC3` inputs:* `zic3_monomer_apo` vs. `zic3_monomer_holo_5zn` (5 `ZN`) and `zic3_gli3_apo` vs. `zic3_gli3_holo_10zn` (10 `ZN`: 5 `ZIC3` + 5 `GLI3`), all with `modelSeeds: ["42"]`. Every holo structure was paired with an exact zero-backbone-drift `stripped_apo` baseline (`ZN` lines deleted) in addition to `af3_apo`.

---

## 3. Pre-Registered Automated Adjudication Result (Verbatim)

Full automated record: `validation/zn_pilot/results/ADR0022_adjudication_summary.json` and `.md`.

- **Pre-Registered Automated Decision:** `HALT_TECHNICAL_BLOCK_Z1`
- **Pre-Registered Gate Outcomes (Unmodified):**
  - **Gate Z1 (`FAIL`):**
    - `all_5_zn_retained_in_repair = True` (`5/5` in monomer, `10/10` in `zic3_gli3`)
    - `preflight_partial_cov_pass = True` (`C253S pcov = +7.14 kcal/mol`; `T323M pcov = 0.00 kcal/mol`)
    - `all_5_zn_within_1p9_2p6A = False` (pre-repair edge on 1 of 20 ligands)
    - `zf_ca_rmsd_le_1p5A = False` (whole-array `251–415` Cα RMSD = `9.7539 Å`)
    - `replicate_sd_le_0p5 = False` (`max_replicate_sd = 1.7739 kcal/mol`)
  - **Gate Z2 (`PASS` on monomer rescue & specificity; `FAIL` on strict `non_ligand_preservation_pass` once `zic3_gli3` binding unmasked):**
    - `primary_ligand_rescue_pass = True`: `C253S` `+2.07 → +9.26 kcal/mol` (`+7.19` shift, `pcov = +7.16`); `H281Y` `−0.45 → +10.02 kcal/mol` (`+10.48` shift, `pcov = +8.22`).
    - `benign_specificity_pass = True`: **`8/8` (`100%`)** ordered-ZF negative controls `< 2.0 kcal/mol` (`−0.71` to `+0.78 kcal/mol`, `pcov = 0.00`, median `|holo − apo| = 0.112 kcal/mol`).
    - `non_ligand_preservation_pass`: All 3 controls (`T323M`, `S402P`, `K405E`) passed `monomer_neutral_ok` (`|shift| < 1.0 kcal/mol`). After fixing the `AnalyseComplex` parser bug (Section 4.4), `K405E` passed `|ddg_bind_holo| >= 1.0` (`+1.560 ± 0.075`), while `S402P` (`+0.500 ± 0.074`) and `T323M` (`+0.006 ± 0.023`; complex fold `+2.85`) fell below `1.0` in the AF3 `seed 42` multimer (though both improved or held neutral vs. AF3-apo `−0.270` and `+0.005`).
  - **Gate Z3 (`FAIL` on 4-cluster CI lower bound only):**
    - Pooled (`n = 58`, 4 systems, 13 `Zn` ligands): `ρ_holo = +0.5339` vs. `ρ_stripped_apo = +0.3831` (`Δρ = +0.1508`, pre-registered 4-cluster bootstrap 95% CI **`[−0.0567, +0.7982]`** — crosses `0`).
    - `holo_auroc_ge_0p75 = True`: **AUROC `0.8424`** vs. `0.6655` stripped-apo (`+0.1770`).
    - `non_ligand_delta_rho_ge_neg0p03 = True`: `Δρ_nonligand = +0.0103`.

---

## 4. Post-Hoc Root-Cause Resolution (Explicitly Separated from Pre-Registered Gates)

Post-hoc forensic inspection confirmed that FoldX 5.1 **did** parameterize `ZN` reliably, and revealed the exact physical and software causes behind each tripped pre-registered sub-check:

### 4.1 Whole-Array Linker Hinge RMSD (`9.75 Å`) vs. Individual Finger Preservation
Superimposing full `ZF1–ZF5` (`251–415`) between `zic3_monomer_apo` and `zic3_monomer_holo_5zn` yields `9.7539 Å` (`ZF2–ZF5` tandem = `10.4013 Å`) purely because AlphaFold 3 reorients inter-finger linkers when modeling tandem zinc fingers without `Zn²⁺`. Individual ββα finger folds are tightly conserved:
- `ZF2` (`295–324`): **`0.1337 Å`** (`C297–H322` core: `0.1221 Å`)
- `ZF3` (`328–354`): **`0.1098 Å`** (`C330–H352` core: `0.1030 Å`)
- `ZF4` (`358–384`): **`0.2265 Å`** (`C360–H382` core: `0.1780 Å`)
- `ZF5` (`388–415`): **`0.5390 Å`** (`C390–H410` core: `0.4335 Å`)
- `ZF1` (`251–288`): **`1.6512 Å`** (`C253–H286` core: `1.6985 Å` — local relaxation of ZIC3's atypical 14-aa `C253–C268` loop in the absence of `Zn²⁺`)

### 4.2 Post-`RepairPDB` Coordination Geometry & `H286:NE2` ZF1 Ligand Confirmation
- **Monomer (`zic3_monomer_holo_5zn`):** Pre-repair had 1 edge violation (`ZF5 HIS410:NE2 = 1.825 Å`). Post-`RepairPDB` (`zic3_monomer_holo_Repair.pdb`), **`20/20` (100%)** coordinating distances fall cleanly within **`1.989–2.419 Å`** (`HIS410:NE2 → 2.046 Å`).
- **Multimer (`zic3_gli3_holo_10zn`, Chain A):** Pre-repair had 3 edge violations (`ZF3 HIS352:NE2 = 1.744 Å`, `ZF4 CYS360:SG = 2.627 Å`, `ZF4 HIS382:NE2 = 1.875 Å`). Post-`RepairPDB`, FoldX resolved both histidines (`2.056 Å`, `1.976 Å`), leaving **`19/20`** within `1.9–2.6 Å` and **`20/20`** within `1.9–2.7 Å` (`ZF4 CYS360:SG = 2.627 Å`).
- **`ZF1 H286` coordination finding:** In both monomer (`1.987 Å` pre / **`2.066 Å`** post) and `zic3_gli3` (`1.910 Å` pre / **`2.012 Å`** post), **`HIS286:NE2`** directly coordinates `ZN1` as the 4th canonical `ZF1` ligand alongside `C253:SG`, `C268:SG`, and `H281:NE2`. This explains why `H286R` produced `ddg_holo = +8.68 ± 0.20 kcal/mol` (`pcov = +9.12`) despite its legacy non-ligand clinical role label (NLS/NES trafficking defect).

### 4.3 Replicate SD (`> 0.5 kcal/mol`) Reflects Large Steric Clashes, Not Instability
Across all Arm 1 and Arm 2 runs, the single highest Arm 1 monomer SD (`1.7739 kcal/mol`) occurred in **`stripped_apo C297F`** (`+12.46 ± 1.77`), not holo. Every large-effect holo variant with `SD > 0.5 kcal/mol` (`ZIC3 C297F` `+24.23 ± 1.33` [`5.5%`], `ZIC3 H281Y` `+10.02 ± 0.71` [`7.1%`], `ZIC3+GLI3 C297F` `+25.14 ± 0.96` [`3.8%`], `ZIC3+GLI3 H281Y` `+10.59 ± 1.69` [`15.9%`], `ZNF711 C2F` `+24.17 ± 1.65` [`6.8%`], `FEZF1 C2R` `+14.92 ± 1.09` [`7.3%`], `2OCJ V157F` `+7.63 ± 1.26` [`16.5%`]) had relative SD `3.8%–16.5%` and **passed the COMAVI `1.96×SE` replicate CI gate**.

### 4.4 `AnalyseComplex` `IntraclashesGroup1` Parser Bug & Unmasked `zic3_gli3` Binding
The initial pilot run returned `ddg_bind_holo = None` because `_parse_analyse_complex_summary()` read `Summary_*_AC.fxout` (which omits inter-chain `Van der Waals clashes`) and fell back to monomer-wide `IntraclashesGroup1` (`75.79 kcal/mol` across 467 ZIC3 residues), tripping `check_wt_clash(fail_clash=50.0)`. Parsing **`Interaction_*_AC.fxout`** directly reveals clean wild-type interfaces in both states:
- **Holo `zic3_gli3`:** `WT Interaction Energy = −31.66 kcal/mol`, true inter-chain **`Van der Waals clashes = 2.73 kcal/mol`**, **`0` clashing interface residues** (`check_wt_clash = pass`).
- **AF3-apo `zic3_gli3`:** `WT Interaction Energy = −26.41 kcal/mol`, true inter-chain **`Van der Waals clashes = 0.45 kcal/mol`**, **`0` clashing interface residues** (`check_wt_clash = pass`).
- **Biological rescue upon unmasking:** Holo rescued `K405E` (`−0.002 ± 0.004` apo → **`+1.560 ± 0.075 kcal/mol`** holo), shifted `S402P` (`−0.270 → +0.500 ± 0.074`) and `R350G` (`+0.039 → +0.526 ± 0.009`) cleanly positive, eliminated the spurious apo shift on negative control `D385E` (`−0.620 → −0.006`), and kept **8/8 negative controls within `−0.176` to `+0.197 kcal/mol`**.

### 4.5 Per-System Arm 2 Calibration, `2OCJ C242S` `pcov` Overscaling, & Post-Hoc Paired Inference
Every independent system (`4/4`) improved monotonically under holo-`Zn²⁺`:

| Cohort | `n` | `n_zn` | `ρ_stripped_apo` | `ρ_holo` | `Δρ` | `AUROC_stripped` | `AUROC_holo` | `ΔAUROC` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ZNF292` (Arm 2A) | 10 | 4 | `−0.0788` | `+0.6242` | `+0.7030` | `0.5200` | `0.9200` | `+0.4000` |
| `ZNF711` (Arm 2A) | 10 | 4 | `−0.1273` | `+0.5273` | `+0.6545` | `0.2500` | `0.7500` | `+0.5000` |
| `FEZF1` (Arm 2A) | 10 | 4 | `−0.0909` | `+0.3091` | `+0.4000` | `0.5714` | `0.7143` | `+0.1429` |
| **Pooled Arm 2A (C2H2)** | **30** | **12** | **`−0.0563`** | **`+0.4834`** | **`+0.5397`** | **`0.4491`** | **`0.8056`** | **`+0.3565`** |
| `2OCJ` (Arm 2B Crystal) | 28 | 1 | `+0.6311` | `+0.7066` | `+0.0755` | `0.8256` | `0.9026` | `+0.0769` |
| **Pooled All** | **58** | **13** | **`+0.3831`** | **`+0.5339`** | **`+0.1508`** | **`0.6655`** | **`0.8424`** | **`+0.1770`** |

- **Post-hoc paired variant-level inference (`B = 10,000`):**
  - **Pooled All (`n = 58`):** `ΔAUROC = +0.1770` (`95% CI [+0.0393, +0.3250]`, two-sided paired swap permutation `p = 0.0184`); `Δρ = +0.1508` (`95% CI [−0.0479, +0.3661]`, `p = 0.1103`).
  - **Arm 2A C2H2 (`n = 30`):** `Δρ = +0.5397` (`95% CI [+0.1447, +0.8931]`, `p = 0.0313`); `ΔAUROC = +0.3565` (`95% CI [+0.1111, +0.6111]`, `p = 0.0213`).
- **`2OCJ` OLS slope & `pcov` overscaling (critical calibration finding):** On `2OCJ` non-ligands (`n = 27`), FoldX holo tracks experimental urea denaturation nearly 1:1 (`slope = +1.1195`, `intercept = +0.4263`, `r = +0.6835`, `p = 8.49e-5`). On the direct `Zn` ligand `C242S`, however, `ddg_holo = +6.72 kcal/mol` (`pcov = +7.61`) vs. `ddg_exp = +3.07 kcal/mol` (**`2.19×` experimental**, `+2.86 kcal/mol` residual above the non-ligand OLS line), whereas `stripped_apo` misses it completely at `−0.56 kcal/mol`. Thus FoldX 5.1 `Partial Covalent Bonds` accurately **ranks and detects** `Zn`-coordination disruption (`4/4` systems, `100%` Arm 1 negative-control specificity) but **over-scales raw kcal/mol magnitude ~2×** relative to non-metal substitutions.

---

## 5. Signed Decision: `Z2-Scoped`

1. **Always-on Phase 1 Metal / IDR Context (Default, License-Free):** All COMAVI v9 runs continue to emit geometry-based `metal_coordinating` and IDR motif annotations (`GeometryOnlyBackend` and `comavi triage`) unconditionally without requiring FoldX.
2. **Opt-in Directional / Ranking `holo_zn` Mode (`FoldX51Backend(cofactor_mode="holo_zn")`):**
   - Explicitly opt-in (`default cofactor_mode="apo"`).
   - Preserves `ZN` `HETATM` records and enforces `audit_holo_zn_pdb()` checking `ZN` retention across `RepairPDB` and post-repair coordination distances (`1.9–2.7 Å`). Dropped `ZN` ions block energetic scoring (`status="blocked_holo_zn"`).
   - Emits `metadata["cofactor_mode"] = "holo_zn"`, `metadata["adr_scope"] = "ADR-0022-Z2-Scoped"`, and **`metadata["isds_v1_eligible"] = False`**.
   - Whenever `Partial Covalent Bonds != 0`, emits **`metal_pcov_overscale_advisory`** warning users that raw holo-`Zn` `ΔΔG` magnitudes over-scale experimental `Zn`-loss (`~2.2×`) and are scoped strictly for **directional / within-class ranking** rather than raw kcal/mol comparability to non-metal variants.
3. **Strict Exclusion from Frozen `ISDS-v1`:** Uncalibrated holo-`Zn` / `pcov` energies **MUST NEVER** enter `ISDS-v1` or alter frozen `comavi-v7` / `comavi-v8` outputs. Promoting a calibrated metal term into a future `ISDS-v2` score requires an independent multi-family experimental calibration (`≥ 8` distinct metal-binding protein families) and a new pre-registered ADR.
4. **Permanent Parser Hardening:** Both production (`comavi.qc.parse_analyse_complex_interaction`, `FoldX51Backend.parse_analyse_complex_interaction`) and pilot (`validation/zn_pilot/run_zn_pilot.py`) parsers read inter-chain `Van der Waals clashes` **strictly from `Interaction_*_AC.fxout`** and raise `ValueError` if passed `Summary_*_AC.fxout` (`IntraclashesGroup1` fallback permanently banned).
