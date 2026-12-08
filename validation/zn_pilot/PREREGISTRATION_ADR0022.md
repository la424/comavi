# Pre-Registration Manifest: ADR 0022 — Holo-Zn²⁺ Coordination Axis Pilot (`zn_pilot`)

**Status:** Pre-registered (before AF3 holo-Zn²⁺ structures or FoldX holo runs are executed)  
**Branch:** `comavi-v9` (branched cleanly from `comavi-v8` @ `3da920b`; `main` @ `7f60a4e` and frozen v7/v8 artifacts unmodified)  
**Date Locked:** 2026-12-08  
**Governance Basis:** Follows the pre-registration and falsifiable-gate discipline established by ADR 0020 and ADR 0021 (`dna-axis-beta1`).

---

## 1. Scientific Rationale & Hypothesis

In the committed apo-AlphaFold CHD study (`comavi-v7` / `comavi-v8`), omission of structural `Zn²⁺` ions attenuated FoldX 5.1 monomer destabilization at canonical C2H2 zinc-coordinating residues in *ZIC3*:
- **`ZIC3 C253S`** (ZF1 Cys ligand): monomer `ΔΔG = +1.64 ± 0.34 kcal/mol` (sub-threshold `< 2.0` in monomer; rescued to `+2.51` in `zic3_kpna6` complex fold).
- **`ZIC3 H281Y`** (ZF1 His ligand): monomer `ΔΔG = −0.59 ± 0.48 kcal/mol`, best multimer `+0.85 kcal/mol` (missed by FoldX energetic voting despite Tier 1 geometry).

Meanwhile, the non-coordinating nuclear-trafficking control **`ZIC3 H286R`** (NLS/NES defect; monomer `−0.69`, best multimer `−1.59 kcal/mol`) and the monomer-silent `zic3_gli3` interface disruptors **`ZIC3 K405E`** (`−0.03` monomer, `−4.31` binding) and **`ZIC3 S402P`** (`−1.62` monomer, `−6.58` binding) provide sharp internal specificity controls.

**Central Question:** Does modeling explicit holo-`Zn²⁺` ions in AlphaFold 3 (`ion: "ZN"`) and retaining them through FoldX 5.1 (`Partial Covalent Bonds` coordination term) recover destabilization at `Zn²⁺`-coordinating pathogenic variants without inflating false positives on non-coordinating controls or benign ordered-ZF variants?

---

## 2. Arm 1 — Locked Paired Apo vs. Holo-Zn²⁺ *ZIC3* Pilot

### 2.1 AlphaFold 3 Server Paired Inputs (`validation/zn_pilot/af3_inputs/`)
All paired apo/holo jobs use identical canonical sequences extracted directly from the committed CHD AlphaFold models (`ZIC3` UniProt `O60481`, 467 aa; `GLI3` UniProt `P10071`, 1,580 aa) and identical fixed `modelSeeds: [42]` to minimize stochastic backbone drift:
1. `af3_inputs/zic3_monomer_apo_vs_holo.json`: `zic3_monomer_apo` vs. `zic3_monomer_holo_5zn` (`ZIC3` + 5 `ZN`).
2. `af3_inputs/zic3_gli3_apo_vs_holo.json`: `zic3_gli3_apo` vs. `zic3_gli3_holo_10zn` (`ZIC3` + `GLI3` + `10 ZN`: 5 `ZN` for *ZIC3* C2H2 ZF1–ZF5 + 5 `ZN` for *GLI3* C2H2 ZF1–ZF5).
   - *Multimer stoichiometry verification:* `cif_to_foldx_pdb.py --expected-zn 10` preserves all 10 `ZN` ions on separate single-character ion chains (`501–510`, disjoint from protein chains `A`/`B`) and explicitly verifies that all 5 canonical *ZIC3* C2H2 quartets each coordinate a `ZN` ion within `1.9–2.6 Å`.

### 2.2 Canonical *ZIC3* C2H2 Zinc-Finger Coordination Quartets (UniProt `O60481`)
| Finger | Coordinating Cys Pair | Coordinating His Pair | Pathogenic Control Overlap |
|---|---|---|---|
| **ZF1** | `C253`, `C268` | `H281`, `H286` | `C253S` (Cys), `H281Y` (His), `H286R` (His/NLS) |
| **ZF2** | `C297`, `C302` | `H318`, `H322` | `C297F` (Cys), `H318N` (His), `T323M` (adjacent linker) |
| **ZF3** | `C330`, `C335` | `H348`, `H352` | `R350G` (intra-His loop) |
| **ZF4** | `C360`, `C365` | `H378`, `H382` | *(ordered benign control region)* |
| **ZF5** | `C390`, `C393` | `H406`, `H410` | `S402P` (α-helix), `K405E` (α-helix) |

### 2.3 Locked Pathogenic Controls (`n = 9` Evaluable *ZIC3* Controls)
| Variant | ZF Role | Committed Apo Monomer ΔΔG (kcal/mol) | Committed Apo Best Multimer ΔΔG (kcal/mol) | Committed Apo ISDS-v1 | Pre-Registered Holo Expectation |
|---|---|---:|---:|---:|---|
| `ZIC3 C253S` | ZF1 Zn-ligand (Cys) | `+1.64 ± 0.34` | `+2.51` (`kpna6` fold) | `0.732` | **Primary rescue target:** monomer ΔΔG ≥ `+2.0`, positive shift ≥ `+1.5`, non-zero Partial Covalent Bonds |
| `ZIC3 H281Y` | ZF1 Zn-ligand (His) | `−0.59 ± 0.48` | `+0.85` (`tcf7l1` fold) | `0.613` | **Primary rescue target:** monomer ΔΔG ≥ `+2.0`, positive shift ≥ `+1.5`, non-zero Partial Covalent Bonds |
| `ZIC3 H286R` | ZF1 His / NLS-NES | `−0.69 ± 0.90` | `−1.59` (`kpna1` fold) | `0.344` | **Diagnostic watch:** coordinates ZF1 Zn in WT yet clinically manifests NLS/NES trafficking defect; record Partial Covalent Bonds separately |
| `ZIC3 C297F` | ZF2 Zn-ligand (Cys) | `+12.11 ± 3.26` | `+15.73` (`mdfi` fold) | `0.922` | Remains strongly destabilizing (`≥ +2.0`), non-zero Partial Covalent Bonds |
| `ZIC3 H318N` | ZF2 Zn-ligand (His) | `+1.44 ± 0.07` | `−3.02` (`gli3` bind) | `0.732` | Expected monomer rescue (`≥ +2.0`) while preserving `zic3_gli3` binding signal |
| `ZIC3 T323M` | ZF2–ZF3 linker (non-ligand) | `+0.48 ± 0.24` | `−4.50` (`gli3` bind) | `0.615` | **Non-ligand control:** Partial Covalent Bonds ≈ `0.0`; monomer remains sub-threshold; preserves `gli3` bind |
| `ZIC3 R350G` | ZF3 intra-His loop | `+2.65 ± 0.27` | `−9.56` (`gli3` bind) | `0.866` | Remains destabilizing / interface-disrupting |
| `ZIC3 S402P` | ZF5 α-helix (non-ligand) | `−1.62 ± 0.05` | `−6.58` (`gli3` bind) | `0.660` | **Non-ligand interface control:** preserves monomer-silent / `gli3` bind separation |
| `ZIC3 K405E` | ZF5 α-helix (non-ligand) | `−0.03 ± 0.01` | `−4.31` (`gli3` bind) | `0.609` | **Non-ligand interface control:** Partial Covalent Bonds ≈ `0.0`; preserves monomer-silent / `gli3` bind separation |

### 2.4 Ordered-ZF Negative Controls (`n = 8` Locked — `validation/zn_pilot/arm1_zic3_variants.csv`)
Selection criteria (programmatically audited via `validation/zn_pilot/build_zn_pilot_benchmarks.py` against ClinVar E-utilities, gnomAD v4 GraphQL canonical transcript `ENST00000287538`, and `fold_zic3_model_0.cif`, SHA-256 prefix `92f4cc1c33919532`):
- **ClinVar Benign / Likely Benign in ordered ZF1–ZF5 (`251–415`):** `0` alleles currently classified B/LB (reflecting strong purifying selection on X-linked *ZIC3* C2H2 domains).
- **gnomAD v4 hemizygous population controls (`n = 3`, `control_source = "gnomad"`):** Canonical `ENST00000287538` missense variants in `251–415` with `AC >= 2`, `ac_hemi >= 1`, `min_zn_pocket_dist > 8.0 Å`, `pLDDT >= 74`, non-coordinating, zero ClinVar P/LP overlap, spanning 3 distinct zinc fingers.
- **Conservative solvent-exposed surface controls (`n = 5`, `control_source = "conservative_surface_control"`):** One per zinc finger (`ZF1–ZF5`), strictly satisfying `rSASA > 0.45`, `min_zn_pocket_dist > 8.0 Å` from all 5 `ZN` pockets, `Grantham <= 45`, `pLDDT >= 76`, WT verified against `fold_zic3_model_0.cif`.

| Slot | Variant (`ZIC3`) | ZF Region | `control_source` | GRCh38 Allele / Provenance | `pLDDT` | `rSASA` | `d_ZN` (Å) | Grantham | Status |
|---|---|---|---|---|---:|---:|---:|---:|---|
| N1 | `A259V` | ZF1 (`259`) | `gnomad` | `chrX-137567467-C-T` (`AC=2`, `hemi=1`, `AF=1.82e-6`) | `74.11` | `0.663` | `12.60` | `64` | **Locked** |
| N2 | `K265R` | ZF1 (`265`) | `conservative_surface_control` | Surface conservative `K->R` | `76.77` | `0.558` | `12.39` | `26` | **Locked** |
| N3 | `S308A` | ZF2 (`308`) | `gnomad` | `chrX-137567613-T-G` (`AC=2`, `hemi=1`, `AF=1.65e-6`) | `93.34` | `0.463` | `9.68` | `99` | **Locked** |
| N4 | `K310R` | ZF2 (`310`) | `conservative_surface_control` | Surface conservative `K->R` | `91.92` | `0.720` | `12.55` | `26` | **Locked** |
| N5 | `K356R` | ZF3 (`356`) | `conservative_surface_control` | Surface conservative `K->R` | `97.17` | `0.482` | `12.17` | `26` | **Locked** |
| N6 | `K376R` | ZF4 (`376`) | `conservative_surface_control` | Surface conservative `K->R` | `92.05` | `0.582` | `8.87` | `26` | **Locked** |
| N7 | `D385E` | ZF4 (`385`) | `gnomad` | `chrX-137568996-C-G` (`AC=2`, `hemi=2`, `AF=1.82e-6`) | `83.30` | `0.396` | `12.42` | `45` | **Locked** |
| N8 | `E411D` | ZF5 (`411`) | `conservative_surface_control` | Surface conservative `E->D` | `88.06` | `0.604` | `8.47` | `45` | **Locked** |

*Frozen Arm 1 cohort (`validation/zn_pilot/arm1_zic3_variants.csv`): `n = 17` total (`9 pathogenic_control` [`4 is_zn_ligand=True`, `5 is_zn_ligand=False`] + `8 negative_control` [`0 clinvar_benign`, `3 gnomad`, `5 conservative_surface_control`]).*

---

## 3. Arm 2 — Locked Two-Part Experimental Stability Calibration Benchmark (`n = 58` Total)

To prevent overfitting to *ZIC3* alone and decouple AF3 backbone drift from FoldX `Partial Covalent Bonds` force-field effects, Arm 2 comprises two programmatically curated, frozen experimental datasets (`58` single missense mutations across `4` independent `Zn²⁺`-binding protein systems):

### 3.1 Arm 2A — Human Domainome 1.0 C2H2 Zinc Fingers (`validation/zn_pilot/arm2_experimental_benchmark.csv`, `n = 30`)
Fetched directly from the MaveDB REST API (`https://api.mavedb.org/api/v1/score-sets/{urn}/scores`; Beltran et al. 2024/2025, DOI `10.1101/2024.04.26.591310`, DHFR aPCA cellular abundance stability assay):

| Gene | UniProt (Offset) | MaveDB URN | Domain Length | `Zn²⁺`-Ligand Mutants (`is_zn_ligand=True`) | Non-Ligand Core + Surface (`is_zn_ligand=False`) | Total | MaveDB Score Range |
|---|---|---|---:|---:|---:|---:|---|
| `ZNF292` | `O60281` (+807) | `urn:mavedb:00001188-a-1` | 24 aa | 4 (`C2L`, `C7G`, `H20R`, `H24P`) | 6 (`K3P`, `F4G`, `G6P`, `R12G`, `L17W`, `D22A`) | 10 | `−0.826` to `+0.066` |
| `ZNF711` | `Q9Y462` (+505) | `urn:mavedb:00001190-a-1` | 22 aa | 4 (`C2F`, `C5R`, `H18C`, `H22S`) | 6 (`V1R`, `K7C`, `F9V`, `P12Y`, `L15I`, `R20A`) | 10 | `−0.935` to `+0.213` |
| `FEZF1` | `A0PJY2` (+288) | `urn:mavedb:00000808-a-1` | 22 aa | 4 (`C2R`, `C5T`, `H18Y`, `H22D`) | 6 (`K3V`, `V4M`, `F9I`, `R10G`, `T14L`, `K19C`) | 10 | `−1.003` to `+0.412` |
| **Total** | **3 C2H2 systems** | — | **22–24 aa** | **12** | **18** (9 core + 9 surface) | **30** | **`−1.003` to `+0.412`** |

- **AF3 paired batch input:** `validation/zn_pilot/af3_inputs/arm2_domainome_c2h2_apo_vs_holo.json` (mirrored to `~/Desktop/COMAVI_Zn_Pilot/arm2_domainome_c2h2_apo_vs_holo.json`; 6 compact jobs using string `modelSeeds: ["42"]`, pairing apo vs. `+1 ZN` for each domain).

### 3.2 Arm 2B — Experimental Holo-`Zn²⁺` Crystal Control (`validation/zn_pilot/arm2b_crystal_zn_benchmark.csv`, `n = 28`)
Zero-AF3-backbone-variance control using the 2.05 Å X-ray crystal structure of the human p53 DNA-binding domain with native structural `ZN` (`PDB 2OCJ`, chain `A`, coordinated by `C176`, `H179`, `C238`, `C242`; downloaded into `validation/zn_pilot/structures/2OCJ.pdb` and `2OCJ.cif`), paired with Fersht-lab urea denaturation fluorescence `ΔΔG_exp` fetched from `https://protddg-bench.github.io/data/p53.csv` (PMIDs `9405613`, `10823943`):
- **Direct `ZN`-coordinating ligand (`≤ 2.6 Å`):** `n = 1` (`C242S`, `d_ZN = 2.403 Å`, `ΔΔG_exp = +3.07 kcal/mol`).
- **Second-shell `ZN`-binding loop (`< 8.0 Å`):** `n = 7` (`N239Y`, `M237I`, `R175A`, `R175H`, `G245S`, `R174K`, `C182S`; `d_ZN = 4.34–7.69 Å`).
- **Distal non-coordinating controls (`> 8.0 Å`):** `n = 20` stratified evenly across `ΔΔG_exp ∈ [−1.21, +4.78] kcal/mol`.
- **Total Arm 2B:** `n = 28` mutations (`ΔΔG_exp ∈ [−1.49, +4.78] kcal/mol`, every WT residue verified directly against `structures/2OCJ.pdb`).

### 3.3 Explicit Sign-Aligned Correlation Definitions
FoldX 5.1 `BuildModel` reports folding `ΔΔG_FoldX = ΔG_mut − ΔG_wt` where **more positive values are MORE destabilizing** (`ΔΔG_FoldX > 0` destabilizing). Both Arm 2 subcohorts have native experimental sign conventions where **more negative raw values are MORE destabilizing**:
1. **Arm 2A (MaveDB Domainome 1.0 aPCA abundance `mavedb_score`):** WT = `0.0`, unfolded/nonsense ≈ `−1.0` to `−2.0` (**negative = destabilizing**). We define `exp_destabilization_proxy = −mavedb_score`, so **higher `exp_destabilization_proxy` = more destabilizing**. Sign-aligned rank correlation is `ρ = Spearman(ΔΔG_FoldX, −mavedb_score) = −Spearman(ΔΔG_FoldX, mavedb_score)`, where **`ρ > 0` indicates correct directionality**. Destabilizing binary label for AUROC: `exp_destabilization_proxy >= 0.50` (`mavedb_score <= −0.50`).
2. **Arm 2B (`2OCJ` p53 urea denaturation `raw_source_ddg_kcal_mol`):** Source `p53.csv` reports `ΔΔG_unfolding = ΔG_mut − ΔG_wt` (**negative = destabilizing**, e.g. `C242S = −3.07 kcal/mol`, `N239Y = +1.49 kcal/mol`). We define `ddg_exp_kcal_mol = −raw_source_ddg_kcal_mol`, so **positive = destabilizing**, aligning directly with FoldX (`ρ = Spearman(ΔΔG_FoldX, ddg_exp_kcal_mol) > 0`). Destabilizing binary label for AUROC: `ddg_exp_kcal_mol >= 1.0 kcal/mol`.

### 3.4 Frozen Benchmark SHA-256 Checksums (Locked 2026-12-08)
Recorded reproducibly in `validation/zn_pilot/benchmark_provenance_checksums.json`:

| Artifact | Records | SHA-256 |
|---|---:|---|
| `validation/zn_pilot/arm1_zic3_variants.csv` | 17 (`9 path + 8 neg`) | `9de16c171e7ad04003f9e2e01d4719b2721a34155296b21c972ab1b0ee771f6b` |
| `validation/zn_pilot/arm2_experimental_benchmark.csv` | 30 (`12 lig + 18 non-lig`) | `be8b7c7e93afc56881737c14be277421cc2a34af8bba031c46995ff03f2ca7c8` |
| `validation/zn_pilot/arm2b_crystal_zn_benchmark.csv` | 28 (`1 lig + 7 shell + 20 distal`) | `54fec1747ad0889766254bb88508670288f0cdda54167903acab468046d69faf` |
| `validation/zn_pilot/af3_inputs/arm2_domainome_c2h2_apo_vs_holo.json` | 6 AF3 jobs | `acacab4062ba0bb60e32d382da8c68c9ae72ecb7d6bc2d636143fcc99a6ed21c` |
| `validation/zn_pilot/structures/2OCJ.pdb` | RCSB 2.05 Å crystal | `77dca9ab340b140cdf1a504d4b29a247ddee49af1a8da6129497e46a2b3cf4af` |
| `validation/zn_pilot/structures/2OCJ.cif` | RCSB 2.05 Å mmCIF | `e54e3321ca0c3e482d73d8d7637682bf0a3a210bf4091d1a34343e1e0bd29470` |

---

## 4. Pre-Registered Decision Gates (`Z1` / `Z2` / `Z3`)

All three gates are evaluated sequentially. Failure at any gate halts promotion cleanly and records a bounded scope decision.

| Gate | Scope | Exact Quantitative Pass Criteria | Outcome on Fail |
|---|---|---|---|
| **Z1 — Technical & Coordination Integrity** | `cif_to_foldx_pdb.py` + `preflight_zn_check.py` on AF3 holo outputs | 1. All 5 `ZN` ions sit within **1.9–2.6 Å** of canonical *ZIC3* C2H2 Cys/His atoms (`SG`/`NE2`/`ND1`).<br>2. All 5 `ZN` `HETATM` records survive FoldX 5.1 `RepairPDB` cleanly.<br>3. `BuildModel` on `ZIC3 C253S` yields non-zero `Partial Covalent Bonds` (`|ΔE_pcov| > 0.1 kcal/mol`), while non-ligand `ZIC3 T323M` yields `|ΔE_pcov| < 0.05 kcal/mol`.<br>4. Replicate SD ≤ `0.5 kcal/mol` (5 runs) and apo-vs-holo ZF Cα RMSD ≤ `1.5 Å`. | **HALT (Technical Block):** FoldX 5.1 does not reliably parameterize AF3 `ZN` coordinates; retain apo-only caveat policy. |
| **Z2 — Arm 1 Paired Biological Signal & Specificity** | Paired apo vs. holo *ZIC3* monomer + multimer (9 pathogenic + 6–8 ordered-ZF benign controls) | 1. **Sensitivity rescue:** Direct `Zn²⁺`-ligand controls `C253S` and `H281Y` both shift positively by `≥ +1.5 kcal/mol` in holo vs. apo and cross `ΔΔG_monomer ≥ +2.0 kcal/mol`.<br>2. **Non-ligand preservation:** Non-ligand interface controls (`T323M`, `S402P`, `K405E`) remain monomer-neutral (`|ΔΔG_holo − ΔΔG_apo| < 1.0 kcal/mol`) and retain `zic3_gli3` binding disruption.<br>3. **Benign specificity:** Ordered-ZF benign controls maintain **≥ 85% specificity** (`< 2.0 kcal/mol`) with median `|ΔΔG_holo − ΔΔG_apo| < 0.5 kcal/mol`. | **STOP AT PILOT (Diagnostic Only):** Holo-Zn²⁺ improves ligand sensitivity only at the cost of specificity or backbone noise; do not integrate into COMAVI scoring. |
| **Z3 — Arm 2 Experimental Calibration & Production Promotion** | Independent experimental C2H2 benchmark (`n ≥ 40`, `≥ 5` systems, system-clustered bootstrap) | 1. Holo-`Zn²⁺` improves rank correlation over apo-stripped (`Δρ = ρ_holo − ρ_apo > 0`, lower 95% CI > `0` across ligand-enriched C2H2 set).<br>2. Overall holo AUROC **≥ 0.75** for `|ΔΔG_exp| ≥ 1.0 kcal/mol` with no degradation on non-ligand C2H2 variants (`Δρ_nonligand ≥ −0.03`).<br>3. Calibration slope documented before any ISDS-v2 proposal. | **SCOPED ANNOTATION ONLY (`Z2b`):** Emit qualitative `zn_coordination_disrupted` cofactor annotation for direct Cys/His ligands (`≤ 2.6 Å` to `ZN`); do **not** alter `ISDS-v1` or frozen v7/v8 energies. |

---

## 5. Non-Negotiable Boundaries
- Frozen `comavi_v7` paths (`docs/v8/frozen_v7_paths.json`), `reference_outputs/`, `results/v8/`, and `ISDS-v1` are **never modified** by this pilot.
- Any eventual production cofactor axis requires a separate versioned ADR (`ADR 0022` final adjudication record) after Z1–Z3 complete.
