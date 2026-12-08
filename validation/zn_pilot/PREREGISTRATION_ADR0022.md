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

### 2.4 Ordered-ZF Benign / Population Controls (`n = 6–8` — Placeholder Table, Lock Prior to Arm 1 Unblinding)
Selection criteria: Human *ZIC3* (or orthologous C2H2 ZF domain) missense variants residing inside ordered ZF residues (`pLDDT ≥ 70`, residues `250–415`), classified ClinVar **Benign / Likely Benign** or gnomAD v4 hemizygous/high-AF benign (`AC_hemi ≥ 5` or `AF ≥ 1e-4` with no heterotaxy phenotype), non-coordinating and surface/solvent-exposed or conservative core substitutions.

| Slot | Variant (`ZIC3` / C2H2) | Position & ZF | Source (gnomAD v4 / ClinVar) | Exact Allele (GRCh38) | `best_plddt` | Status |
|---|---|---|---|---|---:|---|
| B1 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B2 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B3 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B4 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B5 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B6 | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B7 *(opt.)* | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |
| B8 *(opt.)* | `[TBD — lock before unblinding]` | ZF1–ZF5 (`250–415`) | gnomAD v4 hemizygous / ClinVar B/LB | `chrX:...` | `≥ 70` | Pending curation |

---

## 3. Arm 2 — Experimental C2H2 Zinc-Finger Benchmark Schema (Contingent on Z1 + Z2 Pass)

To prevent overfitting to *ZIC3* alone, promotion beyond a pilot requires an independent experimental C2H2 benchmark comparing **holo-`Zn²⁺`** versus **apo-stripped** experimental structures (e.g., Zif268/EGR1, Sp1, TFIIIA, WT1, KLF4, CTCF from ProThermDB / FireProtDB / ThermoMutDB / Mega-scale stability datasets with experimental `ΔΔG_fold` or `ΔT_m`).

### Required Frozen CSV Schema (`validation/zn_pilot/arm2_c2h2_benchmark.csv`)
| Column | Type | Definition |
|---|---|---|
| `record_id` | string | Unique deterministic mutation identifier (`<pdb>_<chain>_<mut>`) |
| `system_id` | string | Protein/UniProt cluster ID (bootstrap resampling unit) |
| `pdb_id` | string | Experimental PDB accession with resolved `ZN` HETATM(s) (resolution ≤ 2.5 Å) |
| `chain_id` | string | Mutated protein chain ID |
| `mutation` | string | Single-point substitution (`<WT><pos><ALT>`) |
| `is_zn_ligand` | bool | `True` if mutated residue coordinates `ZN` within 2.6 Å (`SG`, `NE2`, `ND1`) |
| `min_zn_dist_angstrom` | float | WT heavy-atom minimum distance to nearest `ZN` ion (Å) |
| `ddg_exp_kcal_mol` | float | Experimentally measured folding `ΔΔG` (`> 0` destabilizing, kcal/mol) |
| `assay_type` | string | Calorimetry / chemical denaturation / proteolysis stability assay |
| `primary_pmid` | string | Primary literature PubMed ID (provenance gate) |
| `foldx_apo_ddg` | float | FoldX 5.1 BuildModel mean `ΔΔG` (n = 5) on `ZN`-stripped structure |
| `foldx_holo_ddg` | float | FoldX 5.1 BuildModel mean `ΔΔG` (n = 5) on holo-`ZN` structure |
| `foldx_holo_partial_cov` | float | FoldX 5.1 `Partial Covalent Bonds` difference term (kcal/mol) |

**Minimum Arm 2 Power Requirement:** `n ≥ 40` curated single-point C2H2 mutations spanning `≥ 5` independent protein systems (including both `is_zn_ligand == True` and non-ligand C2H2 core/surface mutations), evaluated via system-clustered bootstrap (`10,000` draws).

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
