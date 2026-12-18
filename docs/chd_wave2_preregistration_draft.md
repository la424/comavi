# OSF Pre-Registration Draft — Wave 2 Replication & Controlled IDR Extension of COMAVI `v1.2.0` Across the 11-Gene *SHROOM3*/*ZIC3* Congenital Heart Disease Network

**Status:** Pre-registration draft (prior to Wave 2 unblinding / joint-calling and prior to Workstream 1 IDR execution)  
**Target Registry:** Open Science Framework (OSF) — Timestamped Pre-Registration  
**Paper 1 Frozen Reference:** `la424/comavi` `main @ 821db6d` / release `v1.2.0 @ e6dbe8c` (Zenodo code `10.5281/zenodo.21284083`; AF3 structures `10.5281/zenodo.25200570`)  
**Paper 2 Wave 1 Frozen Baseline:** Branch `chd/v1.2.0-recompute @ e6b69ac` (`n = 745` Kids First/PCGC individuals: `539 CASE`, `200 CTRL`, `6 REM`; `101` trios [`303` trio individuals] + `427` singleton affected probands + `15` unknown-role)  
**Wave 2 Planned Sample Size:** `[N_TRIOS]` independent WGS trios + `[N_SINGLETONS]` additional singleton CHD probands (`[CONFIRM_USER: dbGaP / PCGC Wave 2 accession & IRB #]`)

---

## 1. Study Scope & Frozen 11-Gene Wave 1 Baseline

This pre-registration locks all QC gates, dual-engine mechanism-class rules, inferential endpoints, a falsifiable *SHROOM3* G35V phasing test, and a controlled annotation-only intrinsically disordered region (IDR) module **before** Wave 2 variant unblinding and before executing Workstream 1 IDR analyses.

- **Explicit Manuscript Scope Split:**
  - **Paper 2 (this pre-registration):** Coding missense prioritization across the fixed 11-gene *SHROOM3*/*ZIC3* network (`CDH2`, `CTNNB1`, `DVL2`, `GLI3`, `KPNA1`, `KPNA6`, `MDFI`, `ROCK2`, `SHROOM3`, `TCF7L1`, `ZIC3`), plus the controlled annotation-only IDR module on disordered coding variants in those 11 genes, plus **one exploratory Supplementary Table** cataloging 11-gene SVs/CNVs and noncoding *de novo* variants observed in Wave 2 trios.
  - **Paper 3 (out of scope here):** Full genome-wide / regulatory noncoding and splicing analysis (AlphaGenome / Track B).
- **Frozen Wave 1 Structural Coverage Baseline (`chd/v1.2.0-recompute @ e6b69ac`):**
  - **Patient missense variants (`n = 133`):** `34/133` (**25.6%**) structurally evaluable (`pLDDT ≥ 50`) vs. `99/133` (**74.4%**) disordered (`pLDDT < 50`).
  - **Literature *ZIC3* reference controls (`n = 11`):** `9/11` (**81.8%**) ordered ZF1–ZF5 pathogenic controls; `2/11` disordered (`A447G`, ClinVar-Benign `P217A`). Overall Wave 1: `43/144` (**29.9%**) evaluable.
  - **Per-gene Wave 1 patient disorder counts:** *GLI3* `27/27` (**100%** disordered), *ZIC3* `10/10` (**100%**), *TCF7L1* `9/9` (**100%**), *SHROOM3* `34/39` (87.2%), *DVL2* `10/15` (66.7%), *KPNA1* `1/2` (50.0%), *CDH2* `4/12` (33.3%), *ROCK2* `3/9` (33.3%), *KPNA6* `1/4` (25.0%), *CTNNB1* `0/3` (0%), *MDFI* `0/3` (0%).

---

## 2. Pre-Unblinding Joint-Calling & Genomic QC Gate (7 Mandatory Checks)

No Wave 2 variant enters structural or IDR scoring until all 7 QC checks pass on the joint-called dataset:

1. **Unified Joint Calling:** Joint-call Wave 1 + Wave 2 CRAMs/gVCFs through a single standardized pipeline (GRCh38) and identical VEP/ANNOVAR + ClinVar/gnomAD v4.1.0 annotation build.
2. **Cross-Wave Burden Parity:** Verify per-individual counts of synonymous variants and common variants (`gnomAD v4.1.0 AF ≥ 0.01`) across the 11 genes show no systematic shift between Wave 1 and Wave 2.
3. **Relatedness & Duplicate Removal:** Run `KING` / PLINK kinship across the combined cohort to exclude cross-wave sample duplicates and cryptically related individuals (`kinship ≥ 0.0884` outside declared pedigrees).
4. **Genetic Sex / X-Heterozygosity Check:** Verify chromosome X heterozygosity and sex concordance on every sample to enforce hemizygous calling on non-PAR `chrX` (X-linked *ZIC3*) and block male heterozygous alignment artifacts (e.g., Wave 1 `GB-0370` `chrX:137571013–137571062`).
5. **Per-Gene Depth & Callability Mask:** Compute per-exon callable depth (`≥ 15×`, `GQ ≥ 20`) across all 11 genes, explicitly auditing GC-rich first exons and regulatory junctions (e.g., *SHROOM3* `c.-2G>C` / exon 1).
6. **Trio Mendelian Error & *De Novo* Filters:** Enforce trio Mendelian error rate `< 1%` genome-wide and strict *de novo* quality filters (proband `AB ∈ [0.25, 0.75]`, `DP ≥ 15`, `GQ ≥ 25`; both parents `AD_alt = 0`, `DP ≥ 15`, `GQ ≥ 20`).
7. **Indel Normalization & Repeat Masking:** Run `bcftools norm -m -both -f GRCh38.fa` for left-alignment/parsimony and flag/mask RepeatMasker and low-complexity hot windows (`≥ 3` clustered rare variants within `100 bp` sharing carriers) prior to scoring.

---

## 3. Locked Dual-Engine Mechanism-Class Rule & Stratifiers

Every structurally evaluable missense variant (`pLDDT ≥ 50`) is scored on clean FoldX 5.1 (COMAVI `v1.2.0`: no-fallback sequential `RepairPDB`, `5/5` `BuildModel` replicates, matched-WT `AnalyseComplex` `IE(mut_i) − IE(WT_i)`, `|ΔΔG| ≥ 1.96 × SD`, universal positive = destabilizing sign) and open-source MIT ML (`ThermoMPNN` commit `370f76e` + `StaB-ddG` commit `b19a5d7`, `2×` scaled, `seed = 42`).

- **Mechanism-Class Dual-Engine Rule:** Group axes into **Stability** (`monomer fold` OR `complex fold`) and **Binding** (`partner binding`). A variant passes dual-engine energetic concordance iff FoldX 5.1 and MIT ML both exceed their thresholds with the **same sign in the same mechanism class**:
  - **Primary Cutoffs (Paper 1–anchored):** `FoldX ≥ 2.0 kcal/mol` (Paper 1 MC peak `0.708`) **AND** `MIT ML ≥ 3.0 kcal/mol` (Paper 1 empirical 95% prediction-error high-confidence bound).
  - **Sensitivity Cutoffs:** `FoldX ≥ 2.5 kcal/mol` **AND** `MIT ML ≥ 2.5 kcal/mol` (Paper 1 balanced default).
  - **Primary Candidate Gate:** Dual-engine mechanism-class pass **+** COMAVI structural context **`Tier 1–2`** (energy-only un-tiered counts are always reported alongside `Tier 1–2` counts).
- **Single-Engine Hypothesis Bucket:** Variants crossing threshold on only one engine (`Tier 1–2`, e.g., Wave 1 *DVL2* D441Y [MIT `+3.29` DEP fold vs. FoldX `+0.20`] and *KPNA6* R128Q [MIT `+3.74` vs. FoldX `+1.11`]) are logged in a separate hypothesis-generating table and **never** pooled into dual-engine primary endpoints.
- **Stratifiers & Non-Voting Flags:**
  - **AlphaMissense (`likely_pathogenic`, `≥ 0.564`):** Candidate-prioritization stratifier only; all tables and endpoints report counts **both without and with** `AM LP` stratification.
  - **gnomAD v4.1.0 AF (`1.0 × 10⁻⁴`, locked):** Pre-specified allele-frequency stratifier (following Whiffin et al. / ClinGen dominant-CHD maximum credible allele frequency conventions) separating the **penetrant dominant arm** (`AF ≤ 1.0e-4`) from the **low-penetrance / recessive / modifier arm** (`AF > 1.0e-4`). Under this locked rule, ClinVar-Benign *SHROOM3* G60V (`AF = 2.08e-03`, `Tier 3`) is double-locked out of primary dominant candidates by both `Tier 1–2` and `AF > 1.0e-4`.
  - **GPN-Star:** Strictly **non-voting** nucleotide conservation sanity flag (`ρ = −0.763` with AM in Wave 1; flags weakly conserved AM calls).
  - **Metal-Coordination Caveat (`metal_caveat = True`):** Automatic flag on all Zn²⁺-coordinating sites (apo-silent metal ligands are never interpreted as structurally benign; holo-Zn²⁺ energies remain strictly outside `ISDS-v1`).

| Wave 1 Patient Audit (`n = 34` Evaluable) | Energy-Only (No Tier / No AM) | `+ Tier 1–2` (No AM) | `+ AM LP` (No Tier) | `+ Tier 1–2 + AM LP` | Penetrant Dominant (`AF ≤ 1e-4`, `Tier 1–2`) | Low-Penetrance / Modifier (`AF > 1e-4`, `Tier 1–2`) | Fixed Benign Panel (`n = 5`, `Tier 1–2`) |
|---|---:|---:|---:|---:|---|---|---:|
| **Primary (`FX ≥ 2.0` + `ML ≥ 3.0`)** | **3** (`G35V`, `I498T`, `G60V`) | **2** (`G35V`, `I498T`) | **3** (`G35V`, `I498T`, `G60V`) | **2** (`G35V`, `I498T`) | **1**: *KPNA6* `I498T` (`1.24e-06`) | **1**: *SHROOM3* `G35V` (`1.54e-04`) | **0/5 (0%)** |
| **Sensitivity (`FX ≥ 2.5` + `ML ≥ 2.5`)** | **2** (`G35V`, `G60V`) | **1** (`G35V`) | **2** (`G35V`, `G60V`) | **1** (`G35V`) | **0** (`I498T` FX `+2.19`) | **1**: *SHROOM3* `G35V` (`1.54e-04`) | **0/5 (0%)** |

*Wave 1 audit notes:* All passing variants are Stability-class (`0` Binding-class in patients; *ZIC3* R350G is the positive apo Binding/Stability control). Single-engine Primary hypotheses (`n = 5`): ML-only = *DVL2* D441Y (`Tier 2`, `AM 0.990`), *KPNA6* R128Q (`Tier 2`, `AM 0.340`), *SHROOM3* V106L (`Tier 2`, ClinVar LB); FX-only = *ROCK2* F136C (`Tier 1`, ClinVar LB), *CDH2* N500S (`Tier 3`). Fixed benign panel (`0/5` pass under `Tier 1–2` dual-engine): *SHROOM3* G60V (rejected by `Tier 3`), *ROCK2* F136C (MIT `−0.74`), *SHROOM3* V106L (FoldX `+1.20`), *ZIC3* P217A (disordered `pLDDT 41.5`), *CDH2* A118T (neutral both, `AM 0.076`). Apo *ZIC3* controls (`n = 9`): `3/9` Primary (`C297F`, `C253S`, `R350G`), `4/9` Sensitivity (`+T323M`).

---

## 4. Inference Split & Five Pre-Registered Rule-Based Endpoints (`E1`–`E5`)

- **Inferential vs. Descriptive Cohort Split:**
  - **WGS Trios (`[N_TRIOS]`):** Carry the **sole formal inferential endpoint (`E2`)**, using within-family transmission disequilibrium of parental alleles (transmitted to affected proband vs. untransmitted parental alleles; case–pseudocontrol OR/RR with exact 95% CI), eliminating population stratification.
  - ***De Novo* Variants & Singletons (`[N_SINGLETONS]`):** Strictly **descriptive** (per-variant clinical, structural, and segregation summaries). Any external gnomAD case–control comparison is explicitly labeled **exploratory only** and requires PCA ancestry matching plus synonymous-variant burden calibration.
- **Five Locked Endpoints:**
  - **E1 (Structural Coverage Replication):** Confirm that ordered evaluability (`pLDDT ≥ 50`) across the 11 genes in Wave 2 remains near the Wave 1 ceiling (`~25.6%`; `95%` binomial CI reported overall and per gene).
  - **E2 (Primary Inferential Endpoint — Trio Transmission):** Compare transmitted vs. untransmitted parental alleles passing the locked **Primary `Tier 1–2` Dual-Engine Rule** (`2.0 / 3.0`), stratified by `AF ≤ 1.0e-4` vs. `> 1.0e-4` and reported both without and with `AM LP` (plus Sensitivity `2.5 / 2.5` and energy-only un-tiered counts); report exact counts, transmission fraction, and case–pseudocontrol effect size + 95% CI.
  - **E3 (Benign Specificity Gate):** Require **`0%`** primary-candidate (`Tier 1–2` dual-engine) pass rate across the fixed 5-variant Wave 1 benign set **plus** all newly ascertained Wave 2 `≥ 2`-star ClinVar Benign / Likely benign variants in the 11 genes.
  - **E4 (Energy-Only Cross-Engine Concordance Floor):** Require Wave 2 **energy-only** `E1` vs. `E2` Spearman **`ρ ≥ 0.57`** (Wave 1 all `n = 43`: `0.570`, `p = 6.6 × 10⁻⁵`; patient `n = 34`: `0.345`, `p = 0.046`) and **`2.0 kcal/mol` binary hit Cohen's `κ ≥ 0.40`** (Wave 1: `0.40`, `32/43`). **Composite `ISDS-v1`/`ISDS-v2` `ρ` (`0.915`) is explicitly prohibited as an endpoint** because it is inflated by the shared structural-context term `C` (`ρ = 0.929–0.942`).
  - **E5 (AF3 Minimal-Domain Structural Gate):** Every newly modeled or rescued multi-chain AF3 complex must satisfy **`ipTM ≥ 0.55` AND `PAE_min < 5.0 Å`** plus clean `RepairPDB` (`WT IE < 0`, inter-chain `VdW clash < 50`). Full-length IDR-hub docks are permanently excluded from energetic calls and `ISDS`.

---

## 5. Pre-Registered Falsifiable WGS Phasing Test (`SHROOM3 G35V`)

Wave 1 identified *SHROOM3* G35V (`Tier 1`, FoldX `+5.22/+5.72`, MIT ML `+3.95`, gnomAD v4.1.0 AF `1.54e-04`) in trio `GB-F0048` (`GB-0079` male CHD+ECA `CASE` proband; `GB-0080` unaffected maternal `CTRL`). Because its population frequency and maternal transmission contradict fully penetrant monogenic dominance, we pre-register a falsifiable WGS phasing test across `GB-F0048` and **all Wave 2 `G35V` carriers**:

- **Test:** Using trio phasing and read-backed phasing (`WhatsHap` / `GATK`), inspect the *trans* *SHROOM3* haplotype (paternal allele in `GB-F0048`; non-`G35V` haplotype in Wave 2 carriers) for any rare (`AF < 1%`) second-hit allele across four prespecified classes: **(1)** coding missense/LoF, **(2)** canonical or near-splice (`±20 bp` from exon boundary), **(3)** 5′ UTR / proximal promoter (`≤ 2 kb` upstream of TSS, verifying callability at GC-rich exon 1 / `c.-2G>C`), or **(4)** structural variant / CNV (depth + split-read/discordant-pair evidence across the *SHROOM3* locus).
- **Falsification Criteria:** Presence of a phased *in trans* deleterious/disruptive allele supports a recessive/compound-heterozygous hypomorph model; absence of any *in trans* rare coding, splice, promoter, or SV/CNV hit in `GB-F0048` and Wave 2 probands falsifies simple biallelic *SHROOM3* inheritance and restricts *SHROOM3* G35V to an incomplete-penetrance or oligogenic modifier hypothesis.

---

## 6. Pre-Fixed Controlled Annotation-Only IDR Module Specification

To characterize the `~74%` disordered coding variants across the 11 genes without over-claiming biophysical mechanism, **all 7 annotation layers, the operational gate, and the matched control arm are locked below prior to Workstream 1 execution**:

1. **Consensus Disorder Eligibility:** Residue must satisfy **`pLDDT < 50` AND `AIUPred` / `IUPred3 ≥ 0.50`**; all `pLDDT` vs. `AIUPred` disagreements are reported explicitly in a separate audit table without overriding either classifier.
2. **Within-Gene IDR Evolutionary Conservation:** Compute within-gene IDR percentile ranks across all disordered residues of each gene for **`GPN-Star`** (mammalian calibrated LLR) and **`phyloP 100-way`**.
3. **Protein Language Model Score:** Compute **`ESM-1b` / `ESM-2`** log-likelihood ratio (`LLR`) across the canonical isoform.
4. **Pre-Computed AlphaMissense IDR Islands:** Define conserved disorder islands as **`≥ 5` consecutive IDR residues with `AM ≥ gene_IDR_median + 0.20`** (**sensitivity:** `+0.25`), computed strictly from the **full canonical gene IDR sequence before inspecting any patient variants**.
5. **Short Linear Motifs (SLiMs):** Annotate **human instance-backed `ELM` classes ONLY** (excluding unfiltered regular-expression matches) with mandatory disorder and structural-accessibility filters.
6. **Post-Translational Modification (PTM) Sites:** Annotate **`PhosphoSitePlus` sites with `≥ 1` low-throughput (LTP) experimental record ONLY** (excluding high-throughput-only mass-spectrometry hits).
7. **Localization Signals:** Annotate `UniProt`-curated nuclear localization/export signals (NLS/NES) plus literature-curated *ZIC3* NLS boundaries.

- **Operational Gate (`"candidate-functional in IDR"`):** Strictly **annotation-only** (zero structural-disruption calls; never enters `ISDS-v1`/`ISDS-v2`). Assigned iff a consensus-IDR variant meets **`≥ 2` of 3 orthogonal evidence buckets**:
  - **Bucket A (Evolutionary / PLM constraint):** top-decile within-gene IDR `GPN-Star` or `phyloP 100-way`, OR `ESM-1b`/`ESM-2` top-decile deleterious `LLR`.
  - **Bucket B (Pre-computed AM island):** lies within a pre-computed `≥ 5`-residue AlphaMissense IDR island (`+0.20` primary; `+0.25` sensitivity).
  - **Bucket C (Curated functional element):** overlaps a filtered human instance-backed `ELM` motif, a `PhosphoSitePlus` `≥ 1` LTP PTM site, or a `UniProt`/literature-curated NLS/NES.
- **AF3 Peptide–Domain Docking:** Strictly **supporting-only** (never alters the `"candidate-functional in IDR"` gate) and must report an empirical **false-positive rate** benchmarked on matched shuffled/benign IDR peptide controls.
- **Mandatory Matched Control Arm:** Evaluate every same-gene common IDR variant (`gnomAD v4.1.0 AF ≥ 0.01`) and every cohort ClinVar Benign/Likely benign IDR variant through the identical frozen 7-layer script to establish empirical gene-specific false-positive rates prior to interpreting patient IDR candidates.

---

### Pre-Submission Confirmation Checklist (Complete Before OSF Timestamp)
- `[N_TRIOS]` and `[N_SINGLETONS]`: insert exact Wave 2 WGS sample counts after dbGaP/PCGC manifest confirmation.
- `[CONFIRM_USER: dbGaP / PCGC Wave 2 accession & IRB #]`: insert regulatory identifiers.
- *(Locked above)* Dominant vs. low-penetrance/modifier AF stratifier ceiling fixed at `1.0 × 10⁻⁴` (Whiffin/ClinGen penetrant dominant CHD rationale; *SHROOM3* G60V double-locked out by both `Tier 1–2` and `AF > 1.0e-4`).
