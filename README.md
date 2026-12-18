# COMAVI — Complex-Aware Variant Impact Scoring

[![Live Web Workbench](https://img.shields.io/badge/Live_Web_Workbench-Hugging_Face_Space-ffcc4d)](https://huggingface.co/spaces/la424/comavi-workbench)
[![MIT License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Paper 1 Reproducibility](https://img.shields.io/github/actions/workflow/status/la424/comavi/verify.yml?branch=main&label=Paper%201%20reproducibility)](https://github.com/la424/comavi/actions/workflows/verify.yml)
[![v7.7 Archive](https://img.shields.io/badge/archive-v7.7--finalize-lightgrey)](https://github.com/la424/comavi/tree/v7.7-finalize)

COMAVI predicts how a missense variant disrupts a protein **in the complex it actually works in**: it
scores isolated-subunit stability, assembled-complex stability and partner binding separately, and
ranks variants with a cutoff-free **priority score (0–1)**. It runs with FoldX 5.1 or fully open MIT-licensed
machine-learning models (ThermoMPNN + StaB-ddG), in the browser or from the command line.

**[Quick start](#quick-start) · [Energy engines & cutoffs](#energy-engines-priority-scores--cutoff-presets) · [Web workbench](#web-workbench) · [CLI](#cli) · [Paper reproducibility](#paper-1-reproducibility) · [Repository map](#repository-map) · [Archives](#historical-archives--companion-studies)**

## Quick start

**In the browser (no install):** open the [COMAVI web workbench](https://huggingface.co/spaces/la424/comavi-workbench),
click *Load example: Barnase–Barstar (1BRS, two-chain complex)*, then *Predict stability & binding energies (MIT ML models, GPU)*.

**Locally (Python ≥ 3.10):**

```bash
git clone https://github.com/la424/comavi.git && cd comavi
pip install -e .                       # core: structural context, FoldX 5.1 driver, CLI
pip install -e '.[ui]'                 # optional local workbench (`comavi ui`)
```

The MIT ML engines run in an optional PyTorch sidecar environment. Put the
[ThermoMPNN](https://github.com/Kuhlman-Lab/ThermoMPNN) and [StaB-ddG](https://github.com/LDeng0205/StaB-ddG)
checkouts under `~/.comavi/models` (or set `COMAVI_MODELS_DIR`); COMAVI checks every checkpoint against the
SHA-256 values listed [below](#pinned-models). FoldX 5.1 needs its own academic licence and is never bundled.

## Energy engines, priority scores & cutoff presets

| Engine | Energies (ΔΔG, kcal/mol) | Priority score | Where it runs |
| --- | --- | --- | --- |
| **FoldX 5.1** (Paper 1 reference) | isolated-subunit stability, assembled-complex stability, partner binding | **ISDS-v1** | local, with a FoldX licence |
| **MIT ML: ThermoMPNN + StaB-ddG** | the same three (uniform 2× calibration) | **ISDS-v2** | web workbench (GPU) or local sidecar |
| **Structural context only** | none — burial, interface contacts, metal sites, disordered motifs | — | anywhere, instant (CPU) |

The **priority score (0–1)** ranks the overall likelihood of structural disruption; it is not a
pathogenicity probability. ISDS-v1 and ISDS-v2 are never mixed in one ranking.

The **energy cutoff** only decides which |ΔΔG| values are called a disruption. It is applied uniformly to all three energies,
and priority scores do not depend on it:

| Preset | Cutoff | Use when |
| --- | --- | --- |
| Exploratory | 1.0 kcal/mol | screening; more calls, more false positives |
| **Balanced (default)** | **2.5 kcal/mol** | the benchmark reference; best mechanism-pattern agreement |
| High confidence | 3.0 kcal/mol | follow-up is costly; fewer, stronger calls |

**Protein–DNA complexes:** DNA/RNA chains are shown but not scored as protein partners; protein–DNA
binding is reported only as a directional flag (S4 Text). **Zn²⁺ sites:** the ML engines omit metal atoms
and may underestimate disruption at metal-coordinating residues, which are always flagged; FoldX can
score these sites with the Zn²⁺ retained.

## Web workbench

The [Hugging Face Space](https://huggingface.co/spaces/la424/comavi-workbench) has four tabs:
*Analyze variants* (single chain or complex, 3D viewer, 1.0–3.5 kcal/mol energy-cutoff slider), *Combine runs* (one row per
variant across structures), *Quality checks & metal-binding sites*, and *Energy engines & cutoffs*.
Every CSV download records the engine, calibration, cutoff and model versions. Source:
[`deploy/spaces_gradio/`](deploy/spaces_gradio/); `comavi ui` starts the local workbench, which also drives FoldX.

## CLI

```bash
# Complex: mutated chain A, partner chain D, MIT ML engines, balanced cutoff
comavi multimer --structure src/comavi/ui/demo_data/1BRS_barnase_barstar.pdb \
  --target-chain A --partner-chains D --variants H102L,K27A,D54A \
  --backend stab_ddg --cutoff 2.5 --out results/1brs.csv

# Collapse several result CSVs to one row per variant (QC-gated priority scores)
comavi summarize --input results/1brs.csv --out results/1brs_summary.csv --md-out results/1brs_summary.md

comavi ui        # local workbench (add --backend geometry_only above for context only, no energies)
```

<!-- ISDS_PUBLIC_WORKFLOW_V1 -->
## Paper 1 reproducibility

Every Paper 1 number, table and figure is verified offline (no FoldX, GPU or network) by one command:

```bash
pip install -r requirements.txt && pip install -e .     # pandas>=2.0,<3; includes biopython
python scripts/verify_paper1_reproducibility.py          # offline reproducibility suite
```

> **Reproducibility prerequisites:** `scripts/verify_paper1_reproducibility.py` requires `biopython`
> (installed via `requirements.txt`, not bare `pip install -e .`) and a non-shallow git clone so the
> provenance and frozen-boundary checks can resolve baseline commits (if cloned with `--depth 1`, run
> `git fetch --depth=200` first).

It re-derives the FoldX benchmark from the shipped scorer, re-derives 35 manuscript headlines, checks the
frozen v7 boundary, rebuilds the MIT ML head-to-head and the energy-cutoff sweep
(`validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json`), and confirms that Fig 8 rebuilds
byte for byte. CI runs the same command plus the unit tests ([`verify.yml`](.github/workflows/verify.yml)).

**Figures:** `python figures/submission/make_submission_figures.py` (Fig 1–7, S1–S4 Fig) and
`python figures/submission/make_fig8_generalizability_boundaries.py` (Fig 8); checksums in
`figures/submission/SHA256SUMS.txt`. **S1–S4 Text** are built from `docs/manuscript/si/`.

**Benchmark structures:** the 27 Table 1 and 20 Zn-pilot AlphaFold 3 models, with the list of all
experimental PDB IDs, are archived at Zenodo, DOI [10.5281/zenodo.25200570](https://doi.org/10.5281/zenodo.25200570).
Extract it to `structures/` or point `COMAVI_STRUCTURES_DIR` / `--structures-dir` at it.

<a id="pinned-models"></a>**Pinned models:**

| Model | Upstream commit | Checkpoint | SHA-256 |
| --- | --- | --- | --- |
| ThermoMPNN | `370f76ec62bd929f7425e311d8df04a0d094990f` | `thermoMPNN_default.pt` | `af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a` |
| StaB-ddG | `b19a5d72637a6b581b16f38af39383658e5ae1a5` | `stability_finetuned.pt` | `dc645acee165a7d6072699e9ff6278f695fa5f88a0f85cfb42c28cd2380a32eb` |
| StaB-ddG | same | `stabddg.pt` | `51a0feb6f9e4f296dbd31db2470c2b8d917d10f64f1302ae63650f43095e348f` |

### Benchmark results

FoldX 5.1 on the literature-curated benchmark (61 variants, 14 protein systems; 53 gradeable), at the
2.5 kcal/mol reference cutoff:

- **Mechanism-pattern agreement:** 0.68 (0.6792, graded n=53).
- **Direction-aware structural agreement:** 78/114 on the graded population; 78/115 = 0.678 with all rows
  (tier 28/43, monomer-fold ΔΔG 19/27, complex-fold ΔΔG 16/23, binding ΔΔG 11/16,
  either assembled axis 4/6; denominators sum to 115).
- **Prioritization** (43 variants, 21 committed structural mechanisms): ISDS-v1 ROC AUC 0.829,
  average precision 0.779. Top 10: 9 structural-mechanism variants; Top 20: 16/21; Top 25: 17/21.
- **Structural-context tier** (no energy term; 42 clinically classified variants): pathogenic fractions
  Tier 1 100%, Tier 2 71%, Tier 3 70%, Tier 4 50% (Spearman ρ = −0.31, p = 0.0444).

#### Open-source MIT ML predictors (ThermoMPNN + StaB-ddG, 2× scaled)

- **Mechanism-pattern score:** 0.632 (33.5/53) vs. FoldX 0.679 (p = 0.53); **directional agreement:** 50/71 vs. 50/71 (p = 1.00).
- **Non-disruptive specificity:** 20/24 (83.3%) vs. 20/24 (83.3%); **benign false positives:** 0/13 for both.
- **Prioritization:** ISDS-v2 ROC AUC 0.805 vs. ISDS-v1 0.829 (ρ = 0.944, p = 0.382); composite ranking shares context term C, with energy-only E ρ = 0.689 and moderate binary agreement at 2.5 kcal/mol (34/43, κ = 0.560).
- **Independent p53 2OCJ folding** (ThermoMPNN, n = 28): ρ = 0.781; 0.852 for the 27 non-Zn variants.

These are internal, system-aware benchmark results. They do not establish external generalization or a
validated decision cutoff. Results for every cutoff and for the MIT ML engines are in the JSON above.

## Repository map

```text
src/comavi/            installable package: CLI, structure inspection, multimer pipeline, engines, ISDS-v2
scripts/comavi_v7/     frozen FoldX 5.1 scorer behind every Paper 1 number (guarded against change)
scripts/               generators, audits and verify_paper1_reproducibility.py
reference_outputs/     committed canonical outputs (scored_61var_canonical.csv, isds_v1/, ledgers)
inputs/                benchmark variants, calibration measurements, stored FoldX intermediates
validation/            MIT ML benchmark, Zn²⁺ pilot, DNA-axis validation, ISDS-v2 evaluation
verification/          re-deriving verification track and output-contract checks
figures/submission/    Fig 1–8 and S1–S4 Fig with generators and checksums
docs/                  manuscript sources (docs/manuscript/), decision records (docs/v8, docs/v9), archives
deploy/spaces_gradio/  web workbench (Hugging Face Space)
tests/                 unit tests (tests/v8, tests/v9)
```

## Historical archives & companion studies

- **`v7.7-finalize` (`7f60a4e`)** — the original frozen FoldX 5.1 baseline. It is immutable;
  `scripts/verify_frozen_v7_boundary.py` proves the release's scorer, inputs and reference outputs still match it.
- **`research/chd-study`** (tag `chd-study-archive`) — the congenital heart disease application study
  (Paper 2): CHD inputs, runners, reference outputs and tests, removed from this release.

See [`docs/ARCHIVES.md`](docs/ARCHIVES.md) for what each ref contains and how to restore it.

## License & citation

Code is released under the [MIT License](LICENSE). FoldX 5.1 is proprietary and licensed separately;
ThermoMPNN and StaB-ddG are MIT-licensed. If you use COMAVI, please cite the software
(release `v1.2.0`, [`CITATION.cff`](CITATION.cff), DOI [10.5281/zenodo.21284083](https://doi.org/10.5281/zenodo.21284083)) and the
accompanying paper.
