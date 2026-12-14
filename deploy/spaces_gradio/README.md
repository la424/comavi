---
title: COMAVI Structural Variant Workbench
emoji: 🧬
colorFrom: blue
colorTo: green
sdk: gradio
sdk_version: 5.23.1
app_file: app.py
suggested_hardware: zero-a10g
license: mit
short_description: Variant stability & binding (MIT ML models)
---

# COMAVI — Structural Variant Workbench

Predict how missense variants change protein **stability** and **partner binding**, and see where
they sit in the 3D structure. This free web version runs the open, MIT-licensed machine-learning
models **ThermoMPNN** (Dieckhaus et al., *PNAS* 2024) and **StaB-ddG** (Deng et al., *ICML* 2025).

## What you can do

- **Check structural context & metal sites (instant, CPU):** sequence–structure match, model
  confidence (pLDDT), burial, contacts with partner chains, bound metal ions and motifs in
  disordered regions.
- **Predict stability & binding energies (MIT ML models, GPU):** three energy changes (ΔΔG,
  kcal/mol) — **isolated-subunit stability**, **assembled-complex stability** and **partner
  binding** — plus a **priority score (0–1, ISDS-v2)** that ranks the overall likelihood of
  structural disruption. It is not a pathogenicity probability.
- **Choose an energy cutoff** for disruption calls with the slider (1.0–3.5 kcal/mol in 0.5 kcal/mol
  steps): 1.0 Exploratory · 1.5–2.0 Moderate · **2.5 Balanced (default)** · 3.0 High confidence ·
  3.5 Stringent. Priority scores do not depend on the cutoff.
- **Try the examples:** p53 DNA-binding domain (2OCJ, single chain with Zn²⁺) and Barnase–Barstar
  (1BRS, two-chain complex). Combine runs into one row per variant and download CSV or Markdown.

**Metal-binding sites.** Machine-learning models omit metal atoms, so they may underestimate
disruption at residues that coordinate a bound metal ion (e.g., Zn²⁺). These residues are flagged.

**Reproducibility.** Model code is fetched at pinned commits (ThermoMPNN `370f76e`, StaB-ddG
`b19a5d7`) and every checkpoint is checked against its SHA-256 before a run. Each downloaded CSV
records the engine, calibration, energy cutoff and model versions used.

## FoldX 5.1

FoldX 5.1 needs its own licence and is not included in this Space. With a FoldX licence, run the
local workbench instead:

```bash
pip install 'comavi[ui]'
comavi ui
```

## Deploying this Space

1. Export the standalone Space bundle from the `comavi` repository:
   ```bash
   bash deploy/spaces_gradio/export_hf_gradio_space.sh --out /tmp/comavi-hf-gradio-space --ref v1.0.2
   ```
2. Push `/tmp/comavi-hf-gradio-space` (`README.md`, `app.py`, `requirements.txt`) to a Hugging Face
   Space configured with the **Gradio** SDK and **ZeroGPU** (`zero-a10g`) hardware.
