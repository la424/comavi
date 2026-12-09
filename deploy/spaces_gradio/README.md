---
title: COMAVI v9.1 Structural Variant Workbench
emoji: 🧬
colorFrom: blue
colorTo: teal
sdk: gradio
sdk_version: 5.23.1
app_file: app.py
suggested_hardware: zero-a10g
license: mit
short_description: Multimer PPI & Monomer Variant Triage (MIT ThermoMPNN + StaB-ddG + ISDS-v2)
---

# COMAVI v9.1 — Free Open-Source Structural Variant Workbench (Gradio + ZeroGPU)

Interactive structural triage and **3-axis folding vs. protein–protein interaction (PPI) binding**
mechanism workbench powered by **100% open-source MIT models** on Hugging Face Spaces ZeroGPU:

- **Instant Geometry & QC Triage (CPU · 0s GPU):** Automated construct/WT verification,
  B-factor/pLDDT gating (`pLDDT < 50`), solvent burial, PPI interface contacts, Phase 1 metal
  coordination detection (`ADR 0022`), and disordered IDR motif flags.
- **MIT Open Neural ΔΔG + `ISDS-v2` (ZeroGPU A10G):**
  - Monomer folding via **ThermoMPNN** (Dieckhaus et al., *PNAS* 2024; MIT License)
  - Multimer complex folding & PPI binding via **StaB-ddG** (Deng et al., *ICML* 2025; MIT License)
  - Calibrated with leakage-free uniform 2× zero-intercept scaling (`k = 0.50`, **ADR 0023 `O3-Scoped`**)
  - Composite **`ISDS-v2`** prioritization (**ADR 0024 `I3-Scoped`**, zero-parameter `τ = 2.5 kcal/mol`,
    isolated from frozen FoldX 5.1 `ISDS-v1` via a hard epistemic firewall)
- **Zero-Upload Demos Included:** One-click **p53 DBD (`2OCJ`, holo Zn²⁺)** monomer demo and
  **Barnase–Barstar (`1BRS`)** PPI complex demo, interactive `3Dmol.js` viewer, 1-click Tab 1 → Tab 2
  workspace handoff, multi-CSV `comavi summarize`, and QC / Metal / IDR audit tab.

## Proprietary Engine Notice (Zero FoldX Policy)

This public Space intentionally **excludes proprietary FoldX 5.1** and bundles zero proprietary
binaries or weights. Researchers with an academic/commercial FoldX 5.1 license who need canonical
FoldX `ISDS-v1` or `ADR 0022` `holo_zn` mode can run the local Streamlit workbench:

```bash
pip install 'comavi[ui]'
comavi ui
```

## Quick Deployment to Hugging Face Spaces

1. Export the standalone Gradio Space bundle from the `comavi` repository:
   ```bash
   bash deploy/spaces_gradio/export_hf_gradio_space.sh --out /tmp/comavi-hf-gradio-space --ref comavi-v9
   ```
2. Push `/tmp/comavi-hf-gradio-space` (`README.md`, `app.py`, `requirements.txt`, `packages.txt`)
   to a new Hugging Face Space configured with **Gradio SDK** and **ZeroGPU (`zero-a10g`)** hardware.
