---
title: COMAVI v9.1 Structural Variant Workbench
emoji: 🧬
colorFrom: blue
colorTo: indigo
sdk: docker
app_port: 7860
license: mit
suggested_hardware: cpu-basic
pinned: false
short_description: Open-source COMAVI v9.1 Monomer & Multimer PPI workbench with MIT ThermoMPNN/StaB-ddG and ISDS-v2 (Zero FoldX)
---

# COMAVI v9.1 Structural Variant Workbench (Full Open-MIT + `ISDS-v2`, Zero FoldX)

Interactive 4-tab + 3Dmol.js researcher workbench for complex-aware structural variant interpretation, powered by **100% open-source software** (`comavi[ui]` + MIT-licensed neural ΔΔG models).

> **Zero-FoldX Licensing Guarantee:** Proprietary FoldX binaries (`foldx_20270131`) are **strictly excluded** from this container image and Hugging Face Space. Canonical apo FoldX 5.1 (`ISDS-v1`) scoring remains available for local academic installs (`pip install 'comavi[ui]'`).

## What Runs Out of the Box
1. **Tab 1 — Monomer & Multimer / PPI Complex Evaluation + 3Dmol.js Viewer:**
   - **Zero-Upload Bundled Crystal Demos:**
     - **Monomer Demo:** Human p53 DNA-binding domain (`RCSB 2OCJ`, Chain `A` + native catalytic `Zn²⁺`; variants `C242S, V157F, R175H, N239Y`) demonstrating Phase 1 `hetatm_direct` Zn²⁺ detection and `isds_v2_metal_caveat`.
     - **Multimer / PPI Demo:** Barnase–Barstar crystal heterodimer (`RCSB 1BRS`, Chain `A` vs. Chain `D`; variants `H102L, D54A, K27A`) demonstrating 5.0 Å PPI interface detection, multi-chain 3Dmol.js cyan interface sticks, and 3-axis energetics *(educational crystal demo; excluded from ADR 0023 calibration due to SKEMPI 2.0 training overlap)*.
   - **Bring Your Own Structures:** Auto-fetch AlphaFold DB monomers by UniProt accession (e.g., `O60481`) or upload local/AlphaFold 3 `.cif`/`.pdb` monomers and multi-chain complexes.
   - **Two Open Scoring Backends:**
     - `geometry_only`: instant (<2s) 3D burial, 5.0 Å PPI interface contacts, canonical COMAVI Tiers 1–4, PR-1 QC gates, and Phase 1 metal/IDR motif flagging.
     - `stab_ddg` (MIT, **ADR 0023 `O3-Scoped`** + **ADR 0024 `ISDS-v2`**): 3-axis ΔΔG (`ThermoMPNN` monomer folding + `StaB-ddG` complex folding & PPI binding under locked leakage-free uniform `2.0×` scale `k = 0.50`) + zero-parameter `ISDS-v2` composite prioritization score (`τ = 2.5 kcal/mol`, strictly separated from frozen `ISDS-v1`).
2. **Tab 2 — Multi-System Summary (`comavi summarize`):**
   - Ingests directly from **1-click Tab 1 → Tab 2 In-Session Workspace** OR **multi-CSV upload**, collapses variant × partner rows with strict QC gating, enforces the fail-closed single-backend firewall (`MixedBackendError`), and displays native `ISDS-v2` (`clean_max_isds_v2` + `isds_v2_metal_caveat`) or `ISDS-v1` metrics.
3. **Tab 3 — QC & Metal / IDR Feature Inspector:**
   - Per-variant pass/warn/fail gate matrix, `ISDS-v2` signed-ΔΔG & metal-caveat inspection, and interactive 3D structural viewer.
4. **Tab 4 — Backend Registry & Validation Status:**
   - Live transparent disclosure of license, validation status, and `ISDS-v1` vs. `ISDS-v2` eligibility.

## Open-Source Model Attribution (MIT License)
- **ThermoMPNN** (monomer folding axis, `thermoMPNN_default.pt`): Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B. *Transfer learning to leverage larger datasets for improving prediction of protein stability changes.* **PNAS** 2024;121(6):e2314853121. (`Kuhlman-Lab/ThermoMPNN`, MIT License).
- **StaB-ddG** (complex folding `stability_finetuned.pt` & PPI binding `stabddg.pt`): Deng L, et al. *StaB-ddG: Predicting the effects of mutations on protein–protein binding affinity and stability.* **ICML** 2025. (`LDeng0205/StaB-ddG`, MIT License).

## Local Docker Build & Launch
From the repository root:

```bash
# Option A (default): Full Open-MIT (ThermoMPNN + StaB-ddG + ISDS-v2, CPU-only PyTorch, Zero FoldX)
docker build -f deploy/spaces/Dockerfile -t comavi-spaces:9.1.0b1 .
docker run --rm -p 7860:7860 comavi-spaces:9.1.0b1

# Option B (Lite): geometry_only + 3Dmol.js + summarize (no PyTorch)
docker build -f deploy/spaces/Dockerfile --build-arg INSTALL_OPEN_DDG=0 -t comavi-spaces-lite:9.1.0b1 .
```

Open `http://localhost:7860`.

## Standalone Hugging Face Spaces Export
Use `deploy/spaces/export_hf_space.sh` to generate a clean, standalone HF Space directory (`README.md` + GitHub-backed `Dockerfile`) without duplicating the repository:

```bash
bash deploy/spaces/export_hf_space.sh --out /tmp/comavi-hf-space --ref comavi-v9
```
