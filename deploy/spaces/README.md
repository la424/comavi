---
title: COMAVI v9 — Structural Variant Workbench (Spaces Lite)
emoji: 🧬
colorFrom: blue
colorTo: indigo
sdk: docker
app_port: 7860
pinned: false
license: mit
short_description: Zero-FoldX open-source COMAVI v9 workbench (geometry/QC/3Dmol.js + optional MIT neural backend)
---

# COMAVI v9 — Zero-FoldX Spaces / Docker Lite Deployment

This deployment scaffold launches the 4-tab + 3Dmol.js **COMAVI v9** local/cloud researcher workbench (`comavi ui --port 7860 --headless`) using **100% open-source software**.

> **Zero-FoldX Licensing Guarantee:** Proprietary FoldX binaries (`foldx_20270131`) are **strictly excluded** from this container image and repository. Canonical FoldX 5.1 scoring remains local-only for licensed academic users.

## What Runs Out of the Box (Zero-FoldX Lite Mode)
1. **Tab 1 — Quick Monomer Triage & 3Dmol.js Viewer (`geometry_only`, default):**
   - Auto-fetches AlphaFold DB monomers by UniProt accession or accepts uploaded `.cif`/`.pdb` files.
   - Runs automated PR-1 QC gates (construct/WT check, pLDDT/B-factor check), Phase 1 metal-coordination (`HETATM` + UniProt) and disordered IDR motif flagging, monomer-only scope banners, and interactive 3Dmol.js visualization (pLDDT vs. chain coloring, red mutated residues, cyan interface sticks, gold metal spheres).
2. **Tab 2 — Multi-System Summary (`comavi summarize`):**
   - Collapses multi-system `variant × partner` CSVs with strict QC gating (excluding WT-clashed binding and `|ΔΔG| < 1.96 × SD` replicate-CI failures) and exports CSV / Markdown reports.
3. **Tab 3 — QC & Metal/IDR Inspector:**
   - Normalized pass/warn/fail gate matrix alongside interactive 3D structural inspection.
4. **Tab 4 — Backend Registry & Validation Status:**
   - Transparent disclosure of every registered `EnergyBackend` (`geometry_only`, `stab_ddg` [MIT, ADR 0023 `O3-Scoped`, uniform 2× calibrated], and local `foldx51`).

## Local Docker Launch

Build from the repository root:

```bash
docker build -f deploy/spaces/Dockerfile -t comavi-ui-lite .
docker run --rm -p 7860:7860 comavi-ui-lite
```

Open `http://localhost:7860`.

### Optional: Enabling the MIT Open Neural Backend (`ThermoMPNN` + `StaB-ddG`, ADR 0023)

To bundle a CPU PyTorch sidecar virtualenv inside the container (keeping core `comavi` PyTorch-free):

```bash
docker build \
  -f deploy/spaces/Dockerfile \
  --build-arg INSTALL_MIT_OPEN_DDG=true \
  -t comavi-ui-open-ddg .
```

Mount your locally cached MIT checkpoints (`ThermoMPNN` + `StaB-ddG`) to `/home/user/.comavi/models` at runtime:

```bash
docker run --rm -p 7860:7860 \
  -v ~/.comavi/models:/home/user/.comavi/models:ro \
  comavi-ui-open-ddg
```

## Hugging Face Spaces Deployment

1. Create a new **Docker** Space (`sdk: docker`, `app_port: 7860`).
2. Copy `deploy/spaces/Dockerfile` to the Space root (or point the Space repository to this branch) and `deploy/spaces/README.md` as the Space `README.md`.
3. Spaces automatically builds the Lite image and serves `comavi ui` on port `7860` with zero proprietary binaries.
