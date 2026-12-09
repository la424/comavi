# COMAVI v9.1.0b1 Release Notes (`9.1.0a1` → `9.1.0b1`)

**Branch:** `comavi-v9`  
**Release:** `9.1.0b1` (Beta 1 — Full Multimer / PPI 3-Axis Workbench, `ADR 0024` `ISDS-v2` Open Composite Score, Bundled Zero-Upload Crystal Demos, 1-Click Workspace Handoff, and Zero-FoldX Option A Open-MIT Spaces Deployment)  
**Frozen v7/v8 Compatibility:** `docs/v8/frozen_v7_paths.json`, `scripts/comavi_v7/`, `reference_outputs/`, `results/v8/`, and canonical apo FoldX 5.1 `ISDS-v1` remain **100% unmodified** (`scripts/verify_frozen_v7_boundary.py` PASS; `310/310` v8 regression tests PASS).

---

## Release Highlights

### 1. First-Class Multimer / PPI Complex 3-Axis Pipeline & CLI (`9.1.0a1`)
- **Structure Inspection & Chain Extraction (`src/comavi/multimer/inspect.py`):** Auto-detects protein polymer chains, residue bounds, mean pLDDT, zeroed B-factors, nucleic acid chains (excluded from PPI selection per ADR 0021), and `HETATM` metal ions (`ZN`, `MG`, `CA`, `FE`, `CU`, `MN`, `CO`, `NI`) across both `.cif` and `.pdb`.
- **3-Axis Complex Pipeline (`src/comavi/multimer/pipeline.py`, `comavi multimer`):** Computes canonical v7 5.0 Å PPI interface geometry + Tiers 1–4 (`+1.5` interface bonus), Shrake-Rupley rSASA/burial, Phase 1 metal/UniProt annotations, and 3-axis energetics (`geometry_only`, MIT `stab_ddg` uniform `2×` scale, and `foldx51` apo / `holo_zn`) with Tab 2-compatible output.
- **Multi-Chain 3Dmol.js Viewer (`src/comavi/ui/viewer3d.py`):** Distinct target/partner chain cartoon colors, crimson mutation sticks/spheres + labels, cyan PPI interface contact sticks across chains, gold metal spheres, corner legend pill, and **`Zoom to PPI interface`** + `Zoom to mutations` + `Reset full view` overlay controls.
- **Deterministic Large-Complex Guard (`src/comavi/backends/_open_ddg_worker.py`):** Auto-routes mega-complexes (`L > 1,500` aa) to CPU in `_run_stabddg_fold` to prevent MPS batch splitting and ensure deterministic cross-device reproducibility.

### 2. Signed `ADR 0024` (`I3-Scoped`) — Open-Backend `ISDS-v2` & Dual Firewall (`9.1.0a2`)
- **Pre-Registered & Evaluated ([PREREGISTRATION_ADR0024.md](../../validation/isds_v2/PREREGISTRATION_ADR0024.md), [ADR_0024_isds_v2_open_composite.md](ADR_0024_isds_v2_open_composite.md)):**
  - Zero-parameter `V2-Primary` formula (`τ = 2.5 kcal/mol` uniform across `monomer`, `complex_context`, `binding` on ADR 0023 `uniform_2x_adr0023` MIT energies; `E = R / (1 + R)`; `C = (4 - tier_number) / 3`; `ISDS-v2 = 0.5 * E + 0.5 * C`).
  - Achieves statistical parity with frozen FoldX `ISDS-v1` on `P46` (`AUROC = 0.8057` vs. `0.8343`, `p = 0.2532`, Spearman `ρ = 0.9394`, composite additivity `ΔAUC = +0.0629`) and `AM39` (`0.7792` vs. `0.7955`, `p = 0.5953`), with `0/12` high-band (`>= 0.65`) benign FPs (max `0.5750` on `MLH1 K618E`).
  - Transparently discloses the verbatim `I1` halt on `2OCJ` signed-`ddg_exp` `ρ` (`0.5846` / `0.6007` vs. `0.65`, driven by unsigned `|ΔΔG|` on stabilizing mutations `N239Y`/`M133L`/`Q104P`, while binary destabilization AUROC = `0.8444` / `0.8765` and `C242S` metal caveat = `True`).
- **Production Scoring & Hard Dual-Version Epistemic Firewall (`src/comavi/scoring/isds_v2.py`, `src/comavi/summarize/collapse.py`):**
  - Strictly isolates `ISDS-v2` (`stab_ddg` + `uniform_2x_adr0023`) from frozen `ISDS-v1` (`foldx51` apo); both are suppressed on `geometry_only`, `holo_zn`, raw `stab_ddg`, or mixed-backend override.
  - Closed `MonomerVariantRecord` / `monomer_results.csv` schema gaps so `monomer_only` and `multimer_complex` runs share identical metadata and `comavi summarize` aggregation.

### 3. Zero-Upload Demos, 1-Click Workspace Handoff, & Native `ISDS-v2` UX (`9.1.0a3`)
- **Bundled Crystal Demos (`src/comavi/ui/demo_data/`, `243.8 KB` total):** `2OCJ` p53 DBD holo Zn²⁺ (Monomer) and `1BRS` Barnase–Barstar heterodimer (Multimer) packaged cleanly via `pyproject.toml` and `src/comavi/ui/demos.py`.
- **1-Click Tab 1 → Tab 2 Workspace & Multi-CSV Upload (`src/comavi/ui/app.py`):** Queue Monomer/Multimer runs directly into Tab 2 (`workspace_runs`) or upload multiple CSVs (`combine_summary_frames`), with native `ISDS-v2` KPI cards, metal-caveat banners, preserved `metal_flag_source` through `collapse.py` → Tab 3, and smart crystal/multimer chain coloring defaults in Tab 3.

### 4. Option A Zero-FoldX Open-MIT Hugging Face Spaces Deployment (`9.1.0b1`)
- **Container-Ready Configuration:** Added `COMAVI_MODELS_DIR` resolution (`resolve_models_dir`), single-environment `COMAVI_OPEN_DDG_PYTHON` / `sys.executable` detection, and `COMAVI_SPACES_MODE=1` public workbench banners + `>1,000` aa CPU multimer advisory.
- **Full Open-MIT Docker Scaffold (`deploy/spaces/`):** Updated `Dockerfile` (`INSTALL_OPEN_DDG=1` default with CPU-only PyTorch + MIT `ThermoMPNN`/`StaB-ddG` checkpoints, non-root UID 1000, port `7860`, `/_stcore/health` check, zero FoldX), HF Spaces `README.md` (`suggested_hardware: cpu-basic`), and standalone `export_hf_space.sh` helper.
