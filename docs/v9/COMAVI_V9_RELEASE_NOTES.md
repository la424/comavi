# COMAVI v9.0.0b3 Release Notes (`9.0.0a1` → `9.0.0b3`)

**Branch:** `comavi-v9`  
**Release:** `9.0.0b3` (Beta 3 — Live-Tested 3Dmol.js & Workbench UX Polish on top of Feature-Complete v9 Workbench, QC Gates, ADR 0022 Holo-Zn, ADR 0023 MIT Neural Backend, and Single-Backend Firewall)  
**Frozen v7/v8 Compatibility:** `docs/v8/frozen_v7_paths.json`, `scripts/comavi_v7/`, `reference_outputs/`, `results/v8/`, and canonical FoldX 5.1 `ISDS-v1` remain **100% unmodified** (verified by `scripts/verify_frozen_v7_boundary.py` and `310/310` v8 regression tests).

---

## Release Highlights (PR-1 through PR-6)

### PR-1 (`9.0.0a1`) — Automated QC Gates, Monomer-Only Mode & Phase 1 Metal/IDR Annotations
- **Automated Structural QC Gates (`src/comavi/qc/gates.py`):**
  - `check_construct_and_wt`: blocks out-of-construct, missing-coordinate, and WT-residue mismatches before wasting FoldX/ML compute.
  - `check_bfactor_plddt`: detects zeroed B-factor PDBs (with sibling `.cif` pLDDT fallback) and flags disordered (`pLDDT < 50`) residues.
  - `check_wt_clash`: warns at WT interface clash `> 20 kcal/mol` and excludes binding energetics at `> 100 kcal/mol` (preventing artifacts such as `SHROOM3–ROCK2` `+2607.92` from contaminating downstream summaries while preserving monomer stability).
  - `check_replicate_ci`: flags noisy replicate runs where `|ΔΔG| < 1.96 × SD` (e.g., `ROCK2 T367M`).
- **Monomer-Only Evaluation Mode (`comavi run-monomer`):**
  - Auto-fetches AlphaFold DB monomers by UniProt accession (with offline caching), runs `geometry_only` triage or FoldX scoring, preserves exact v7 Grantham (`53.75` divisor) tier parity, and emits mandatory scope banners clarifying that PPI interfaces are **not** evaluated.
- **Always-On Phase 1 Metal & Disordered Motif Flagging (`src/comavi/features/`):**
  - Flags direct metal-coordinating ligands (`ZN`, `MG`, `CA`, `FE`, `CU`, `MN`) from both `HETATM` geometry and UniProt feature tables (even on apo AlphaFold structures) plus disordered (`pLDDT < 50`) UniProt functional motifs (NLS/NES, SLiMs, PTMs).

### PR-2 (`9.0.0a2`) — Generic Multi-System Collapse (`comavi summarize`) & Pluggable `EnergyBackend` Registry
- **Generic Hub-Gene Collapse (`comavi summarize`):**
  - Collapses arbitrary multi-system `variant × partner` CSVs into 1-row-per-variant summaries with strict QC gating (`--qc-strict`), clean max `ISDS-v1`, dominant axis/system/ΔΔG, per-partner JSON breakdown, and CSV/JSON/Markdown exports.
- **Pluggable `EnergyBackend` Architecture (`src/comavi/backends/`):**
  - Unified `EnergyBackend` interface and transparent `list_backends()` registry disclosing `license_type` and `validation_status` for `foldx51` (`validated_canonical`, proprietary academic), `geometry_only` (`triage_only`, open), and `stab_ddg` (MIT).

### PR-3 (`9.0.0a3`) — Optional 4-Tab Local Streamlit Workbench (`comavi ui`)
- Added optional `[ui]` extra (`streamlit>=1.36,<2`, zero impact on core `comavi` imports) with `comavi ui --port <PORT> --headless`:
  - **Tab 1:** Quick Monomer Triage / Run
  - **Tab 2:** Multi-System Summary (`comavi summarize`) with CSV/Markdown downloads
  - **Tab 3:** QC & Metal/IDR Inspector
  - **Tab 4:** Live Backend Registry & Validation Status

### PR-4 (`9.0.0a4`) — ADR 0022 Adjudication (`Z2-Scoped` Holo-Zn Mode) & `AnalyseComplex` Parser Fix
- Locked pre-registered Arm 1 (`ZIC3`, `n = 17`), Arm 2A (Human Domainome C2H2 zinc fingers, `n = 30`), and Arm 2B (`2OCJ` crystal p53 DBD, `n = 28`) benchmarks (`validation/zn_pilot/`).
- **Fixed `AnalyseComplex` Inter-Chain Clash Parser:** Production `FoldX51Backend` and pilot harness now parse inter-chain `Van der Waals clashes` strictly from `Interaction_*_AC.fxout` (never falling back to `Summary_*_AC.fxout` `IntraclashesGroup1`, which unmasked clean `ZIC3–GLI3` binding rescue of `K405E` `+1.56 ± 0.08 kcal/mol`).
- **Signed [ADR 0022](ADR_0022_zn_cofactor_axis.md) (`Z2-Scoped`):** Added opt-in `FoldX51Backend(cofactor_mode="holo_zn")` retaining `ZN` `HETATM` records, auditing post-`RepairPDB` coordination geometry (`1.9–2.7 Å`), emitting `metal_pcov_overscale_advisory` when `Partial Covalent Bonds != 0`, and excluding uncalibrated raw `pcov` spikes from frozen `ISDS-v1`.

### PR-5 (`9.0.0a5`) — ADR 0023 Adjudication (`O3-Scoped` MIT `ThermoMPNN` + `StaB-ddG` Backend)
- Built isolated PyTorch sidecar worker (`src/comavi/backends/_open_ddg_worker.py`) and gap-aware WT-verified ProteinMPNN residue mapper (`map_pdb_resseq_to_seq_index`), keeping core `comavi` lightweight and PyTorch-free.
- Benchmarked MIT-licensed **`ThermoMPNN`** (Dieckhaus et al., *PNAS* 2024) + **`StaB-ddG`** (Deng et al., *ICML* 2025) across `n = 63` calibration, `n = 61` COMAVI benchmark (`0` skips, `0/14` benchmark leakage), and out-of-sample `2OCJ` (`n = 28`, `ThermoMPNN ρ = 0.781 / 0.852 non-Zn`, `StaB-ddG ρ = 0.887`).
- **Signed [ADR 0023](ADR_0023_open_neural_backend.md) (`O3-Scoped`, `validated_open_alternative`):**
  - Disclosed `1BRS` SKEMPI 2.0 `train_pdb.pkl` leakage in `stabddg.pt`, verified strictly held-out binding calibration (`1JTG + 2HHB`, `n = 29`: `ρ = 0.580` vs. FoldX `0.575`), and locked leakage-free **Candidate 1 (`Uniform 2× Scale: k = 0.50` across all 3 axes, `calibration_mode="uniform_2x_adr0023"`)**:
    - Statistical parity with frozen FoldX 5.1 (`MC = 0.6518` vs. `0.6607`, `p = 1.000`; `SA = 0.7342` vs. `0.7468`, `p = 1.000`; `AM39 AUROC = 0.8117` vs. `0.8149`, `p = 0.985`), **`0/14` benign FP** (`MLH1 K618E` margin `+0.16 kcal/mol`), and **lower structurally silent FPR (`14.8%` vs. `18.5%`)**.
  - Always preserves both `raw_ddg` and `calibrated_ddg`, emits mandatory `metal_limitation_advisory` (pairing neural scoring with Phase 1 `metal_coordinating` flagging), and remains excluded from frozen FoldX 5.1 `ISDS-v1`—securing open-source continuity past FoldX 5.1's **`2027-01-31`** binary expiration.

### PR-6 (`9.0.0b1`) — Interactive 3Dmol.js Viewer, Sidecar Auto-Discovery & Zero-FoldX Spaces Lite
- **Zero-Dependency 3Dmol.js HTML Builder (`src/comavi/ui/viewer3d.py`):**
  - Pure-Python `build_3dmol_html(...)` with JS-safe coordinate escaping, AlphaFold pLDDT 4-band vs. chain coloring, red sticks+spheres+labels on mutated residues, cyan interface sticks, gold `HETATM` metal spheres (`ZN/MG/CA/FE/CU/MN`) with coordinating sticks, and an offline CDN fallback banner.
  - Embedded interactively in **Tab 1** and **Tab 3** of `comavi ui` with live `pLDDT` vs. `Chain` toggles.
- **UI Backend Ergonomics:**
  - Wired `COMAVI_OPEN_DDG_PYTHON` / `../venv-open-ddg/bin/python` auto-discovery for `stab_ddg` and an opt-in `holo_zn` checkbox (displaying the `ADR 0022` `Z2-Scoped` advisory) for `foldx51` in Tab 1.
- **Zero-FoldX Spaces / Docker Lite Scaffold (`deploy/spaces/`):**
  - Added `deploy/spaces/Dockerfile` and `deploy/spaces/README.md` to deploy `comavi ui --port 7860 --headless` with zero proprietary FoldX dependencies and optional MIT open-neural sidecar support.

### PR-7 (`9.0.0b2`) — Fail-Closed Single-Backend Consistency & `ISDS-v1` Eligibility Firewall
- **Single-Backend / Calibration / Cofactor Validator (`src/comavi/summarize/collapse.py`):**
  - Added `MixedBackendError` and `validate_backend_consistency(...)` at the entry of `collapse_variant_results(...)`, refusing to silently mix heterogeneous `energy_backend` (or `backend`), `calibration_mode`, or `cofactor_mode` rows unless explicitly overridden (`allow_mixed_backends=True`, which appends `mixed_backend_override` to `qc_flags` and suppresses `clean_max_isds_v1` to `NaN`). Legacy v7/v8 CSVs without `energy_backend` pass cleanly as `"legacy_unspecified"`.
- **`ISDS-v1` Eligibility Firewall:**
  - Enforced across `collapse_variant_results(...)`: rows with `isds_v1_eligible=False`, `energy_backend ∈ {"stab_ddg", "geometry_only"}`, `cofactor_mode="holo_zn"`, or mixed-backend overrides are strictly excluded from `clean_max_isds_v1` (masked to `NaN`), and collapsed tables emit self-documenting `energy_backend` and `isds_v1_eligible` columns.
- **CLI & UI Integration:**
  - `comavi summarize` adds `--allow-mixed-backends` and exits with code `2` + diagnostic stderr message on `MixedBackendError`.
  - Streamlit Tab 2 displays detected `energy_backend` / `isds_v1_eligible` badges, catches `MixedBackendError` cleanly with a clear error banner, and provides an unchecked-by-default mixed-backend override checkbox.

### `9.0.0b3` Polish — Responsive 3Dmol.js Auto-Zoom, Tab 1/2 Cleanup & v9 CI
- **3Dmol.js Viewer (`src/comavi/ui/viewer3d.py`):** Full responsive width (`width: 100%`) with resize handling, automatic camera centering on mutated residue selection (`zoomTo` + `zoom(0.85)`), and overlay `Zoom to mutations` / `Reset full view` buttons.
- **Tab 1 & Tab 2 Workbench UX (`src/comavi/ui/app.py`, `src/comavi/features/metal.py`):**
  - High-signal Tab 1 column ordering (`format_tab1_preview_dataframe`) dropping all-`None` multimer columns and redundant `scope_interpretation` from the on-screen preview (retained in full CSV export), plus live `AFDBFetchResult` `.cif` → `stab_ddg` compatibility and leading-`0` UniProt accession validation.
  - Tab 2 reports `"N/A (not in CSV)"` when `metal_coordinating` is absent from legacy CSVs, adds interactive Gene / Best Tier / QC-flagged quick filters, and refines neutral (`|ΔΔG| < 1.0`) replicate-CI warnings (reducing CHD cohort QC flags from `87/144` to `30/144`).
  - Updated apo metal cluster advisory to backend-neutral copy (`"apo FoldX and neural ΔΔG models may underestimate destabilization"`) and added `.github/workflows/v9.yml`.
