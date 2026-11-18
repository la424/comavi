# Benchmark drift audit

## Purpose

The published benchmark must remain reproducible while the active CHD and
public workflows evolve. A repository can contain benchmark-analysis changes
without changing calculation logic, but it can also change a shared engine in
a way that affects benchmark, CHD, and public results simultaneously.

The audit classifies changed paths instead of inferring safety from a commit
message or directory name.

## Command

```bash
comavi audit benchmark-drift /path/to/comavi \
  --baseline v3.0.1-methods \
  --out benchmark_drift_audit
```

Add `--json` for a machine-readable terminal summary.

## Change classes

- `shared_v7_calculation_engine`: any change under `scripts/comavi_v7/`.
- `chd_public_execution`: generic and CHD entry points/configuration.
- `benchmark_execution`: benchmark launch and verification surfaces.
- `benchmark_analysis_results`: benchmark statistics, figures, and reference
  outputs.
- `v8_active_development`: new COMAVI v8 code and tests.
- `documentation_release`: documentation, citation, and release metadata.
- `other`: paths requiring manual adjudication.

## Decision rule

A shared-v7 change is a hard regression gate. CHD/public entry-point changes
require targeted integration tests even if the core engine is unchanged.
Benchmark-analysis changes can leave raw calculations unchanged, but reported
thresholds, tiers, figures, or conclusions may still change and should be
reviewed as benchmark-output changes.

## Worktree scope

The report distinguishes committed baseline-to-HEAD changes from staged,
unstaged, and untracked local files. This matters when the public GitHub branch
looks safe but the working checkout contains unpublished changes.

## Outputs

The audit writes:

- `benchmark_drift_audit.json`
- `benchmark_drift_changes.csv`
- `benchmark_drift_audit.md`
- `benchmark_drift_manifest.json`

The output directory is atomic and hash-registered. The command does not alter
Git state or repository files.
