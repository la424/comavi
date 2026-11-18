# ADR 0019: Rebaseline the frozen-v7 guard to the audited v7.7-finalize state

## Status

Accepted (PR-16, 8.0.0a16). This amends ADR 0001 and is bound to ADR 0017.

## Context

`scripts/verify_frozen_v7_boundary.py` compared the protected v7 paths against
`v3.0.1-methods` (`63c67fe`). The reviewer-response work on `v7.7-finalize`
(v10.0–v11.0) intentionally changed 54 protected paths, mostly regenerated
analysis outputs under `reference_outputs/` plus
`scripts/apply_concordance_v5.py`. The guard therefore failed (exit 1) on the
pristine `v7.7-finalize` checkout, before any v8 code was applied. That
contradicted the benchmark drift audit (ADR 0017), which classified the same
203 committed changes as benchmark analysis/results only:

- shared v7 calculation engine changed: false
- CHD/public execution surface changed: false
- benchmark execution surface changed: false

A guard that fails on the accepted benchmark state cannot detect a new,
unintended change. In practice the only way past it would have been the
override variable, which disables the check altogether.

## Decision

- The guard baseline is the full commit
  `7f60a4e93576591b16734ac8c9c61a7786e27c20` (`v7.7-finalize` HEAD at audit
  time). It is pinned as a commit, not the moving branch name.
- The manifest names its clearance evidence
  (`validation/benchmark/v7_7_finalize_drift_gate.json`). The guard fails
  closed (exit 2) unless that evidence records `status = pass`, certifies
  exactly the guarded commit as `head_commit`, and records `false` for the
  shared-engine, CHD/public and benchmark-execution change flags.
- `v3.0.1-methods` stays recorded as `historical_methods_baseline`. It remains
  the default baseline of `comavi audit benchmark-drift`, which continues to
  classify all drift since the published methods release.
- The protected path list is unchanged.

## Consequences

- The guard passes on `comavi-v8`, whose protected paths are byte-identical
  to `v7.7-finalize`, and again rejects any new edit to a protected path
  (exit 1). A checkout without the evidence file fails closed (exit 2).
- A future intentional benchmark change requires three steps: rerun the drift
  audit at the new commit, commit its passing gate evidence, and update this
  manifest. The guard refuses a manifest whose evidence does not certify the
  pinned commit.
- Regression tests: `tests/v8/test_frozen_boundary.py` (evidence-linkage
  cases and a repository-manifest binding test).
