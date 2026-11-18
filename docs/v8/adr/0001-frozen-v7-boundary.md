# ADR 0001: Preserve the benchmarked v7 implementation as a frozen boundary

- Status: Accepted
- Date: 2026-11-02

## Context

The benchmark, CHD workflow, and public runner currently share the v7 engine.
Adding cryo-EM, nucleic-acid handling, new quality semantics, or genomic evidence
directly to that engine could change the code path underlying already written
benchmark results.

## Decision

The v7 benchmark baseline is pinned to release `v3.0.1-methods`, commit prefix
`63c67fe`. Active development uses a new installable package under `src/comavi/`.
The v8 package must not import `scripts/comavi_v7`.

Protected implementation, input, and canonical-output paths are listed in
`docs/v8/frozen_v7_paths.json`. CI compares those paths with the release tag.

## Consequences

- Published benchmark behavior remains reproducible.
- V8 can correct unsafe behavior without silently rewriting historical values.
- Legacy parity is tested deliberately rather than achieved through shared
  imports.
- A future benchmark-maintenance change requires a separate review and an
  explicit override; it cannot be bundled into ordinary v8 development.
