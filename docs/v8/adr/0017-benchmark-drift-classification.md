# ADR 0017: Classify repository drift by scientific execution surface

## Status

Accepted.

## Context

Benchmark analysis, shared calculation code, CHD execution, public execution,
and documentation coexist in one repository. A file-count or commit-message
review cannot determine which scientific results may change.

## Decision

COMAVI v8 provides a read-only Git audit that classifies committed and working-
tree changes by execution surface. Any `scripts/comavi_v7/` change is a hard
review gate. CHD/public entry changes and benchmark execution changes receive
separate flags from benchmark analysis and reporting changes.

## Consequences

- The frozen baseline can remain explicit while later benchmark reporting
  evolves.
- Local unpublished changes are visible independently from public GitHub.
- A safe audit result is evidence about path scope, not a substitute for
  numerical regression testing when a calculation surface changed.
