# ADR 0016: Validate the GPN-Star remote backend with an immutable sentinel

## Status

Accepted, as amended by ADR 0018.

## Context

The first live GPN-Star run returned an empty result for a row known to exist in
the pinned official release. Treating that result as true absence would create
a false negative annotation.

## Decision

Remote GPN-Star access requires a pinned Parquet revision, an explicitly tested
Polars version range, and a successful immutable sentinel query before any
empty user query can be interpreted as `not_available`.

Backend validation failure is a provider error. It never becomes allele
absence.

## Consequences

- Remote lookups fail closed when compatibility is uncertain.
- Compatibility is established by a live, score-set-specific sentinel rather than by a cross-model example.
- Annotation provenance records the backend and compatibility state.
- Local mirrors remain supported but are not mislabeled as remotely validated.
