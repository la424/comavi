# ADR 0016: Validate the GPN-Star remote backend with an immutable sentinel

## Status

Accepted.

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
- Polars 2.x is temporarily excluded until validated explicitly.
- Annotation provenance records the backend and compatibility state.
- Local mirrors remain supported but are not mislabeled as remotely validated.
