# ADR 0003: Fail closed and preserve structured non-results

- Status: Accepted
- Date: 2026-11-02

## Context

A missing chain or residue must not be replaced with another chain, and an
unsupported provider query must not become a blank cell that downstream code can
misinterpret as zero or benign.

## Decision

Every attempted structural axis and annotation returns an explicit status.
Numerical values are permitted only for successful records. Non-success records
must state a reason. Protein-protein binding requires a declared partner group;
V8 never infers all-versus-all partners.

Core structural statuses are:

- `success`
- `not_evaluable`
- `input_error`
- `engine_error`
- `quality_gate_failed`
- `skipped`
- `not_applicable`

Provider-specific statuses include `requires_genomic_allele`,
`unsupported_variant_type`, `missing_credentials`, and `provider_error`.

## Consequences

- Missing evidence is distinguishable from neutral evidence.
- Batch runs can continue while preserving per-axis failures.
- Public reports can explain why an output is absent.
- Downstream summaries cannot silently treat failed calculations as zero.
