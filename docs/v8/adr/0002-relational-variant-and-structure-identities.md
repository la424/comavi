# ADR 0002: Use relational variant and structure identities

- Status: Accepted
- Date: 2026-11-02

## Context

A protein substitution is insufficient to query genomic models and can map to
more than one transcript or genomic allele. Likewise, a gene symbol is
insufficient to identify one physical copy of a subunit in a multimeric or
symmetric assembly.

## Decision

V8 represents separate linked records for:

1. Exact genomic allele.
2. Transcript consequence.
3. Protein consequence or protein-only substitution.
4. Immutable structure source.
5. Physical component instance.
6. Reference-protein-to-structure residue mapping.
7. Explicit analysis view and partner groups.

Identifiers are deterministic hashes of canonical identity fields. User-facing
labels remain metadata and are not used as join keys.

## Consequences

- GPN-Star and AlphaGenome attach to genomic alleles.
- AlphaMissense attaches to an exact protein consequence.
- Structural results can fan one variant across multiple views without
  duplicating or overwriting provider annotations.
- Homomers and repeated subunits remain distinct.
- Transcript disagreements become visible data rather than silent row merges.
