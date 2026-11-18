# PR-13 review: provider layer and tested BAF pilot

## Scope

PR-13 adds two independent annotation providers and an eight-variant,
experimental-structure BAF pilot. It does not modify the frozen v7 benchmark,
ISDS-v1, or the scientific gate on mutant protein-DNA energetics.

## Annotation providers

- Pinned precomputed GPN-Star GRCh38 SNV lookup.
- AlphaGenome Atlas through the official optional client.
- Exact AlphaMissense score/classification imports from local CSV or TSV.
- Exact Franklin classification imports from local CSV or TSV.
- Exact genomic-allele identity validation.
- Explicit unavailable, credential, and unsupported-variant statuses.
- Atomic long-form outputs with semantic tamper detection.
- `comavi doctor` capability report.

## BAF pilot

The pinned 6LTJ coordinate archive is included as an offline integration
fixture. The pilot covers eight reviewed missense substitutions:

- ACTB E117D and N296K.
- ACTL6A R377W.
- SMARCA4 R451P and T453I.
- SMARCA4 A826S, T859M, and T894M.

The first five run through the complete protein FoldX subprocess contract using
explicit ARP-module partners. The final three retain the independently
validated wild-type DNA geometry and are not assigned unvalidated mutant DNA
energies.

## Validation boundary

A dynamic FoldX simulator exercises every subprocess, output-table, replicate,
partner-group, hash, and semantic contract on the real 6LTJ structure. The
external validation runner is required to execute the same five variants with
the attested FoldX 5.1 binary. Mock integration and real FoldX runtime parity
are separately identified; neither is represented as the other.
