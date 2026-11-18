# ADR 0013: preserve mmCIF reference coordinates and gene aliases

## Status

Accepted for COMAVI 8.0.0a10.

## Context

PDBx/mmCIF files can describe a construct as a segment of a canonical database
sequence. The sequence text may begin at a canonical coordinate other than one.
Treating such a segment as a new position-one reference silently shifts variant
coordinates. This occurred in the first real BAF integration: ACTL6A chain J is
declared against UniProt O96019 over canonical interval 12-417, and ARID1A
chain L is declared against O14497 over 991-2285.

The archive can also report several gene symbols for one entity. These fields
may mix current symbols, aliases, and historical BAF names. Choosing the first
symbol would create a false canonicalization rule.

## Decision

1. A reference sequence carries an explicit positive `coordinate_start` and
   derived `coordinate_end`.
2. A component-reference assignment carries `reference_start`; legacy
   assignment tables default to one.
3. Residue mappings report canonical position as
   `coordinate_start + aligned_reference_index`.
4. `comavi structure extract-references` may extract one unambiguous
   UniProt-mapped segment from `_struct_ref` and `_struct_ref_seq` metadata.
5. Components with multiple archive reference segments are blocked rather than
   concatenated automatically.
6. All reported gene symbols are retained as `gene_aliases`. `gene` is assigned
   automatically only when one unique symbol is present.
7. Gene aliases are never used to select an isoform or to override accession-
   and sequence-based mapping.

## Consequences

- ACTL6A R377 is mapped as canonical residue 377 rather than segment-relative
  residue 366.
- Partial archive segments can support residue-gated structural preflight while
  retaining a clear limitation that they are not a live transcript or isoform
  query.
- BAF aliases such as ACTL6A/BAF53/BAF53A remain available for review without
  an arbitrary preferred-symbol decision.
- Exact source bytes and mapping tables remain part of the audit trail.
