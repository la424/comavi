# ADR 0007: Explicit reference-sequence mapping before structural modeling

## Status

Accepted for COMAVI v8 PR-04.

## Context

A structure chain, a gene symbol, a transcript consequence, and a protein
reference position are related but are not interchangeable identities. The v7
workflow supports uniform numeric offsets, which are convenient for simple
constructs but cannot represent internal deletions, tags, engineered residues,
isoform differences, repeated sequence motifs, insertion codes, or biological
assemblies containing several physical copies of one protein.

FoldX mutation syntax ultimately addresses a concrete residue in a concrete
coordinate chain. A defensible public workflow therefore needs to establish,
before any energy calculation, exactly how a supplied protein reference maps to
an inspected structure component and whether the wild-type residue identity is
present in the coordinates.

## Decision

COMAVI v8 maps structures to protein references through a separate,
FoldX-independent stage.

The stage requires:

1. A cryptographically verified `comavi structure inspect` bundle.
2. A user-supplied protein FASTA.
3. An explicit CSV assigning each physical `component_id` to one FASTA record
   and one version-aware protein accession.

COMAVI does not infer an isoform from a gene symbol. It does not reconstruct a
protein accession from a variant label. It does not assume one uniform numeric
offset.

A unique exact subsequence placement is preferred. Otherwise, a deterministic
global pairwise alignment is used with free reference-protein terminal flanks
but penalized unaligned structure residues. Multiple equally scoring placements
that produce different residue maps are blocked rather than resolved by an
arbitrary tie-breaker.

The stage emits two levels of evidence:

- A component-level alignment summary with identity, coverage, mismatch,
  ambiguity, method, and scoring specification.
- One record per observed protein residue, retaining label/auth numbering,
  mapped reference position, polymer/observed/reference amino acids, and a
  fail-closed status.

The residue statuses are:

- `exact`: polymer, observed, and reference amino acids agree.
- `reference_mismatch`: a mapped position exists but identities disagree.
- `ambiguous`: placement or amino-acid identity is not uniquely confirmable.
- `missing`: no defensible reference position is available.

Only `exact` mappings are eligible to satisfy a later wild-type identity gate.

## Consequences

- Repeated copies of the same gene can map independently while using the same
  reference sequence.
- Internal indels and construct boundaries remain visible instead of being
  compressed into an offset.
- Engineered or non-wild-type source structures are detectable before FoldX.
- A mapping output is reviewable and reusable without rerunning sequence
  alignment.
- A successful sequence mapping still does not imply sufficient side-chain
  coordinate quality; residue quality remains a separate gate.
- Reference retrieval remains outside PR-04. Curated bundles may provide pinned
  FASTA files, while custom users must supply their intended references.
