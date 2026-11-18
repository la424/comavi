# ADR-0005: Exact variant input normalization and source provenance

- Status: accepted for COMAVI v8 alpha
- Scope: public and CHD/BAF workflows only
- Frozen benchmark impact: none

## Context

The frozen v7 runner accepts a protein-substitution table with `gene`,
`ref_aa`, `position`, and `alt_aa`. That representation is sufficient for a
missense FoldX calculation, but it is not sufficient for GPN-Star,
AlphaGenome, transcript-aware consequence interpretation, or exact indels.
Protein substitutions can also map to more than one genomic allele, so a
pipeline must not silently reconstruct a genomic variant from a protein label.

## Decision

COMAVI v8 accepts three input classes:

1. Legacy protein-substitution CSV.
2. Exact genomic CSV with VCF-compatible REF and ALT alleles.
3. VCF or VCF.GZ.

The input layer emits separate genomic, transcript, and protein identities and
links each identity to its source line. It does not fan a variant into a
structural system and does not invoke FoldX.

### Genomic identity rules

- Genome build is mandatory for genomic input.
- VCF metadata may supply an unambiguous GRCh37 or GRCh38 build.
- A command-line build that conflicts with source metadata is an error.
- Multiallelic VCF records are decomposed into separate alleles.
- Common VCF prefix and suffix context may be trimmed while retaining an
  anchor base.
- Reference-backed repeat-context left alignment is not performed in this
  tranche and is disclosed in the normalization manifest.
- Symbolic alleles, breakends, spanning deletions, and missing ALT values are
  rejected as unsupported rather than guessed.

### Consequence rules

- Transcript consequences require an exact genomic allele, gene, transcript
  accession, consequence type, and HGVSc.
- Protein consequences require a valid linked transcript consequence.
- Missense consequences additionally require explicit reference amino acid,
  position, and alternate amino acid.
- Bare and accession-prefixed HGVSc/HGVSp are accepted, but the stored
  component is normalized to `c.`/`n.` or `p.` form while the source file is
  retained by SHA-256.
- A protein-only record remains protein-only. It cannot be submitted to a
  genomic provider until an exact allele is supplied.

### Privacy and provenance

- Source file name and SHA-256 are recorded; absolute local paths are not.
- Source line numbers and optional record identifiers are retained.
- VCF sample columns are counted but sample values and genotypes are not
  retained by the normalizer.
- Duplicate normalized identities are deduplicated, while every source link is
  retained.

### Error behavior

Row-level problems become structured issues. Valid records may still be
written for review, but the CLI exits nonzero when any input error exists
unless the user explicitly supplies `--allow-partial`.

## Consequences

This design permits exact GPN-Star and AlphaGenome provider joins without
changing the structural benchmark. It also makes unresolved collaborator
records visible instead of converting them into apparently complete rows.
Reference-backed normalization and transcript consequence annotation remain
separate later capabilities.
