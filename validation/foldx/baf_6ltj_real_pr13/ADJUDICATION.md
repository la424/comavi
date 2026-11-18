# COMAVI v8 PR-13 external validation adjudication

## Accepted evidence

The exact FoldX 5.1 executable with SHA-256
`f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50`
completed all five experimental-structure BAF variant runs with five replicates
per variant. The pilot produced 20 successful structural-axis results and
retained the three ATPase-region variants as geometry-only observations.
AlphaMissense and Franklin imports also completed successfully.

## GPN-Star finding

The GPN-Star mammalian lookup returned `not_available` for the official
sentinel allele GRCh38 `chr21:5010065 T>A`, although the pinned release contains
that row with `llr_calibrated=-1.774`. The environment installed Polars 2.1.0
under the original `polars>=1.44,<3` constraint. This result is adjudicated as
a backend validation failure, not true allele absence. PR-14 pins the
live-tested Polars 1.x range, adds a mandatory remote sentinel check, and
prevents backend failures from becoming false `not_available` results.

## AlphaGenome finding

No live Atlas query was attempted because `ALPHA_GENOME_API_KEY` was absent.
The explicit missing-credential path behaved as designed. This does not count
as live AlphaGenome validation.

## Scientific boundary

The pilot did not estimate mutant protein-DNA energy, did not alter ISDS-v1,
and did not emit a pathogenicity classification.
