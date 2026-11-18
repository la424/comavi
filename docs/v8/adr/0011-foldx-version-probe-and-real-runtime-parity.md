# ADR 0011: Parseable FoldX version output is evidence even when `--version` exits nonzero

## Status

Accepted for COMAVI v8 PR-09.

## Context

The fresh macOS FoldX 5.1 parity run executed the pinned ZIC3 C297F fixture
through the normal v8 protein adapter twice per view. All four FoldX runs
completed successfully. The observed monomer, complex-fold, and ZIC3-MDFI
binding values were repeatable and reproduced the captured historical values.

The attestation nevertheless reported `review_required`. The only warning was
created during metadata inspection because this FoldX executable prints the
parseable string `FoldX 5.1` for `--version` and then exits with status 255.
The scoring commands themselves returned successfully and their output
contracts passed.

Treating every nonzero metadata-probe exit as a scoring-compatibility warning
confuses an executable's command-line convention with the behavior of the
scientific commands that COMAVI actually uses.

## Decision

For the `version` metadata probe only, COMAVI treats a nonzero exit as
informational when the combined stdout and stderr contain an unambiguous,
parseable FoldX version string.

The runtime record retains:

- the exact nonzero return code;
- the complete bounded stdout and stderr hashes;
- an informational issue named
  `version_probe_nonzero_exit_with_valid_output`; and
- the parsed version used for compatibility review.

A nonzero exit remains a warning when the version cannot be parsed. Timeouts,
truncated probe output, missing commands, unexpected versions, executable-hash
mismatches, and scoring-command failures retain their existing severity.

Fresh runtime attestation remains the decisive execution gate. A parseable
version string alone never establishes execution readiness.

## Consequences

- The exact FoldX 5.1 binary used in the uploaded parity run is no longer
  downgraded solely because `--version` exits 255.
- The uploaded run establishes fresh protein-only execution, perfect
  repeatability for the pinned fixture, and historical numerical parity.
- A new PR-09 attestation run is still required to produce a machine-readable
  bundle with `status=pass` under the corrected rule.
- `scientifically_validated` remains false. Runtime parity does not validate
  FoldX energetics generally, clinical interpretation, or any DNA-aware mode.
- Other metadata and scoring commands remain fail-closed.
