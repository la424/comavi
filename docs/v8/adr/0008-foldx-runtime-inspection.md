# ADR 0008: Inspect and pin FoldX before any scoring command

## Status

Accepted for COMAVI v8 PR-05 and clarified in PR-06.

## Context

FoldX is a separately supplied, licensed executable rather than a Python
package managed by COMAVI. A path named `foldx` does not establish the program
version, binary identity, command surface, parameter-data strategy, or the
behavior of DNA-aware commands. The directory containing a FoldX executable is
also not evidence about which COMAVI source tree generated a historical result.

The official FoldX manual distinguishes FoldX 4, which requires
`rotabase.txt` in the working directory, from FoldX 5, which can create the file
automatically. Therefore, the absence of a pre-existing rotabase file is not by
itself an incompatibility for FoldX 5. It is still necessary to identify the
parameter data actually used by a scientific scoring run.

Official source:

- https://foldxsuite.crg.eu/documentation

## Decision

COMAVI v8 provides a non-scoring runtime-inspection stage:

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --out foldx_runtime
```

An optional external rotabase can be supplied explicitly:

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --rotabase /path/to/rotabase.txt \
  --out foldx_runtime
```

The inspection stage:

1. Resolves the executable supplied explicitly or through `FOLDX_BINARY`.
2. Records its basename, size, SHA-256 hash, binary format, architecture, and
   reported version.
3. Runs bounded metadata probes in an isolated temporary directory.
4. Records the advertised command and option surface needed by COMAVI.
5. Resolves an external `rotabase.txt` explicitly, from `FOLDX_ROTABASE`, or
   from one unambiguous conventional location when one exists.
6. Fails closed when more than one external rotabase candidate is present.
7. For FoldX 5 or later, permits a metadata state of
   `foldx5_auto_generated` when no external file is present.
8. Stores external rotabase basename, size, hash, and discovery method without
   copying the file.
9. Removes absolute binary and rotabase paths from generated artifacts.
10. Writes a cryptographically hashed, atomically replaced inspection bundle.

Readiness is deliberately split into separate gates:

- `runtime_prerequisites_ready`: metadata, required commands, and a resolved
  parameter-data strategy permit a controlled smoke test.
- `scoring_smoke_tested`: a later isolated FoldX scoring smoke test succeeded
  and captured the parameter data actually used.
- `execution_ready`: both of the preceding conditions are true.
- `dna_scoring_smoke_tested`: dedicated DNA command behavior has been tested.
- `dna_execution_ready`: base execution readiness, advertised DNA capability,
  and the DNA smoke test are all true.

When FoldX 5 creates `rotabase.txt` during a future smoke test, COMAVI will hash
that generated file and retain its provenance before any scientific scoring
run is marked execution-ready.

FoldX 5.1 is the initial tested compatibility target. A different version is
retained but marked `review_required` until its command behavior is validated.
Missing required commands make the runtime incompatible.

The advertised presence of `DNAContact` and `--complexWithDNA` establishes only
that the binary exposes the expected command surface. It does not validate
numerical behavior or promote the DNA axis beyond beta status.

## Consequences

- Every future FoldX result can cite an exact executable and the exact
  parameter-data artifact used by that run.
- A FoldX 5 installation is not incorrectly rejected merely because a
  pre-existing rotabase was not found.
- Metadata compatibility cannot be mistaken for successful scoring execution.
- Older source trees and arbitrary executable storage locations remain separate
  from active COMAVI source provenance.
- CI can test the contract with a metadata-only mock and no proprietary binary.
- Actual FoldX scoring, generated-rotabase capture, output parsing, and DNA
  validation remain later work.
