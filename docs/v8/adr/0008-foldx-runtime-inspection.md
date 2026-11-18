# ADR 0008: Inspect and pin FoldX before any scoring command

## Status

Accepted for COMAVI v8 PR-05.

## Context

FoldX is a separately supplied, licensed executable rather than a Python
package managed by COMAVI. A path named `foldx` does not establish the program
version, binary identity, command surface, or rotabase identity. In particular,
DNA-aware analysis depends on capabilities that are not present in every
historical installation.

A reproducible COMAVI run must identify the actual executable and required data
file without copying or redistributing either asset. The directory containing a
FoldX executable is not evidence about which COMAVI source tree generated a
historical result.

## Decision

COMAVI v8 adds a non-scoring runtime-inspection stage:

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --rotabase /path/to/rotabase.txt \
  --out foldx_runtime
```

The stage:

1. Resolves the executable supplied explicitly or through `FOLDX_BINARY`.
2. Records its basename, size, SHA-256 hash, and reported version.
3. Runs bounded metadata probes in an isolated temporary directory.
4. Records the advertised command and option surface needed by COMAVI.
5. Resolves `rotabase.txt` explicitly, from `FOLDX_ROTABASE`, or from one
   unambiguous conventional location.
6. Fails closed when more than one rotabase candidate is present.
7. Stores rotabase basename, size, hash, and discovery method without copying
   the file.
8. Removes absolute binary and rotabase paths from generated artifacts.
9. Writes a cryptographically hashed, atomically replaced inspection bundle.

FoldX 5.1 is the initial tested compatibility target. A different version is
retained but marked `review_required` until its command behavior is validated.
Missing required commands make the runtime incompatible. Missing rotabase data
prevents execution readiness but does not prevent metadata inspection.

The advertised presence of `DNAContact` and `--complexWithDNA` establishes only
that the binary exposes the expected surface. It does not validate numerical
behavior or promote the DNA axis beyond beta status.

## Consequences

- Every future FoldX result can cite an exact executable and rotabase hash.
- Older source trees and arbitrary executable storage locations cannot be
  conflated with the active COMAVI implementation.
- Public users receive a clear preflight result before a long calculation.
- CI can test the contract with a metadata-only mock and no proprietary binary.
- Actual FoldX scoring, output parsing, and DNA validation remain later work.
