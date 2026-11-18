# ADR 0010: Verify real FoldX output contracts before DNA execution

## Status

Accepted for COMAVI v8 PR-08.

## Context

A deterministic executable mock can test subprocess isolation, expected-file
handling, parsers, failure states, and output provenance. It cannot prove that a
real FoldX 5.1 installation emits the assumed filenames, tables, labels, chain
groups, or numerical relationships.

A captured successful v7 ZIC3–MDFI C297F smoke contains raw BuildModel and
AnalyseComplex files together with the final COMAVI summary. Its numerical
outputs can therefore serve as a compatibility contract. Its exact historical
binary identity cannot serve as a runtime identity contract because the
captured run command and metadata package name different executable paths.

DNA-aware work would compound uncertainty if the standard protein-only runtime
contract remained untested.

## Decision

COMAVI adopts two separate verification stages.

### Historical-output verification

`comavi foldx verify-historical` verifies the captured context without rerunning
or reinterpreting the published benchmark. It:

1. verifies the available checksum registry;
2. reports legacy collector limitations explicitly;
3. cross-checks BuildModel `Dif`, `Raw`, and `PdbList` evidence;
4. verifies the exact AnalyseComplex chain groups;
5. recomputes monomer, complex-fold, and binding differences;
6. compares them with the captured structural-results table; and
7. records which parts of runtime identity remain unresolved.

### Fresh runtime attestation

`comavi foldx attest-protein-runtime` hashes one exact executable and executes a
pinned fixture repeatedly through the normal v8 adapter. A passing attestation
requires:

1. valid runtime metadata prerequisites;
2. successful, hash-verified execution bundles;
3. exactly one requested result per metric and repeat;
4. repeat-to-repeat spread within a declared tolerance; and
5. agreement with pinned historical values within a declared tolerance.

The attestation is a separate immutable bundle. It does not mutate the original
runtime-inspection bundle and does not set `scientifically_validated=true`.

BuildModel is accepted only when `Dif`, `Raw`, and `PdbList` agree. An
AnalyseComplex file is accepted only when its group fields equal the requested
reviewed chain pair.

FoldX 5 automatic rotabase use may be recorded without a materialized
standalone file. The exact executable hash and rotabase strategy remain part of
the execution record.

## Consequences

- Real output assumptions become executable regression tests.
- A valid energy associated with the wrong mutant label or chain pair is
  rejected.
- Historical numerical coherence is not confused with historical executable
  provenance.
- A fresh runtime can be execution-attested without being called
  scientifically validated.
- DNA development remains blocked until the standard protein path passes on the
  actual host binary.
- A changed binary hash, fixture, tolerance, or metric evidence yields a
  distinct attestation identity.
