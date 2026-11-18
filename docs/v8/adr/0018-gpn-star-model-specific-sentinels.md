# ADR 0018: Validate each GPN-Star model with its own shard sentinel

## Status

Accepted. This amends ADR 0016.

## Context

The official dataset-card example at GRCh38 `21:5010065 T>A` is present in the
vertebrate score set. The immutable release manifest shows that the mammalian
and primate chr21 shards begin 64 bases later, at `5,010,129`.

PR-14 reused the vertebrate example as a mammalian backend sentinel. Both
Polars 2.1.0 and 1.44.2 correctly returned no mammalian row at a position outside
the mammalian shard bounds. The failure was misdiagnosed as a version-specific
remote-read defect.

## Decision

- A remote sentinel is inseparable from one score set.
- The vertebrate sentinel retains the exact published allele and values.
- Mammalian and primate sentinels use their own immutable chr21 lower-bound
  positions and require the complete three-alternate SNV row set.
- Backend validation state is tracked per score set.
- Polars `>=1.42.1,<3` is eligible, but every score set must still pass its live
  sentinel before user absence can be interpreted as `not_available`.
- The release-manifest hash and shard identities are pinned in provenance.

## Consequences

- A valid cross-model absence no longer becomes a provider failure.
- Polars 2.x is no longer excluded based on the invalid cross-model test.
- Remote failures remain fail-closed.
- Vertebrate, mammalian, and primate validation evidence remains distinct.
