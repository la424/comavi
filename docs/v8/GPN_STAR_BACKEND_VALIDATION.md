# GPN-Star remote-backend validation

## Problem addressed

A remote Parquet lookup can fail in a way that resembles true allele absence.
For evolutionary annotation, silently converting that failure into
`not_available` is scientifically unsafe.

The first two external COMAVI v8 checks used the official dataset-card example
allele:

```text
GRCh38 chr21:5010065 T>A
llr_calibrated = -1.774
abs_llr_calibrated = 1.774
```

That row belongs to the **vertebrate** score set. The immutable release manifest
shows different chr21 lower bounds for the three human models:

```text
vertebrate: 5,010,065
mammalian:  5,010,129
primate:    5,010,129
```

The earlier code queried the vertebrate example against the mammalian shard.
The empty result was therefore a correct cross-model absence, not evidence of a
Polars incompatibility or a missing canonical row.

## Compatibility policy

The production remote backend now requires all of the following:

1. An immutable GPN-Star Parquet revision.
2. A Polars version in the supported range `>=1.42.1,<3`.
3. A successful sentinel query tied to the exact requested score set.
4. Three alternate-allele rows at the pinned shard-boundary position.
5. One consistent reference allele and the complete three-base alternate set.
6. Finite signed and independently calibrated absolute LLR values.
7. For the vertebrate model, reproduction of the exact published example row.
8. Exact chromosome, position, reference, and alternate identity for user rows.

Only after those checks can an empty user-allele result become
`not_available`. Any earlier failure becomes `provider_error`.

## Pinned release identity

Every annotation bundle records:

- Dataset name.
- Public release revision.
- Release-manifest SHA-256.
- Immutable Parquet revision.
- Polars version.
- Backend type.
- Score sets that passed their own live sentinel.
- Requested score sets.
- Exact join keys.

The score-set sentinels also pin each chr21 shard's SHA-256, byte size, row
count, and coordinate bounds from the official release manifest. These values
are provenance declarations; the live read-path check does not download and
rehash the complete 0.8 GB shard.

## Local and air-gapped modes

Local CSV and Parquet mirrors remain supported. Local sources are not described
as remote-sentinel-tested. Their file identity and exact row validation remain
part of the annotation bundle. This distinction prevents a local mirror from
being represented as the canonical remote release without evidence.

## Scientific interpretation

GPN-Star is an evolutionary-constraint evidence source. The vertebrate,
mammalian, and primate models remain separate, and the signed calibrated LLR is
not replaced by the absolute score. COMAVI does not convert these fields into a
clinical classification or combine them automatically with ISDS-v1.

Official resources:

- https://huggingface.co/datasets/songlab/gpn-star-scores
- https://huggingface.co/datasets/songlab/gpn-star-scores/blob/cdaa131f2a105fae804ffdba9c67a7f128e69f70/manifest/release.json
- https://gpn.readthedocs.io/en/latest/models/gpn-star/
- https://docs.pola.rs/user-guide/io/hugging-face/
