# GPN-Star remote-backend validation

## Problem addressed

A remote Parquet lookup can fail in a way that resembles true allele absence.
For evolutionary annotation, silently converting that failure into
`not_available` is scientifically unsafe.

The first external COMAVI v8 run demonstrated this failure mode with the
published GPN-Star mammalian example allele:

```text
GRCh38 chr21:5010065 T>A
llr_calibrated = -1.774
abs_llr_calibrated = 1.774
```

The broad original dependency range installed Polars 2.1.0, and the remote
query returned no row. COMAVI now treats that result as an unvalidated backend,
not as evidence that the allele is absent.

## Compatibility policy

The production remote backend requires all of the following:

1. An immutable GPN-Star Parquet revision.
2. A Polars version in the explicitly tested range `>=1.42.1,<2`.
3. A successful query of the immutable sentinel row.
4. Exact chromosome, position, reference, and alternate identity.
5. Finite signed and independently calibrated absolute LLR values.

Only after those checks can an empty user-allele result become
`not_available`. Any earlier failure becomes `provider_error`.

## Provenance

Every annotation bundle records:

- Dataset name.
- Public release revision.
- Immutable Parquet revision.
- Polars version.
- Backend type.
- Backend validation status.
- Requested score sets.
- Exact join keys.

## Local and air-gapped modes

Local CSV and Parquet mirrors remain supported. Local sources are not described
as remote-sentinel-tested; their file identity and exact row validation remain
part of the annotation bundle. This distinction prevents a local mirror from
being represented as the canonical remote release without evidence.

## Scientific interpretation

GPN-Star is an evolutionary-constraint evidence source. The vertebrate,
mammalian, and primate models remain separate, and the signed calibrated LLR is
not replaced by the absolute score. COMAVI does not convert these fields into a
clinical classification or combine them automatically with ISDS-v1.

Official resources:

- https://huggingface.co/datasets/songlab/gpn-star-scores
- https://gpn.readthedocs.io/en/latest/models/gpn-star/
