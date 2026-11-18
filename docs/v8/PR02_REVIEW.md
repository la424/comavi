# PR-02 review record: variant input normalization

## Intended changes

- Add a conservative input-format detector.
- Add legacy protein CSV compatibility without genomic reconstruction.
- Add exact genomic CSV ingestion.
- Add streaming VCF and VCF.GZ ingestion with multiallelic decomposition.
- Add linked genomic, transcript, and protein identity output.
- Add source-line provenance and structured issues.
- Add atomic, hashed normalization output bundles.
- Add `comavi normalize`.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No FoldX invocation or command modification.
- No structural-system fan-out.
- No reference-backed left alignment.
- No transcript consequence prediction.
- No GPN-Star, AlphaGenome, AlphaMissense, ClinVar, or Franklin query.
- No change to ISDS-v1 or published benchmark outputs.

## Scientific review checklist

- [x] Protein-only inputs remain protein-only.
- [x] Exact genomic inputs require an explicit build.
- [x] Build conflicts fail closed.
- [x] Multiallelic VCF records preserve source allele index.
- [x] VCF sample/genotype values are not retained.
- [x] Unsupported symbolic alleles produce structured errors.
- [x] Partial consequences do not become apparently complete identities.
- [x] Duplicate identities retain all source links.
- [x] Manifest discloses lack of reference-backed left alignment.
- [x] Input errors remain visible when `--allow-partial` is used.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
python -m compileall -q src/comavi
comavi --version
comavi schema-info
comavi normalize tests/v8/fixtures/legacy_variants.csv \
  --out /tmp/comavi-normalized-smoke
python scripts/verify_frozen_v7_boundary.py
```

The final boundary command requires a full checkout containing the release tag.
