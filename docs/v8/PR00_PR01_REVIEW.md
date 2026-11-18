# PR-00 / PR-01 review record

## Intended changes

- Add an installable, standard-library-only v8 alpha package.
- Add frozen-boundary CI without changing existing v7 verification.
- Add domain records and validation invariants.
- Add v8-only unit tests and architecture decision records.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No changes to benchmark inputs or canonical outputs.
- No FoldX invocation.
- No cryo-EM parsing yet.
- No DNA energy calculation yet.
- No GPN-Star or AlphaGenome network call yet.
- No change to ISDS-v1.

## Scientific review checklist

- [ ] Exact genomic alleles remain separate from protein-only submissions.
- [ ] Transcript and protein accession versions are retained.
- [ ] Repeated component copies receive distinct identifiers.
- [ ] Missing partner definitions cannot trigger all-versus-all calculations.
- [ ] Successful results require a finite value and units.
- [ ] Failed or unavailable results require a reason and cannot carry a value.
- [ ] Experimental resolution is not represented as pLDDT.
- [ ] Protein-DNA analysis remains a separate beta specification.
- [ ] Provenance excludes unnecessary absolute local paths.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
python -m compileall -q src/comavi
comavi --version
comavi schema-info
python scripts/verify_frozen_v7_boundary.py
```

The final boundary command requires a full checkout with the release tag
available. The unit test for the guard uses a synthetic Git repository and does
not require the COMAVI history.
