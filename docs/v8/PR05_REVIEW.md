# PR-05 review record: FoldX runtime provenance and compatibility

## Intended changes

- Add `comavi foldx inspect` without introducing any scoring command.
- Hash the exact executable and any explicitly supplied rotabase file without
  copying either asset.
- Detect the FoldX version and required command surface through bounded probes.
- Detect advertised `DNAContact` and `--complexWithDNA` support separately from
  numerical validation.
- Represent either a verified external rotabase or the documented FoldX 5
  automatic-generation strategy.
- Separate metadata prerequisites from base and DNA scoring smoke tests.
- Sanitize absolute local paths from all generated artifacts.
- Write an atomic, cryptographically hashed runtime-inspection bundle.
- Add a metadata-only FoldX mock for CI.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No FoldX `RepairPDB`, `BuildModel`, `Stability`, or `AnalyseComplex` run.
- No generated rotabase is yet captured or promoted for scientific execution.
- No structure conversion or analysis-view export.
- No protein-DNA energy or contact result.
- No change to ISDS-v1, benchmark outputs, or CHD results.
- No FoldX executable or rotabase redistribution.

## Scientific review checklist

- [x] Executable identity is content-addressed, not inferred from its folder.
- [x] The active COMAVI source tree and external FoldX location remain separate
      provenance concepts.
- [x] FoldX 5.1 is the initial tested compatibility target.
- [x] Missing required commands are errors.
- [x] FoldX 5 automatic rotabase generation is represented separately from a
      verified external file.
- [x] An unresolved parameter-data strategy blocks runtime prerequisites.
- [x] Metadata prerequisites do not imply scoring execution readiness.
- [x] Multiple external rotabase candidates fail closed.
- [x] Help/version probes are bounded by timeout and output limits.
- [x] Absolute local paths are removed from outputs.
- [x] DNA command discovery is not described as scientific validation.
- [x] Safe overwrite refuses altered or unrelated directories.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v

chmod +x tests/v8/fixtures/mock_foldx.py
comavi foldx inspect \
  --binary tests/v8/fixtures/mock_foldx.py \
  --rotabase tests/v8/fixtures/mock_rotabase.txt \
  --out /tmp/comavi-foldx-runtime \
  --json

python scripts/verify_frozen_v7_boundary.py
```
