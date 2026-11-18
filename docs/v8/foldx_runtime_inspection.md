# FoldX runtime inspection

`comavi foldx inspect` identifies a locally supplied FoldX installation before
COMAVI permits any scoring command.

## Command

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --out foldx_runtime \
  --json
```

`--binary` may be omitted when `FOLDX_BINARY` is set.

An external rotabase may be supplied with `--rotabase`. If it is omitted,
COMAVI checks `FOLDX_ROTABASE`, the executable directory, and the current
working directory. More than one external candidate is an error because the
parameter-data identity would be ambiguous.

For FoldX 5, the official manual states that `rotabase.txt` is automatically
created. COMAVI therefore records `foldx5_auto_generated` when no external file
is found. This permits a controlled scoring smoke test, but it does not make the
runtime execution-ready. The later smoke-test stage must hash the generated
file before scientific use.

Official source:

- https://foldxsuite.crg.eu/documentation

Absolute paths, executables, and rotabase contents are not copied into the
output bundle.

## Metadata probes

The inspector invokes only metadata help/version commands in an isolated
temporary directory:

```text
--help
--version
--help --command=RepairPDB
--help --command=BuildModel
--help --command=Stability
--help --command=AnalyseComplex
--help --command=DNAContact
```

Every invocation has a timeout and per-stream output limit. Nonzero exits,
timeouts, and truncation remain visible as structured issues.

## Readiness concepts

- `base_commands_ready`: the binary advertises `RepairPDB`, `BuildModel`,
  `Stability`, and `AnalyseComplex`.
- `dna_capable`: the binary advertises `DNAContact` and `--complexWithDNA`.
- `rotabase_strategy`: one of `external_verified`,
  `foldx5_auto_generated`, or `unresolved`.
- `runtime_prerequisites_ready`: the metadata contract permits a controlled
  scoring smoke test.
- `scoring_smoke_tested`: a later base-scoring smoke test succeeded.
- `execution_ready`: metadata prerequisites and the base smoke test both pass.
- `dna_scoring_smoke_tested`: a dedicated DNA command smoke test succeeded.
- `dna_execution_ready`: base execution readiness, advertised DNA support, and
  the DNA smoke test all pass.

These are software-readiness statements, not evidence that a particular
structure or variant is scientifically evaluable. `scientifically_validated`
remains false until a separate validation record exists.

## Output bundle

```text
foldx_runtime.json
foldx_runtime_summary.json
foldx_capabilities.json
foldx_issues.csv
foldx_issues.jsonl
probe_*.stdout.txt
probe_*.stderr.txt
foldx_runtime_manifest.json
```

The manifest hashes every output and states that neither licensed asset was
copied. Safe overwrite refuses manually altered, symlinked, or unrelated
folders.

## Initial compatibility target

The first tested version is FoldX 5.1. Another detected version is retained and
marked for review rather than silently treated as identical. The future scoring
layer will pass explicit runtime paths and settings rather than relying on an
ambient working directory.
