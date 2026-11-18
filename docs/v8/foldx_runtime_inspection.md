# FoldX runtime inspection

`comavi foldx inspect` identifies a locally supplied FoldX installation before
COMAVI permits any scoring command.

## Command

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --rotabase /path/to/rotabase.txt \
  --out foldx_runtime \
  --json
```

`--binary` may be omitted when `FOLDX_BINARY` is set. `--rotabase` may be
omitted when `FOLDX_ROTABASE` is set or exactly one `rotabase.txt` is found
beside the executable or in the current working directory.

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
- `execution_ready`: base commands are present, no compatibility error exists,
  and a rotabase file is pinned.
- `dna_execution_ready`: execution readiness plus the advertised DNA surface.

These are software-readiness statements, not evidence that a particular
structure or variant is scientifically evaluable.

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
