# PR-07 review record: bounded protein-only FoldX execution

## Intended changes

- Add `comavi foldx run-protein` for one reviewed missense substitution in one
  verified analysis view.
- Require the exact executable SHA-256 recorded by `comavi foldx inspect`.
- Require an unblocked prepared-view bundle and a PASS residue-identity gate.
- Resolve the mutation from reference identity to the exported FoldX chain and
  residue address; users do not type FoldX residue addresses directly.
- Execute every FoldX command in an isolated working directory without a shell.
- Bound execution time and captured output size for every subprocess.
- Run `RepairPDB` first and fail closed when the repaired PDB is absent.
- Capture and hash a FoldX 5 automatically generated `rotabase.txt`, or verify
  an explicitly inspected external rotabase.
- Run `BuildModel` with an exact, reviewed replicate count.
- Optionally run `Stability` on repaired wild type and every mutant replicate as
  an independent energy-difference cross-check.
- Run protein-only `AnalyseComplex` only for explicit pairwise partner groups.
- Parse named FoldX table columns and retain a narrowly documented legacy
  fallback for headerless FoldX 5 tables.
- Emit long-form structural results, per-replicate observations, command
  records, selected FoldX outputs, derived PDBs, issues, and cryptographic
  provenance in one atomic bundle.
- Support safe resume only for an integrity-checked, identical successful run.
- Preserve structured failure bundles instead of returning empty or zero-valued
  results.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No changes to the frozen benchmark, its outputs, or ISDS-v1.
- No DNA or RNA FoldX command is executed.
- No `DNAContact` or `complexWithDNA` result is produced.
- No insertion-code mutation is supported in this tranche.
- No partner group containing more than two protein components is inferred or
  collapsed into a pairwise calculation.
- A successful command run does not set the runtime's scientific-validation
  flag. Real FoldX smoke testing and scientific validation remain separate
  gates.
- No claim is made that 6LTJ or a BAF variant has passed real FoldX execution.

## Scientific execution gates

A numerical result can be marked successful only when all of the following are
true:

1. The runtime-inspection and prepared-view bundles pass hash verification.
2. The supplied binary hash equals the inspected binary hash.
3. The requested reference residue has a PASS view-preparation gate.
4. The requested structural axis is declared by the view.
5. Every requested protein partner group is explicit, pairwise, and protein-only.
6. `RepairPDB` returns success and the required repaired PDB exists.
7. The selected rotabase strategy is observed and cryptographically recorded.
8. `BuildModel` returns exactly the requested number of parseable replicate rows.
9. Every requested Stability or AnalyseComplex output is unique and parseable.
10. The final output bundle agrees with its canonical run record and hash registry.

A failed gate produces a structured non-success result and an audit bundle. The
original unrepaired PDB is never substituted for a failed RepairPDB output.

## Current command

```bash
comavi foldx run-protein \
  --view work/prepared_view \
  --runtime work/foldx_runtime \
  --binary /path/to/foldx \
  --spec protein_run.json \
  --out work/foldx_run
```

For a runtime inspected with an external rotabase, add:

```bash
  --rotabase /path/to/rotabase.txt
```

## Validation implemented in this pull request

The deterministic scoring mock exercises real subprocess boundaries and FoldX
5-style output names. Tests cover:

- successful monomer/folding execution;
- explicit pairwise binding execution;
- uniform physical-condition arguments across every energy command;
- exact replicate accounting and dispersion;
- strict RepairPDB failure without fallback;
- missing FoldX 5 auto-generated rotabase;
- verified external rotabase and required matching input;
- malformed or incomplete BuildModel tables;
- command timeout handling;
- binary-hash mismatch before execution;
- integrity-checked resume and force replacement;
- payload tampering and manifest-only tampering;
- deterministic scientific fingerprints and result tables across repeated runs;
- CLI success and expected nonzero failure semantics.

## Required next validation

Before the adapter is used for scientific results, run it against the exact
FoldX 5.1 binary on the macOS host and compare its raw outputs with an existing
successful v7 smoke run. That comparison must confirm real output filenames,
headers, table columns, mutant PDB naming, rotabase behavior, and repeated-run
stability. Only then should a runtime attestation set
`scoring_smoke_tested=true` for subsequent scientific runs.
