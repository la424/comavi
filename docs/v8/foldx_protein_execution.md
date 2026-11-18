# Protein-only FoldX execution in COMAVI v8

PR-07 introduced the bounded execution adapter for protein missense variants.
PR-08 strengthens its real-output contract and adds fresh runtime attestation.
PR-09 adjudicates the observed FoldX 5.1 `--version` exit convention after a
successful real-runtime parity run. The adapter is downstream of structure
inspection, reference mapping, biological-assembly realization, analysis-view
preparation, and FoldX runtime inspection.

## Required inputs

1. A verified directory from `comavi structure prepare-view`.
2. A verified directory from `comavi foldx inspect`.
3. The exact inspected FoldX executable.
4. A reviewed JSON run specification.
5. The inspected external rotabase when the runtime uses that strategy.

The adapter refuses a blocked view, an unconfirmed reference residue, an
executable with a different hash, an unresolved rotabase strategy, or a
requested axis absent from the view.

## Run specification

```json
{
  "name": "ACTB_E117D_cBAF",
  "variant_id": "variant_ACTB_E117D",
  "system_id": "cbaf_arp_module",
  "requirement_id": "reqres_...",
  "alternate_amino_acid": "D",
  "folding_axis": "complex_folding",
  "partner_group_ids": ["pg_..."],
  "number_of_runs": 5,
  "run_stability_crosscheck": true,
  "temperature_kelvin": 298.0,
  "ph": 7.0,
  "ionic_strength": 0.05,
  "move_neighbours": true
}
```

`folding_axis` may be `monomer_stability`, `complex_folding`, or `null`.
Protein-protein binding is requested only through explicit
`partner_group_ids`. The current adapter accepts pairwise protein groups; larger groups are
rejected pending a separately tested grouping contract.

The `requirement_id` comes from the prepared view. COMAVI resolves it to the
reviewed reference residue and exported FoldX chain/residue address. The user
must not reconstruct a FoldX mutation string manually.

## Command

```bash
comavi foldx run-protein \
  --view work/prepared_view \
  --runtime work/foldx_runtime \
  --binary "$FOLDX_BINARY" \
  --spec protein_run.json \
  --out work/foldx_run
```

Important operational options:

- `--timeout`: per-command timeout in seconds.
- `--output-limit`: maximum captured bytes per stdout or stderr stream.
- `--resume`: reuse an identical, verified successful bundle without executing.
- `--force`: replace only a recognized, untampered COMAVI execution bundle.
- `--allow-failure`: return CLI success after writing an expected failure bundle.
- `--json`: print the run summary as JSON.

`--resume` does not resume a partial command sequence. Runs are isolated and
atomic: an interrupted or failed attempt is safely rerun, while a completed
verified success can be reused.

## Command sequence

1. Copy the prepared PDB into an isolated RepairPDB directory.
2. Install the verified external rotabase, or observe and hash the FoldX 5
   auto-generated rotabase after RepairPDB.
3. Require `input_view_Repair.pdb`; never fall back to input coordinates.
4. Create a one-line FoldX mutation file from the reviewed mapping.
5. Run BuildModel for the exact requested number of replicates.
6. Parse the difference table and identify every mutant PDB.
7. Optionally run Stability for repaired wild type and every mutant replicate.
8. Run AnalyseComplex for repaired wild type and every mutant replicate for
   each explicitly requested pairwise partner group.
9. Derive per-replicate differences, mean values, sample standard deviations,
   and long-form structural-axis results.
10. Write the complete audit bundle atomically.

Every energy command receives the same temperature, pH, ionic strength, water,
and move-neighbour settings.

## Output bundle

The output contains, at minimum:

```text
foldx_protein_run_manifest.json
foldx_protein_execution.json
run_summary.json
run_specification.json
resolved_mutation.json
command_records.{jsonl,csv}
energy_observations.{jsonl,csv}
structural_results.{jsonl,csv}
execution_issues.{jsonl,csv}
artifacts.{jsonl,csv}
repaired_wildtype.pdb
mutant_001.pdb ...
selected FoldX .fxout files
sanitized stdout/stderr files
```

The executable and rotabase are identified by SHA-256 but are not copied into
the output bundle. Absolute executable and temporary working-directory paths
are not retained.

## Result interpretation

A BuildModel result is emitted under the requested folding axis. Stability is a
separate cross-check metric rather than a replacement for BuildModel. Each
AnalyseComplex result is tied to one explicit `partner_group_id`.

A successful mock or runtime command establishes execution behavior only. It
does not by itself validate FoldX numerically, validate a structural mechanism,
or modify ISDS-v1. The execution record therefore keeps separate fields for:

```text
successful_execution_observed
runtime_scoring_smoke_tested_before_run
runtime_execution_ready_before_run
scientifically_validated
```

## Current limitations

- Protein missense substitutions only.
- Positive legacy-PDB residue numbers without insertion codes.
- Pairwise protein-protein groups only.
- No DNA/RNA energy commands.
- No automatic promotion of a runtime to scientifically validated status.
- The real FoldX 5.1 macOS fixture reproduced all pinned protein metrics with
  zero repeat spread. A PR-09 rerun remains required to emit the corrected
  machine-readable `pass` attestation under the updated metadata-probe rule.

## Real-output verification and runtime attestation

PR-08 requires BuildModel `Dif`, `Raw`, and `PdbList` evidence to agree and
requires AnalyseComplex group fields to match the requested pair. Captured v7
outputs can be checked with:

```bash
comavi foldx verify-historical captured_smoke.zip \
  --out historical_verification
```

Fresh execution, repeatability, and historical parity are tested separately:

```bash
comavi foldx attest-protein-runtime \
  --fixture zic3_foldx_parity_fixture \
  --binary "$FOLDX_BINARY" \
  --repeats 2 \
  --out runtime_attestation
```

A passing runtime attestation is an execution-compatibility result for one exact
binary and fixture. It is not a scientific or clinical validation result.


## PR-09 real-runtime result

The uploaded macOS run tested the exact executable with SHA-256
`f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50`.
Four fresh executions completed, two for each pinned view. Monomer, complex-fold,
and protein-protein binding values were identical across repeats and matched the
historical fixture. The only prior warning was caused by a valid `FoldX 5.1`
version string being followed by exit status 255. ADR 0011 records why this is
metadata information rather than evidence of a scoring incompatibility.

This result establishes protein execution parity for that exact binary and
fixture. `scientifically_validated` remains false, and no FoldX DNA command has
been attested.
