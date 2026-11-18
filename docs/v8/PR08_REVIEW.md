# PR-08 review record: real FoldX output contracts and runtime attestation

## Intended changes

- Verify the captured v7 ZIC3–MDFI C297F smoke context from its raw FoldX
  outputs rather than trusting its summary table.
- Preserve the distinction between numerical output coherence and exact
  historical executable provenance.
- Require BuildModel evidence to agree across the FoldX `Dif`, `Raw`, and
  `PdbList` output surfaces.
- Require AnalyseComplex output to name the exact chain pair requested by the
  reviewed COMAVI analysis view.
- Treat FoldX 5 automatic rotabase handling accurately when no standalone
  `rotabase.txt` remains after execution.
- Add `comavi foldx verify-historical` for integrity and numerical verification
  of captured v7 smoke contexts.
- Add `comavi foldx attest-protein-runtime` for fresh, repeated execution of a
  pinned v8 protein fixture against one exact FoldX binary.
- Produce atomic, hashed attestation bundles with separate gates for fresh
  execution, repeatability, historical parity, and scientific validation.
- Preserve the frozen v7 benchmark and ISDS-v1 without modification.

## Evidence recovered from the historical smoke context

The captured ZIC3–MDFI C297F files independently reproduce:

| Metric | Recomputed value (kcal/mol) | Captured summary | Difference |
|---|---:|---:|---:|
| Monomer BuildModel ΔΔG | 13.1689 | 13.1689 | 0 |
| Complex-fold BuildModel ΔΔG | 18.2999 | 18.2999 | 0 |
| ZIC3–MDFI binding ΔΔG | 0.0893 | 0.0893 | approximately 2 × 10⁻¹⁵ |

The historical context remains `review_required`, not `pass`, because its
`run.log` names a different executable path from the executable described in
its metadata package. The raw FoldX files are internally coherent, but the
exact SHA-256 of the binary that generated them is not established.

The legacy capture also contained two collector limitations:

1. `SHA256SUMS.txt` included a non-verifiable checksum entry for itself.
2. `README.txt` was written after the checksum registry and was therefore
   unregistered.

These are reported as provenance warnings rather than numerical failures.

## Strengthened real-output contract

BuildModel parsing now requires all of the following:

1. One `Dif_*_BM.fxout` row per requested replicate.
2. A matching mutant and wild-type pair in `Raw_*_BM.fxout`.
3. A matching mutant structure label in `PdbList_*_BM.fxout`.
4. Agreement between each `Dif` value and `Raw(mutant) - Raw(wild type)` within
   the documented parser tolerance.
5. Exact replicate accounting and unique labels.

AnalyseComplex parsing now requires the output `Group1` and `Group2` fields to
match the exact chain pair declared by the reviewed partner group. A valid
energy for the wrong chain pair is rejected.

## Fresh runtime attestation

The new command is:

```bash
comavi foldx attest-protein-runtime \
  --fixture zic3_foldx_parity_fixture \
  --binary /path/to/foldx \
  --repeats 2 \
  --expected-tolerance 0.001 \
  --repeat-tolerance 0.001 \
  --out foldx_runtime_attestation
```

The attestation:

1. Inspects and hashes the exact binary.
2. Runs every pinned view at least twice through the normal v8 protein adapter.
3. Verifies every nested runtime and execution bundle.
4. Extracts only successful, uniquely identified structural-axis results.
5. Measures repeat-to-repeat spread.
6. Compares the fresh mean with the pinned historical values.
7. Writes one atomic, recursively hashed report bundle.

The states have deliberately narrow meanings:

- `pass`: all fresh runs succeed, all requested metrics are repeatable, and all
  pinned historical values are reproduced within tolerance.
- `review_required`: fresh runs are repeatable, but compatibility or historical
  parity warnings remain.
- `fail`: execution, integrity, result extraction, or repeatability fails.

Even a passing attestation records:

```text
scientifically_validated = false
```

It establishes an execution contract for one exact binary and fixture. It does
not independently validate FoldX energetics, establish clinical validity,
validate DNA scoring, or modify ISDS-v1.

## Explicit non-changes

- No file under `scripts/comavi_v7/` is changed.
- No benchmark result or published value is regenerated.
- No historical binary identity is inferred from a different executable path.
- No DNA or RNA FoldX command is executed.
- No BAF/nucleosome structure is scored.
- No runtime is declared scientifically validated.

## Validation implemented in this pull request

Tests cover:

- real FoldX 5.1 BuildModel output files captured from the v7 smoke;
- real AnalyseComplex output files and exact group validation;
- disagreement among `Dif`, `Raw`, and `PdbList` surfaces;
- malformed historical CSVs producing structured failure reports;
- historical checksum tampering and unsafe ZIP members;
- successful repeated runtime attestation using the deterministic scoring mock;
- historical-value mismatch yielding `review_required`;
- fresh execution failure yielding an auditable `fail` bundle;
- tamper detection before forced replacement;
- deterministic attestation identity for identical scientific evidence;
- command-line review gates.

## Required next validation

Run the pinned ZIC3 parity fixture twice on the macOS host with the exact FoldX
5.1 binary. Upload the resulting attestation package for independent review.
Only a verified `pass` should permit the standard protein runtime to be marked
execution-attested for subsequent development.

After that gate, development may proceed to independent protein–DNA contact
geometry, followed by `DNAContact`, controlled `complexWithDNA` comparisons,
and a separate `DNA-axis-beta1` validation record.
