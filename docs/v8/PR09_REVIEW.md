# PR-09 review record: real FoldX parity adjudication and protein-DNA geometry

## Scope

PR-09 performs two bounded changes:

1. adjudicates the only warning in the uploaded real FoldX 5.1 parity run; and
2. adds independent, non-energetic protein-DNA contact geometry.

It does not modify v7, ISDS-v1, the benchmark, or any published value. It does
not execute FoldX `DNAContact` or `complexWithDNA`.

## Uploaded real-runtime evidence

The submitted macOS parity bundle contained one distinct FoldX executable:

```text
reported version: FoldX 5.1
SHA-256: f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50
binary format: Mach-O 64-bit x86_64
repeats: 2 per view
successful runs: 4 of 4
```

Every pinned metric was perfectly repeatable and reproduced the historical
value:

| Metric | Expected | Fresh mean | Maximum repeat difference |
|---|---:|---:|---:|
| Monomer ΔΔG | 13.1689 | 13.1689 | 0 |
| Complex-fold ΔΔG | 18.2999 | 18.2999 | 0 |
| ZIC3-MDFI binding ΔΔG | 0.0893 | 0.08929999999999794 | 0 |

There were no execution or numerical errors. The sole warning arose because
`foldx --version` emitted `FoldX 5.1` and exited 255. PR-09 records that
observable convention as informational when the version is unambiguous. Other
nonzero probes remain warnings.

The uploaded PR-08 bundle itself remains immutable and correctly records its
old `review_required` decision. A new PR-09 run is required to produce a
machine-readable `pass` under the corrected rule.

## Protein-DNA geometry implementation

The new command is:

```bash
comavi dna contacts --view prepared_view --out dna_geometry
```

It requires an explicit target protein, explicit DNA components, a verified
prepared view, and the `contact_geometry` axis. It reports raw contact pairs,
per-residue summaries, per-nucleotide summaries, required-residue distances,
and structured issues.

The implementation uses a spatial grid for bounded neighbor search. Tests
compare grid results with brute-force calculation to prevent missed contacts.

The result bundle is deterministic, atomic, and hash verified. Its loader also
checks semantic relationships among all raw pairs and summaries, so a malicious
or accidental edit cannot be hidden merely by recomputing file hashes.

## Review gates

PR-09 must pass all of the following before merge:

- the complete v8 test suite;
- branch-aware coverage collection;
- source compilation and Python 3.11 grammar validation;
- wheel build and isolated installation;
- command-line smoke tests for the geometry bundle;
- incremental patch application to the exact PR-08 tree;
- byte-for-byte comparison with the reviewed working tree; and
- confirmation that no protected v7 path is changed.

## Remaining limitations

- The PR-09 attestation rule still needs one fresh macOS rerun to emit a
  machine-readable protein runtime `pass`.
- No real BAF or 6LTJ geometry bundle has yet been generated.
- The default geometry cutoffs are explicit operational choices, not calibrated
  thresholds.
- Geometry uses wild-type prepared coordinates only.
- FoldX `DNAContact` and `complexWithDNA` remain unimplemented and
  unvalidated.
- `DNA-axis-beta1` remains a future validation specification and is not part of
  ISDS-v1.

## Planned next tranche

1. Run the corrected protein-runtime attestation on the exact FoldX binary.
2. Run a real 6LTJ mmCIF inspection and biological-assembly preflight.
3. Review the BAF component and reference mappings.
4. Generate the first explicit ATPase-nucleosome geometry view.
5. Implement a bounded `DNAContact` adapter and compare it with the independent
   geometry records.
6. Only then test `complexWithDNA` on controlled fixtures.
