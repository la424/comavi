# PR-09 real FoldX runtime adjudication

The uploaded real-runtime package was captured on an arm64 macOS host using one
distinct FoldX 5.1 executable:

```text
binary name: foldx_20270131
SHA-256: f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50
format: Mach-O 64-bit executable x86_64
```

Four fresh protein-only executions completed. Two repeats were run for the
monomer view and two for the ZIC3-MDFI view. Every metric had zero repeat spread
and reproduced its historical fixture value.

| Metric | Historical | Fresh mean | Repeat spread |
|---|---:|---:|---:|
| Monomer ΔΔG | 13.1689 | 13.1689 | 0 |
| Complex-fold ΔΔG | 18.2999 | 18.2999 | 0 |
| ZIC3-MDFI binding ΔΔG | 0.0893 | 0.08929999999999794 | 0 |

The original PR-08 attestation reported `review_required` because its runtime
inspection treated any nonzero metadata-probe exit as a warning. This FoldX
build prints the valid string `FoldX 5.1` for `--version` and then exits 255.
The scoring commands themselves succeeded and passed the real-output contract.

PR-09 records that version-probe behavior as informational when the version is
unambiguous. A fresh PR-09 run is still required to emit a machine-readable
`pass` bundle under the corrected rule.

This adjudication establishes execution parity for the exact binary and pinned
protein fixture. It does not establish general FoldX energetic validity,
clinical validity, scientific validation, or DNA-aware execution.
