# FoldX runtime-validation fixtures

## ZIC3 C297F protein-runtime parity fixture

`zic3_c297f_runtime_parity/` is a narrow execution-compatibility fixture built
from the captured v7 ZIC3–MDFI C297F smoke input. It contains one monomer view,
one explicit ZIC3–MDFI pairwise view, reviewed mutation mappings, and pinned
historical output values.

The fixture exists to answer four operational questions for one exact FoldX
binary:

1. Can the v8 adapter complete the standard protein-only command sequence?
2. Are repeated fresh results stable within the declared tolerance?
3. Do the fresh results reproduce the recovered historical values?
4. Are all runtime and execution artifacts internally hash-verifiable?

Run it with:

```bash
comavi foldx attest-protein-runtime \
  --fixture validation/foldx/zic3_c297f_runtime_parity \
  --binary /path/to/foldx \
  --repeats 2 \
  --out work/foldx_runtime_attestation
```

This is a runtime-parity fixture, not a general structure-preparation example
and not an independent energetic validation dataset. A passing result leaves
`scientifically_validated=false` and does not validate DNA-aware execution.
