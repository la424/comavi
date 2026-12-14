# ADR 0021 DNA-axis analysis inputs

Two inputs of the pre-registered DNA-axis (dna-axis-beta1) analysis that were
previously only in the original run folder:

| File | SHA-256 |
| --- | --- |
| `dna_axis_variant_specs.csv` | `40396113e9b41321090d69a50bf84572984aeba7bb73fad6a9c3e53b827b694e` |
| `grantham_mavis_v7.json` | `f71e76c44c2008f5cb62cb2ea3372df9438f0aff9f4e47e3857969395c8f132d` |

Both hashes match `PAYLOAD_SHA256SUMS.txt` from the original run. The frozen set
(`../dna_validation_set_v2.csv`) is unchanged.

Run the locked analysis (its own SHA-256 stays `01cb76f6…`, as recorded in
`analysis_plans/DNA_axis_beta1_LOCK.json`) with:

```bash
python validation/dna_axis_beta1/run_locked_analysis.py --verify-only
python validation/dna_axis_beta1/run_locked_analysis.py \
    --results <unzipped FoldX results dir> --out <report dir> [--inputs-dir <dir>]
```
