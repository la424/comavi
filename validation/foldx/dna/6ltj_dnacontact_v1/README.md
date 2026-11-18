# Real 6LTJ FoldX DNAContact validation record

This directory pins the expected scientific and provenance result for the
external FoldX 5.1 `DNAContact` capture on the 6LTJ
`cbaf_atpase_nucleosome_smarca4` analysis view.

The capture ZIP itself is not committed because it contains duplicated large
coordinate files. Its exact SHA-256 is recorded in `expected_result.json`. The
raw FoldX output contracts are retained as narrowed byte-preserved fixtures in:

```text
tests/v8/fixtures/real_foldx51_dnacontact/
```

Reproduce the verification with:

```bash
comavi dna verify-foldx-contact-capture \
  /path/to/comavi_6ltj_dnacontact_capture_20261103_102357.zip \
  --view work/baf_6ltj/views/cbaf_atpase_nucleosome_smarca4 \
  --geometry work/baf_6ltj/dna_geometry \
  --out work/baf_6ltj/dnacontact_verification \
  --allow-review
```

The expected status is `review_required` because target SMARCA4 residue
membership changes materially after `RepairPDB`. The output is residue-set
membership only; no pairwise contacts or DNA binding energy are inferred.
