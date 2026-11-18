# BAF-complex CHD study workspace

This directory contains study-specific inputs and reproducibility records for
the BAF-complex congenital-heart-defect analysis. It is separate from both the
frozen v7 benchmark and the reusable COMAVI v8 core.

## Pinned experimental pilot

The current pilot uses PDB 6LTJ biological assembly 1. Exact source hashes and
golden expectations are recorded in `structures/6LTJ.lock.json`.

Prepare the study bundle with:

```bash
PYTHONPATH=src python studies/baf_chd/prepare_6ltj.py \
  /path/to/6LTJ.cif.gz \
  --out work/baf_6ltj \
  --json
```

The command is atomic and fails when the source hash, structure inventory,
reference mapping, view PDB hash, required-residue gate, or DNA-geometry golden
changes.

## Pilot variants

`variants/6ltj_pilot.csv` contains the eight missense variants that have exact
reference identity and complete coordinates in the pinned experimental views.
It intentionally excludes the ACTB frameshift and every variant that needs a
different structure, a predicted model, or nomenclature resolution.


## Eight-variant protein pilot

After preparing the pinned study and inspecting an authorized FoldX 5.1
executable, run:

```bash
PYTHONPATH=src python studies/baf_chd/run_6ltj_protein_pilot.py \
  --study work/baf_6ltj \
  --runtime work/foldx_runtime \
  --binary "$FOLDX_BINARY" \
  --number-of-runs 5 \
  --out results/baf_6ltj_pilot \
  --json
```

Five ARP-module variants run through protein folding and explicit pairwise
protein-interface calculations. Three ATPase-region variants retain validated
wild-type DNA geometry only. The output includes a human-readable HTML report,
long-form structural results, nested verified FoldX bundles, and a complete
hash manifest.

The end-to-end integration test uses the real pinned 6LTJ archive and a
deterministic subprocess simulator. A separate external runner executes the
same workflow with the attested FoldX 5.1 binary before scientific results are
accepted.

## Scientific boundaries

- The extracted reference sequences are archive-declared UniProt segments, not
  live transcript resolution.
- FoldX protein calculations are not launched by the 6LTJ preparation script.
- DNA geometry is non-energetic and uses wild-type coordinates.
- FoldX `DNAContact` is validated as qualitative residue-set membership.
- FoldX protein-DNA `AnalyseComplex` has a verified wild-type output contract,
  but mutant energetics and `DNA-axis-beta1` remain unvalidated.
- GPN-Star and AlphaGenome require source-verified genomic alleles.

## Pinned FoldX protein-DNA wild-type verification

```bash
PYTHONPATH=src python studies/baf_chd/verify_6ltj_complexwithdna.py \
  /path/to/comavi_6ltj_complexwithdna_capture.zip \
  --study work/baf_6ltj \
  --out work/baf_6ltj_complexwithdna \
  --json
```

This verifies the real FoldX output contract and coordinate sensitivity only.
It does not run or interpret mutant DNA-binding calculations.
