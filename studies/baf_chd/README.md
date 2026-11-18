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

## Scientific boundaries

- The extracted reference sequences are archive-declared UniProt segments, not
  live transcript resolution.
- FoldX protein calculations are not launched by the 6LTJ preparation script.
- DNA geometry is non-energetic and uses wild-type coordinates.
- FoldX `DNAContact` is validated as qualitative residue-set membership; `complexWithDNA` remains a separate unvalidated energetic step.
- GPN-Star and AlphaGenome require source-verified genomic alleles.
