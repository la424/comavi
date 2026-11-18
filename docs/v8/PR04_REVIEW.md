# PR-04 review record: explicit reference and residue mapping

## Intended changes

- Verify and reload PR-03 structure-inspection bundles from their cryptographic
  manifests.
- Accept a protein FASTA plus an explicit component-reference assignment CSV.
- Preserve version-aware protein accessions and physical component identities.
- Prefer unique exact sequence placement; otherwise use a deterministic
  sequence alignment.
- Detect equally scoring alternative placements instead of applying an
  arbitrary tie-breaker.
- Emit component-level identity, coverage, mismatch, and ambiguity metrics.
- Emit one mapping record per observed protein residue.
- Require agreement among polymer, observed, and reference amino acids before
  marking a residue mapping `exact`.
- Add atomic, hashed reference-mapping bundles.
- Add `comavi structure map`.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No external sequence retrieval or automatic isoform selection.
- No biological-assembly coordinate transformation.
- No FoldX-compatible PDB export.
- No FoldX execution.
- No DNA-contact or DNA-energy calculation.
- No change to ISDS-v1 or published benchmark outputs.

## Scientific review checklist

- [x] The user explicitly assigns a physical component to a reference record.
- [x] A gene symbol alone is insufficient to choose an isoform.
- [x] The source inspection bundle is hash-verified before mapping.
- [x] Custom FASTA record labels are allowed because the accession is explicit
      in the assignment table.
- [x] UniProt-style FASTA accessions are cross-checked when present.
- [x] Repeated components can use the same reference without collapsing copies.
- [x] Multiple exact or equal-score placements block mapping.
- [x] Unaligned structure residues are penalized rather than hidden as free
      terminal overhangs.
- [x] Reference mismatches remain visible per observed residue.
- [x] Noncanonical amino-acid codes cannot confirm wild-type identity.
- [x] Mapping success is separate from coordinate-quality success.
- [x] Safe overwrite refuses modified or unrelated directories.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v

comavi structure inspect tests/v8/fixtures/minimal_cryo_em.cif \
  --out /tmp/comavi-structure-preflight

# Build an assignment CSV using component IDs from components.csv, then:
comavi structure map /tmp/comavi-structure-preflight \
  --fasta references.fasta \
  --assignments component_references.csv \
  --out /tmp/comavi-reference-mapping \
  --json

python scripts/verify_frozen_v7_boundary.py
```
