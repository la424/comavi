# PR-03 review record: mmCIF and cryo-EM source preflight

## Intended changes

- Add Biopython as an isolated v8 dependency.
- Parse mmCIF and gzipped mmCIF sources.
- Detect cryo-EM, X-ray, NMR, integrative, and other methods.
- Retain global resolution without converting it to pseudo-pLDDT.
- Parse biological assemblies and operator expressions.
- Require explicit selection when several assemblies exist.
- Classify protein, DNA, RNA, hybrid, and other-polymer components, plus
  water/ion/ligand classes for nonpolymers.
- Retain label-asym and author-chain identities.
- Keep repeated entity copies distinct.
- Inventory modeled residue atoms, occupancy, alternate locations, backbone,
  and expected protein heavy atoms.
- Add `comavi structure inspect` and hashed inspection bundles.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No assembly-coordinate transformation yet.
- No reference-protein residue mapping yet.
- No FoldX-compatible PDB generation yet.
- No FoldX execution or DNA-energy calculation.
- No local-resolution map processing.
- No change to ISDS-v1 or published benchmark outputs.

## Scientific review checklist

- [x] Cryo-EM is represented as its own method.
- [x] Experimental coordinates never receive pLDDT.
- [x] Multiple assemblies require an explicit choice.
- [x] Non-identity assembly operations block downstream use until expanded.
- [x] Repeated chains have distinct component IDs.
- [x] DNA and nonpolymer components are not treated as proteins.
- [x] Ambiguous author-chain mappings are errors, not guesses.
- [x] Missing protein side-chain atoms remain visible.
- [x] Output can be reviewed without FoldX.
- [x] Safe overwrite refuses unrelated or modified directories.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
comavi structure inspect tests/v8/fixtures/minimal_cryo_em.cif \
  --out /tmp/comavi-structure-preflight \
  --json
python scripts/verify_frozen_v7_boundary.py
```
