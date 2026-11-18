# ADR 0009: Realize biological assemblies before preparing explicit views

## Status

Accepted for COMAVI v8 PR-06.

## Context

The coordinates deposited in a PDBx/mmCIF asymmetric unit are not necessarily
the biological assembly needed for a COMAVI calculation. The archive describes
assembly membership in `_pdbx_struct_assembly_gen` and Cartesian operations in
`_pdbx_struct_oper_list`. Operator expressions can define ranges and Cartesian
products, and parenthetical groups are applied from right to left.

Official sources:

- https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/
- https://mmcif.wwpdb.org/docs/user-guide/resources/assembly.html

Large cryo-EM structures can also contain repeated copies of one protein,
multiple nucleic-acid strands, histones, ions, ligands, and components that are
irrelevant to a particular biological question. Passing the full assembly into
an all-versus-all interface calculation would be scientifically ambiguous.

FoldX-facing coordinates must use legacy one-character PDB chain identifiers,
but the source mmCIF identifiers and physical-copy identities must remain
recoverable.

## Decision

COMAVI v8 uses two explicit, non-scoring stages.

### 1. Biological-assembly realization

```bash
comavi structure assemble SOURCE.cif \
  --inspection structure_inspection \
  --out assembly_realization
```

This stage:

1. Verifies the source mmCIF against the prior inspection bundle.
2. Requires an explicitly selected biological assembly.
3. Parses every referenced Cartesian operator.
4. Expands ranges and Cartesian products with an explicit safety limit.
5. Applies operation groups in the PDBx-defined right-to-left order.
6. Composes each operation sequence into one matrix and translation vector.
7. Creates one stable record for every generated physical component copy.
8. Preserves source entity, label-asym, author-chain, polymer type, copy index,
   and operation provenance.
9. Writes a hashed review bundle without invoking FoldX.

### 2. Explicit analysis-view preparation

```bash
comavi structure prepare-view SOURCE.cif \
  --inspection structure_inspection \
  --assembly assembly_realization \
  --mapping reference_mapping \
  --spec analysis_view.json \
  --out prepared_view
```

A reviewed specification must name:

- every included physical component copy;
- the target protein when the requested axis needs one;
- every protein partner group;
- every DNA or RNA component;
- every intentionally retained nonpolymer;
- the supported analysis axes;
- any reference residues that must pass the export gate.

The preparation stage:

1. Verifies all upstream bundle hashes and cross-bundle identifiers.
2. Validates declared component roles against actual polymer types.
3. Rejects implicit all-versus-all partner selection.
4. Selects alternate conformers by a documented deterministic policy.
5. Applies biological-assembly transforms to coordinates.
6. Preserves author residue numbers when representable, then label numbers, and
   uses deterministic synthetic numbers only with an explicit warning.
7. Assigns reversible FoldX chain IDs in declared component order.
8. Initially limits FoldX-facing views to uppercase `A`-`Z`; broader legacy-PDB
   chain characters require an executable smoke test before support is widened.
9. Requires exact reference identity and modeled-coordinate checks for every
   declared target residue.
10. Emits a PDB file only when all fatal gates pass.
11. Writes chain maps, residue maps, alternate-conformer decisions, removed
    components, issues, and cryptographic hashes whether the view passes or is
    blocked.

Water is not retained in this first FoldX-facing contract. Explicitly retained
ions or ligands are marked for parameter review because coordinate presence does
not establish force-field support.

The stage may declare a future protein-DNA axis, but it does not calculate
contacts or energies and does not invoke FoldX.

## Consequences

- The asymmetric unit can no longer be mistaken for a complete biological
  assembly.
- Repeated subunits remain separate physical component instances.
- Every FoldX chain can be mapped back to an mmCIF component copy and operator
  sequence.
- BAF/nucleosome views can retain both DNA strands and selected histones without
  scoring unrelated chains.
- A blocked view remains reviewable but cannot leak a misleading PDB into a
  later scoring stage.
- The 26-chain limit is intentionally conservative and may require multiple
  biological views for very large assemblies.
- Real FoldX execution, protein-DNA geometry, `DNAContact`, and
  `complexWithDNA` remain later validation tranches.
