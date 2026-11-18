# ADR 0014: Treat FoldX DNAContact as residue-set membership, not pairwise or energetic evidence

## Status

Accepted for COMAVI v8 PR-11.

## Context

FoldX 5.1 `DNAContact` was captured on the pinned PDB 6LTJ ATPase-nucleosome
analysis view before and after `RepairPDB`. The output contains five contact
classes. Each class has one DNA row and one protein row, but the row lengths
frequently differ. The format therefore cannot support protein-nucleotide
pairing by column position.

The independent `DNA-contact-geometry-v1` layer provides an explicit 4 A
heavy-atom comparator. It reports atom pairs and exact required-residue
distances, while `DNAContact` reports only FoldX-defined residue membership.

## Decision

COMAVI adds `FoldX-DNAContact-membership-v1` with these rules:

1. parse all five FoldX 5.1 contact sections strictly and in order;
2. represent protein and DNA rows as independent sets;
3. never infer a protein-nucleotide pair from row position;
4. map every FoldX token back to a reviewed exported residue;
5. reject unknown chains, residue numbers, or residue identities;
6. retain prepared-coordinate and repaired-coordinate results separately;
7. use the repaired-coordinate result as primary only for consistency with
   downstream FoldX workflows;
8. compare all-contact membership with the independent heavy-atom geometry
   sets for all protein residues, the target protein, and DNA;
9. report `RepairPDB` coordinate displacement and contact-set sensitivity;
10. keep required variant-residue distances and contact conclusions explicit;
11. write an atomic, hash-verified, semantically cross-checked bundle; and
12. keep the result outside ISDS-v1 and outside any DNA binding-energy score.

A FoldX-only residue outside the declared independent geometry cutoff is a
warning. Material target-set change after `RepairPDB` is also a warning. Both
coordinate states remain visible even when the repaired state is primary.

## Real 6LTJ result

For the captured 6LTJ view, every FoldX all-contact residue was contained in the
independent 4 A geometry set. Target-protein membership changed from two
residues before repair to three after repair, with Jaccard similarity 0.25.
The three required SMARCA4 sites, A826, T859, and T894, were noncontacts in
both FoldX states and remained distal by independent geometry.

The resulting status is `review_required`, not `complete`, because the target
contact set is sensitive to coordinate repair.

## Consequences

- `DNAContact` is available as qualitative auxiliary evidence.
- It is not a residue-pair table, distance source, energy calculation, mutation
  effect, pathogenicity prediction, or validation of `complexWithDNA`.
- Prepared-versus-repaired sensitivity is part of the evidence rather than a
  hidden preprocessing detail.
- The next DNA-energy stage must be validated independently and may not reuse
  `DNAContact` membership as an energetic quantity.
