# ADR 0015: FoldX protein-DNA wild-type output contract

## Status

Accepted for COMAVI 8.0.0a12.

## Context

FoldX 5.1 documents `complexWithDNA=true` as a way for `AnalyseComplex` to
split a coordinate file into protein and DNA groups. Before COMAVI can use a
mutant-minus-wild-type DNA-interaction result, it must establish what the
installed binary emits, whether automatic grouping matches the reviewed chain
assignment, and how strongly the result depends on `RepairPDB`.

A real PDB 6LTJ capture evaluated the same wild-type ATPase-nucleosome view in
four conditions:

1. prepared coordinates with automatic `complexWithDNA=true` grouping;
2. prepared coordinates with explicit `ABCDEFGHI,JK` grouping;
3. repaired coordinates with automatic `complexWithDNA=true` grouping; and
4. repaired coordinates with explicit `ABCDEFGHI,JK` grouping.

## Decision

COMAVI will:

- parse and cross-check the complete `Summary`, `Interaction`,
  `Indiv_energies`, and `Interface_Residues` output family;
- normalize group order before comparing automatic and explicit outputs;
- require automatic grouping to reproduce explicit reviewed groups within a
  strict numerical tolerance;
- use explicit reviewed groups as the primary execution contract;
- retain automatic grouping as an independent cross-check;
- use repaired coordinates as the primary FoldX state while always retaining
  prepared-coordinate sensitivity;
- label the current specification
  `FoldX-AnalyseComplex-protein-DNA-wildtype-v1`;
- report the energy as the retained protein ensemble versus DNA, not as an
  isolated target-subunit binding energy;
- keep the result outside ISDS-v1; and
- prohibit mutant DNA-binding interpretation until a separate validation gate
  is passed.

## Real 6LTJ findings

Automatic and explicit grouping agreed in both coordinate states. The
wild-type interaction energy changed from +55.4182 kcal/mol on prepared
coordinates to -9.27312 kcal/mol after `RepairPDB`, while the complete
interface-residue Jaccard similarity was 0.8044. These results require a
`review_required` status even though the output contract itself is internally
consistent.

## Consequences

The wild-type parser and bundle are suitable for provenance, regression, and
method-development work. They do not establish that FoldX protein-DNA energy
changes are experimentally calibrated, transferable across systems, or
suitable for clinical interpretation.

## Integrity requirement

Persisted derived values are never accepted as authoritative on their own.
Bundle loading reconstructs the normalized run models and recomputes grouping
equivalence, coordinate sensitivity, and issue adjudication. Cryptographic
integrity and semantic reproducibility are both required.
