# ADR-0006: mmCIF-first structure preflight

## Status

Accepted for PR-03.

## Context

COMAVI v7 consumes FoldX-oriented PDB files and treats experimental structures
through configuration fields designed primarily for X-ray, NMR, and predicted
models. Large cryo-EM nucleoprotein assemblies require information that legacy
PDB files cannot represent reliably, including entity identity, multi-character
label asym IDs, biological-assembly generators, repeated component copies, and
polymer type.

A direct conversion to FoldX input before these identities are reviewed could
silently analyze the wrong chain or an incomplete assembly.

## Decision

1. PDBx/mmCIF is the source of truth for v8 experimental structure ingestion.
2. Structure inspection occurs before sequence mapping, view extraction, or
   FoldX execution.
3. Biological-assembly declarations and operator expressions are parsed and
   retained. PR-03 does not yet generate transformed assembly copies, so a
   selected assembly requiring coordinate expansion is a blocking preflight
   error rather than a usable approximation.
4. Label asym IDs and author chain IDs are both retained; ambiguous mappings are
   structured errors rather than guessed assignments.
5. Repeated chains from one entity become distinct component instances.
6. Protein, DNA, RNA, hybrid, other-polymer, and nonpolymer components are
   classified explicitly.
7. Global resolution is retained as provenance but is not converted into
   pLDDT or a universal residue-confidence score.
8. Modeled protein residues receive coordinate-completeness observations,
   including backbone, expected heavy atoms, alternate locations, and
   occupancy. These are not reference-protein mappings.
9. Source inspection produces a hashed, reviewable bundle and invokes no FoldX
   command.

## Consequences

- Cryo-EM becomes a first-class method without changing ISDS-v1.
- A non-identity biological-assembly operator is visible before calculations.
- The next tranche can generate deterministic FoldX-compatible views from a
  reviewed assembly inventory.
- Biopython becomes an explicit v8 dependency for standards-aware mmCIF
  tokenization. This dependency is isolated from the frozen v7 implementation.
