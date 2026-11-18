# ADR 0012: Establish independent protein-DNA geometry before FoldX DNA energy calculations

## Status

Accepted for COMAVI v8 PR-09.

## Context

COMAVI is being extended to analyze protein variants in DNA-containing
assemblies, including BAF-nucleosome structures. FoldX advertises `DNAContact`
and `complexWithDNA`, but those commands have not yet been executed and
validated within the v8 pipeline.

Moving directly to an energetic protein-DNA score would combine several new
uncertainties at once: cryo-EM coordinate quality, component selection,
protein-DNA chain grouping, FoldX command behavior, and result interpretation.
A method-independent geometric layer provides an auditable baseline against
which later FoldX DNA outputs can be compared.

## Decision

COMAVI adds `DNA-contact-geometry-v1`, a deterministic analysis of a verified,
explicitly DNA-containing prepared view.

The geometry layer:

1. requires a declared target protein and declared DNA components;
2. requires the view to support `contact_geometry`;
3. uses the exported, hash-verified wild-type coordinates;
4. evaluates heavy atoms by default;
5. reports protein atom-to-DNA atom pairs within a configurable direct-contact
   cutoff;
6. classifies DNA atoms as phosphate, sugar, base, or unknown;
7. reports per-residue and per-nucleotide summaries;
8. reports exact minimum DNA distance for every required variant residue,
   including residues beyond the nearby search cutoff;
9. provides explicitly labeled distance screens for polar close contacts and
   cationic-sidechain/phosphate-oxygen compatibility; and
10. writes an atomic, recursively hash-verified result bundle.

The layer does not invoke FoldX, mutate the structure, estimate binding free
energy, validate hydrogen-bond geometry, or claim a salt bridge. It analyzes
wild-type coordinates only.

Default distances are operational reporting parameters, not calibrated
pathogenicity thresholds:

- direct contact: 4.0 Å;
- nearby residue: 8.0 Å;
- polar close-contact screen: 3.5 Å; and
- cationic-sidechain/phosphate-oxygen screen: 4.0 Å.

All values are recorded in the bundle and may be overridden explicitly.

## Consequences

- Protein-DNA proximity can be inspected before any energetic claim is made.
- Later `DNAContact` output can be compared with an independent coordinate
  calculation.
- Direct-contact and distal/allosteric candidate variants remain
  distinguishable.
- The geometry result remains separate from `ISDS-v1` and `DNA-axis-beta1`.
- A strong geometric contact is mechanistic evidence, not a pathogenicity
  classification.
- Cryo-EM side-chain quality and prepared-view cautions remain visible in the
  result status rather than being hidden by a numerical score.
