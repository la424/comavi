# Planned 6LTJ integration fixture

PDB entry 6LTJ is the first intended real-system integration case for the
COMAVI v8 cryo-EM and nucleoprotein workflow. The archive coordinate file is
not bundled in this development tranche, and this repository must not claim a
passing 6LTJ golden test until the exact downloaded bytes and resulting bundles
are reviewed and pinned.

Official entry and coordinate source:

- https://www.rcsb.org/structure/6LTJ
- https://files.rcsb.org/download/6LTJ.cif

## Capture protocol

On a network-enabled review machine:

1. Download `6LTJ.cif` from the official RCSB coordinate endpoint.
2. Record its SHA-256 checksum and retrieval date.
3. Run `comavi structure inspect` with biological assembly `1`.
4. Review component inventory, repeated copies, DNA strands, histones, ligands,
   and any structured issues.
5. Supply reviewed reference FASTA records and component assignments.
6. Run `comavi structure map` and adjudicate every target residue.
7. Run `comavi structure assemble` and verify operator/copy counts against the
   RCSB assembly description.
8. Create separate reviewed view specifications for at least:
   - the ARP module;
   - the ATPase-nucleosome context.
9. Run `comavi structure prepare-view` and inspect coordinates, chain maps,
   target residues, alternate conformers, and removed components.
10. Commit only the checksum, manifests, small mapping tables, and review
    record unless redistribution of the coordinate file is explicitly desired
    and permitted.

## Acceptance criteria

- The source checksum is pinned.
- Biological assembly 1 is selected explicitly.
- No component is selected by gene name alone.
- Both DNA strands are retained in the nucleosome view.
- Protein partners are named explicitly.
- Every planned variant site has one exact reference mapping or a documented
  non-evaluable status.
- No FoldX result is generated as part of this fixture-capture stage.
