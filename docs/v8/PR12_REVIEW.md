# PR-12 review: FoldX protein-DNA wild-type contract

## Scope

PR-12 adds a real-output-backed verifier for FoldX 5.1 protein-DNA
`AnalyseComplex` captures. It establishes a wild-type execution and parsing
contract only. It does not run protein mutants, validate a protein-DNA energy
axis, or modify ISDS-v1.

## Principal findings from PDB 6LTJ

- Automatic `complexWithDNA=true` grouping and explicit `ABCDEFGHI,JK`
  grouping are equivalent within a strict numerical tolerance for both the
  prepared and repaired coordinate states.
- For this fixture, the observed behavior is consistent with
  `complexWithDNA` selecting the protein and DNA groups rather than applying a
  distinct energy model.
- `RepairPDB` changes the wild-type interaction energy from **+55.4182** to
  **-9.27312 kcal/mol**, a repaired-minus-prepared change of **-64.69132
  kcal/mol** and a reversal of sign.
- The complete interface-residue Jaccard similarity is **0.8044**; the
  SMARCA4 target-chain Jaccard similarity is **0.8333**.
- The reported energy describes all nine retained protein chains versus both
  DNA strands. It is not an isolated SMARCA4-DNA binding energy.

## Verification design

The verifier requires the complete FoldX output family:

- `Summary_*_AC.fxout`;
- `Interaction_*_AC.fxout`;
- `Indiv_energies_*_AC.fxout`; and
- `Interface_Residues_*_AC.fxout`.

It verifies the capture checksum registry, exact input-coordinate hashes,
FoldX executable identity, command surface, physical settings, group labels,
per-group stability values, interaction-energy components, and interface
membership. Automatic and explicit grouping are compared after normalizing
which group is listed first.

The written verification bundle is both cryptographically and semantically
validated. On reload, COMAVI reconstructs the domain records and recomputes:

- stable run and result identifiers;
- automatic-versus-explicit comparisons;
- prepared-versus-repaired energy and interface sensitivity;
- warning and information findings;
- interface-residue rows; and
- per-run and coordinate-change energy-term rows.

This prevents a self-consistent but falsified manifest from passing merely
because all file hashes were recomputed.

## Review decision

The wild-type output contract is accepted for beta method-development and
regression work. The result remains `review_required` because of large
coordinate-preparation sensitivity and because the view is assembly-level.

Mutant protein-DNA energetics remain disabled pending:

1. a controlled mutation workflow that applies identical preparation and
   settings to wild type and mutant;
2. measured positive and negative protein-DNA controls;
3. explicit assessment of prepared-versus-repaired sensitivity;
4. rank and sign reproducibility across independent systems; and
5. a dedicated `DNA-axis-beta1` validation specification.
