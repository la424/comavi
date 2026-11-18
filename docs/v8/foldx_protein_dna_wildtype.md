# FoldX protein-DNA wild-type verification

COMAVI v8 verifies captured FoldX 5.1 `AnalyseComplex` outputs before allowing
protein-DNA mutant calculations.

## Command

```bash
comavi dna verify-foldx-complex-capture capture.zip \
  --view work/prepared_view \
  --out work/protein_dna_wildtype \
  --allow-review
```

## Required capture matrix

The capture must contain prepared and repaired coordinates evaluated with both:

- `--complexWithDNA=true`; and
- explicit reviewed protein and DNA chain groups.

The verifier requires successful FoldX return codes, exact coordinate hashes,
consistent physical settings, and the complete `Summary`, `Interaction`,
`Indiv_energies`, and `Interface_Residues` output family.

## Output contract

The bundle records:

- normalized protein and DNA groups;
- wild-type interaction energy;
- per-group FoldX stability values;
- intraclashes;
- every named interaction-energy component;
- complete interface-residue membership;
- automatic-versus-explicit equivalence;
- prepared-versus-repaired energy and interface sensitivity; and
- the exact FoldX binary and analysis-view identities.

## Scientific interpretation

This stage establishes only a wild-type execution and parsing contract.

It does not establish:

- a mutation-induced DNA-binding effect;
- an isolated target-subunit binding energy when other proteins are retained;
- experimental calibration of FoldX protein-DNA energies;
- pathogenicity; or
- an ISDS-v1 contribution.

For PDB 6LTJ, automatic and explicit groups agree, but `RepairPDB` changes the
wild-type interaction energy from +55.4182 to -9.27312 kcal/mol and changes
interface membership. The repaired state is primary for consistency with
subsequent FoldX calculations, while the prepared state remains mandatory as a
sensitivity analysis.

## Integrity on reload

A verification bundle is not trusted solely because its checksum manifest is
internally consistent. COMAVI reconstructs all domain records and recomputes
all derived comparisons, coordinate sensitivities, issue codes, and normalized
long-form rows from the four captured FoldX runs. A bundle with recomputed
hashes but altered scientific values is rejected.
