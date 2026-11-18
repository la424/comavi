# ADR 0020: Mutant protein-DNA binding axis (`dna-axis-beta1`) contract

## Status

Accepted 2026-11-18, when the PI locked
`analysis_plans/DNA_axis_beta1_analysis_plan.yaml` (hash recorded in
`analysis_plans/DNA_axis_beta1_LOCK.json`). It builds on ADR 0012
(geometry), ADR 0014 (`DNAContact`) and ADR 0015 (wild-type protein-DNA
contract).

## Context

MAVIS separates three protein axes: monomer fold, fold within the complex,
and protein-protein binding interface. Many CHD genes encode DNA-binding
transcription factors and chromatin remodellers (NKX2-5, TBX5, TBX20, GATA4,
BAF subunits). A missense variant in those proteins can act by weakening DNA
binding while leaving the fold and the protein-protein interfaces intact.
Monomer-only predictors miss that mechanism, and COMAVI currently reports it
only qualitatively (geometry plus `DNAContact` membership).

COMAVI v8 already verifies wild-type FoldX `AnalyseComplex` protein-DNA
output. On 6LTJ, `RepairPDB` shifted the wild-type interaction energy from
+55.4 to -9.27 kcal/mol, which shows that absolute protein-DNA energies are
sensitive to coordinate preparation. Whether mutant-minus-wild-type
*differences* are robust and informative has not been measured. Published
evaluations of structure-based predictors on independent protein-mutation
test sets report modest correlations (Pearson r about 0.17-0.51), so the
outcome is not assured.

## Decision

1. **Axis.** Add a fourth, separate mechanism axis, `dna_binding`, computed
   on the biological assembly with the substitution in every copy of the
   mutated protein entity:
   - the mean over 5 replicates of FoldX `AnalyseComplex` IE(mutant) minus
     IE(matched WT);
   - explicit reviewed protein-versus-DNA groups;
   - mutant models from `BuildModel` in the DNA-bound view, repaired state
     primary, prepared state as a mandatory sensitivity;
   - positive values mean weaker binding.

   The companion `complex_folding_with_dna` value is reported, but this
   validation does not cover it.
2. **Gate before use.** The axis stays disabled until the locked
   pre-registration
   (`analysis_plans/DNA_axis_beta1_analysis_plan.yaml`) is run against a
   curated, hashed set of measured binding-affinity changes and its decision
   rule returns D1 (quantitative, strong or moderate evidence tier), D2
   (interface residues only) or D2b (directional flag only, weak tier).
   D3 keeps it disabled.
3. **Isolation.** Even when enabled, the axis does the following:
   - it is emitted only under `--enable-dna-axis-beta1`;
   - it is stored as a separate evidence field with its own specification
     label (`FoldX-AnalyseComplex-protein-DNA-mutant-v1`);
   - it never enters ISDS-v1 or any pathogenicity statement.
4. **Interface gate.** The axis uses the standard 4.5 Angstrom heavy-atom
   protein-DNA distance as its confidence gate (3.5 Angstrom sensitivity;
   `DNAContact` membership reported alongside), playing the role pLDDT gating
   plays for the protein interface axis.
5. **Operating threshold.** The axis shares the MAVIS 1.0 kcal/mol
   operating threshold, with sensitivities at 1.5 and 2.0 kcal/mol, so that
   the DNA axis is commensurable with the protein axes.

## Consequences

- The DNA-binding mechanism can be reported quantitatively only where it has
  been shown to track measured affinities. Otherwise COMAVI states that it is
  not interpretable, which is consistent with its fail-closed design
  (ADR 0003).
- A negative validation is a publishable, useful result: it bounds what
  FoldX-based structural pipelines can claim about DNA-binding variants.
- Implementation (PR-17) extends `src/comavi/dna/foldx_complex_*`. The
  wild-type contract, parsers and integrity rules are reused unchanged.
