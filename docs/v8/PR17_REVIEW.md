# PR-17 review: feature-gated mutant protein-DNA binding axis (`dna-axis-beta1`)

## What was added
- `src/comavi/dna/binding_axis.py` implements the locked pre-registration
  (ADR 0020, `analysis_plans/DNA_axis_beta1_analysis_plan.yaml`):
  - optional RepairPDB (repaired state, primary) or none (prepared state,
    sensitivity), with `repair_analysis_view()` so each view is repaired
    once and reused for all its variants;
  - BuildModel with the substitution in every listed copy of the mutated
    protein (individual list, e.g. `RA183A,RB183A;`);
  - AnalyseComplex with explicit `protein,DNA` groups on every mutant model
    *and on its matched wild-type model* `WT_<model>` from the same run;
  - per-replicate IE(mutant) − IE(matched WT), mean and SD; the BuildModel
    total-energy difference as the companion `complex_folding_with_dna`;
  - FoldX parameters fixed at the COMAVI protein-axis values (298 K, pH 7.0,
    ionStrength 0.05 M, moveNeighbours 1).
- Gating: the axis refuses to run without `--enable-dna-axis-beta1`. With the
  flag it runs either as a pre-registered **validation run** (output labelled
  `unvalidated_validation_run_not_interpretable`) or in production mode. Production
  requires an adjudication record for this specification with decision D1,
  D2 or D2b. Every result carries `isds_v1_eligible = false`.
- CLI: `comavi dna binding-beta1 ... --enable-dna-axis-beta1 (--validation-run | --adjudication FILE)`.
- Tests: `tests/v8/test_dna_binding_axis.py`, covering gating, matched-WT
  pairing, all-copies mutation, fixed parameters, the prepared state, repair
  reuse, group-mismatch rejection, invalid specifications, ISDS isolation,
  and CLI refusal.

## Design difference from the protein binding axis
The protein axis compares every mutant replicate with one repaired wild-type
structure. The DNA axis, as pre-registered, compares each mutant replicate
with the matched `WT_` model that BuildModel repacks in the same run, so
side-chain repacking noise cancels.

## Real FoldX 5.1 smoke test (not validation data)
GLI1 zinc fingers on DNA (PDB 2GLI, 2.6 Å; homologue of the CHD gene GLI3; not
in the validation set). Waters removed; Co²⁺ from the crystal replaced by
the native Zn²⁺. Repaired state, 3 replicates, validation mode.

| Variant | Min. distance to DNA | dna_binding (kcal/mol) | complex fold ΔΔG |
|---|---|---|---|
| R183A | 2.3 Å | +1.056 ± 0.491 (replicates +1.515, +1.114, +0.539) | −0.12 |
| E114A | 21.7 Å | 0.000 ± 0.000 | −0.40 |

The distal control is exactly zero, as matched-WT pairing predicts. The
DNA-contacting arginine gives the expected positive (weaker-binding) sign.

Absolute interaction energies are not interpretable. Wild-type IE is about
+1.3 to −0.05 kcal/mol because a large polar-desolvation term (+53.6)
cancels the favourable H-bond, van der Waals and hydrophobic terms. FoldX
does recognise the DNA: chains C and D are retained after RepairPDB (as
one-letter nucleotide names) and 50 interface residues are listed. Only the
mutant-minus-matched-WT difference is used, and that is what the validation
tests.

Runtime (3 replicates, one core): about 15 min per variant including
RepairPDB, and 6.6 min with a reused repaired view. A CLI rerun on the
reused view reproduced the replicates exactly (+1.515, +1.114, +0.539), so
FoldX is deterministic for identical input. With 5 replicates and repair
done once per view, the 148-variant validation needs roughly 16-25 core-hours
per coordinate state, or about 2-4 h of wall time on 8 cores in parallel.

## Scientific boundary
No validation-set structure was run. The axis remains disabled for any
interpretation until the locked validation is adjudicated.
