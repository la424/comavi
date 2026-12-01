# ADR 0021: dna-axis-beta1 adjudicated D2b (directional flag only)

Status: accepted 2026-12-01 (Luke Arnce, PI). Supersedes nothing; implements ADR 0020 outcome rules.

## Context
The locked validation (542 measured protein-DNA single mutants, 86 systems, FoldX 5.1, repaired state) gave
Spearman rho 0.213 [0.114, 0.309] and AUROC 0.617 [0.554, 0.680] for the primary population: the weak tier,
with R1-R3 passed. The 4.5 A interface stratum fell to no tier under the provenance policy. The pre-registered outcome is D2b.
FoldX discriminates no better than DNA contact count (dAUROC 0.004 [-0.042, 0.054]). Non-alanine substitutions
show no association (rho 0.014 [-0.151, 0.192]; n = 169), whereas alanine scans do (rho 0.265).
Full record: validation/dna_axis_beta1/results/DNA_AXIS_BETA1_ADJUDICATION.md.

## Decision
1. Production use requires `--enable-dna-axis-beta1 --adjudication validation/dna_axis_beta1/results/DNA_AXIS_BETA1_ADJUDICATION.json`.
2. D2b output is one qualitative call per variant: `predicted_weaker_dna_binding` = FoldX dna_binding >= 1.0 kcal/mol.
   Replicate energies, means, SDs and companion fold values are withheld (`magnitudes_withheld: true`).
3. The call is made only for residues with a heavy atom within 4.5 A of DNA (minimum over every mutated copy,
   on the supplied view) and only for alanine substitutions. Every other variant is reported as
   `not_interpretable_distal` or `not_interpretable_substitution_class`, and FoldX is not run for it.
4. Every flag carries the validation label from the adjudication record. The flag is mechanism evidence, never
   a pathogenicity call, and never an ISDS-v1 input.
5. The alanine-only restriction is post hoc and conservative: it removes output where no signal was found.
   It is recorded as a scope decision, not as a change to the pre-registered result.

## Consequences
- For patient missense variants (almost never X>Ala) the DNA axis will usually report `not_interpretable_substitution_class`.
  Protein-DNA context for them is DNA contact geometry (`comavi dna contacts`) plus FoldX DNAContact membership.
- CHD: ZIC3 zinc-finger alleles are reported with contact geometry only. GLI3 and TCF7L1 CHD variants lie outside their DNA-binding domains.
- A future axis version (new specification string) needs a new pre-registration and validation; this record cannot enable it.
