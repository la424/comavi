# PR-17b: BuildModel Raw/Dif cross-check honours FoldX print precision

Found during the locked dna-axis-beta1 validation run (prepared state, 2026-12-01).

**Symptom.** 29/542 prepared-state variants failed with "BuildModel Dif values disagree with Raw mutant-minus-WT
energies" (errors 0.0032-0.0091 kcal/mol, tolerance 0.002). All were in three HIV-1 reverse-transcriptase
complexes (1N6Q, 1R0A, 2HMI). Repaired-state (542) and single-copy (200) runs had no failures.

**Cause.** FoldX 5.1 prints fxout energies with six significant digits. Unrepaired RT views have total energies
near +1750 kcal/mol, so `Raw_*.fxout` carries two decimals (1748.78) and the Raw mutant-minus-WT difference has a
rounding error up to 0.01; `Dif_*.fxout` values are small and carry six decimals. Reproduced for 2HMI_A_W24F:
Raw 1748.78 - 1748.16 = 0.62 versus Dif 0.62487 (error 0.00487).

**Fix.** `parse_buildmodel_contract` checks each replicate against max(0.002, rounding bound of the three printed
values). Below |E| = 1000 the behaviour is unchanged (bound <= 0.0011 < 0.002). Labels, pairing and run counts are
still checked exactly. A genuine disagreement (0.03) is still rejected.

**Scope.** The check guards parsing integrity; it does not alter any energy. dna_binding uses AnalyseComplex
interaction energies. No validation value already computed changes. Recorded as amendment A4 in
analysis_plans/DNA_axis_beta1_LOCK.json. Frozen-v7 boundary: src/comavi/foldx is v8-only (not in
docs/v8/frozen_v7_paths.json).
