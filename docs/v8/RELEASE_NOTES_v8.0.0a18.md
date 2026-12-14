# COMAVI 8.0.0a18 (development; branch `comavi-v8`)

Not a release of the benchmark paper's pipeline. `v3.0.1-methods` and `v7.7-finalize` are unchanged and the
frozen-v7 guard passes. All additions are separate evidence fields; none enters ISDS-v1.

## New
- **dna-axis-beta1 validated and adjudicated (D2b).** Locked pre-registration, frozen 542-variant / 86-system measured
  set (Nabe, cross-checked with PremPDI and original papers), FoldX 5.1 run in three states. Spearman rho 0.213
  [0.114, 0.309], AUROC 0.617 [0.554, 0.680]: weak tier with all robustness gates passed. FoldX is not better than
  DNA contact count (dAUROC 0.004 [-0.042, 0.054]), and non-alanine substitutions show no association (rho 0.014).
  Production output is a labelled qualitative flag for alanine substitutions within 4.5 A of DNA; magnitudes are
  withheld (ADR 0021).
- **`comavi annotate clinvar`**: exact canonical-SPDI ClinVar matching for GRCh38 SNVs.
- **AlphaGenome 2 condition panel** locked (9 early-development and cardiac conditions) with its lock test.
- **DNA-sequence evidence for 155 CHD/BAF alleles**: GPN-Star (3 models), AlphaGenome v1 Atlas and AlphaGenome 2
  summaries, ClinVar, and same-gene synonymous-control percentiles (`results/v8/dna_evidence/`).

## Fixed
- BuildModel Raw/Dif cross-check now honours FoldX's six-significant-digit printing (PR-17b). Previously, valid
  output for complexes with |total energy| >= 1000 kcal/mol was rejected.

## Pre-registration record
`analysis_plans/DNA_axis_beta1_LOCK.json`: amendments A1 (decision-rule clarification), A2 (removal of a non-substitution
Nabe entry) and A3 (operational definitions plus the single-copy stage) were approved before any result existed;
A4 records the PR-17b fix.

## Known limits
- FoldX 5.1 academic binary expires 2027-01-31.
- AlphaGenome values are gene-dominated; read them only as within-gene percentiles.
- Tags `v8.0.0a15`-`a17` exist only locally; `main` still points at `v7.7-finalize`.
