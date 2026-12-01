# DNA-sequence evidence layer for the 155 CHD/BAF alleles (PR-18 summaries)

Generated 2026-12-01. Separate evidence fields; none enter ISDS-v1 or the structural axes.

## Sources
- GPN-Star calibrated LLR (vertebrate, mammalian, primate), songlab/gpn-star-scores rev 5c799b2e. 930/930 lookups.
- AlphaGenome v1 Atlas (COMAVI adapter, client 0.10.0): quantile scores, 7 panel conditions (no endocardial cell in v1; cardiac fibroblast only for a few tracks).
- AlphaGenome 2 (client 2.0.0, ALL_FOLDS): raw scores, locked 9-condition panel (AlphaGenome2_condition_panel.yaml, SHA-256 75a815fa...).
- ClinVar (NCBI E-utilities, retrieved 2026-12-01): exact match on GRCh38 SPDI; 107/155 alleles have a record.

## Summary rules
Rules 1-4 were fixed before per-allele values were inspected. Rule 5 was added after the distribution of the rule-4 maximum was seen to saturate, and before any comparison with ClinVar.
1. Gene-level outputs (RNA-seq, splicing, polyadenylation, single-cell expression) are restricted to the allele's own gene.
2. AlphaGenome 2: variant-effect scorers only (DIFF_LOG2_SUM, LFC, splicing, polyadenylation, contact map, methylation);
   ACTIVE_SUM and GeneMaskActive scorers measure baseline activity, not a variant effect, and are excluded.
   Headline = observed + imputed_supported tracks; imputed_exploratory tracks are summarised in a separate file.
3. Per allele x condition x output type: maximum |score| across tracks, with the track that produced it.
   AlphaGenome 2 has no quantile layer, so its values are raw and accompanied by a cohort percentile (rank among these 155 alleles), which is not a genome-wide calibration.
4. Per allele: maximum across conditions, always reported with the condition (panel rule).
5. AlphaGenome v1: because the maximum over many tracks inflates toward 1 (median per-allele max |quantile| for splicing 0.991),
   the median |quantile| across tracks, then across conditions, is also reported and should be the headline v1 statistic.

## Ambiguous non-cohort alleles
- ACTB E117D: cand2 (c.351G>T) has a ClinVar Pathogenic record -> primary; cand1 -> sensitivity.
- ACTB N296K: cand2 (c.888C>G) has a ClinVar Likely pathogenic record -> primary; cand1 has a VUS record -> sensitivity.
- ZIC3 C253S: both nucleotide alleles carry separate ClinVar Pathogenic records -> both reported.

## Descriptive check (exploratory, not pre-registered; primary-role alleles)
ClinVar B/LB n=55, P/LP n=8. GPN-Star vertebrate LLR separates P/LP from B/LB (median -11.96 vs -4.24; Mann-Whitney p = 9.5e-6).
AlphaGenome v1 splicing and expression summaries do not (p = 0.64 and 0.52). This is expected for missense variants scored by
regulatory models, and it is partly circular for GPN-Star because ClinVar submitters use conservation (ACMG PP3/BP4).
AlphaGenome values here are gene-dominated (median splicing |quantile| by gene ranges from 0.26 for ZIC3 to 0.99 for CTNNB1/DVL2).
A matched control set (common synonymous variants in the same genes) is required before any AlphaGenome value is read as allele-specific.
