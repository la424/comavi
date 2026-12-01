# DNA-axis validation set v2: curation log (2026-11-30)

**Frozen-candidate file:** `dna_validation_set_v2_freeze_candidate.csv`, SHA-256 `8a6f0b1b67838a158088539dbcd793e7af8719233c7858cb6c93e59267577166`
**Source:** Nabe whole-mutagenesis archive (SHA-256 `7a7eca2f2067916aa0ab6921ebdd5e96a6b139507f9fb15ad54450d696dbc4bb`), DNA partners, single substitutions only.

## Filters, in order (locked inclusion criteria)
1. Nabe DNA single mutants: 1,705 rows.
2. Structure: X-ray ≤3.0 Å or cryo-EM ≤3.5 Å with a DNA entity (RCSB): 1,291 rows on 264 structures.
3. Per-entry structural checks: wild-type residue identity at the stated chain/number, residue resolved, an assembly containing the protein and DNA, and double-stranded DNA (≥50% of nucleotides Watson-Crick paired at an N1–N3 distance <3.3 Å, best-paired assembly chosen).
   - Outcomes: {'ok': 910, 'not_double_stranded': 218, 'residue_not_resolved': 97, 'wt_mismatch': 48, 'no_assembly_with_protein_and_dna': 12, 'residue_absent_in_assembly': 6}.
4. Collapse to one value per system × mutation: median of the eligible measurements (plan rule); 167 variants had replicates, 55 of them with a spread >1 kcal/mol.
5. ≥3 variants per system.
6. Paper-verified corrections (see `dna_validation_disagreement_resolution.csv`): EcoRI A138T −1.5 kcal/mol (Nabe carries the wrong sign); C.Esp1396I values from the SPR table.
7. One structure per system (most variants, then best resolution); 56 variants not resolved in that structure use their best-resolution alternative.

## Result
| | n |
|---|---|
| Variants | 543 |
| Systems (UniProt sets) | 86 |
| Structures | 116 |
| ddG ≥ 1.0 / < 1.0 | 153 / 390 |
| Interface 4.5 Å / 3.5 Å / distal | 295 / 240 / 248 |
| Non-alanine (systems) | 170 (43) |
| Mutated in ≥2 copies | 201 |
| **Primary provenance** (method confirmed in the cited paper) | **216** across 46 systems |
| Largest single-system share | 4.6% |

## Method tracing
- 155 cited references: method found in the abstract for 12 and in open-access PMC full text for 45; 97 have no open-access full text.
- Detection is keyword-based at the paper level (EMSA, filter binding, FA/FP, SPR, ITC, BLI, other fluorescence titration). It shows the method was used in the paper, not which method produced each Kd.
- Primary provenance requires a confirmed method for every cited reference of the entry.

## Items for PI adjudication before freezing
1. DesT (3LSP, 10 variants): excluded. The best assembly is 33% paired, although the deposit has two complementary promoter strands. Probably a distorted duplex, but the rule excludes it.
2. 55 variants where replicate measurements differ by >1 kcal/mol: the median is used, as the plan specifies; listed via `ddG_spread`.
3. "Other fluorescence titration" (e.g. tryptophan quench) is quantitative but not named in the locked method list. Entries whose only detected method is this stay secondary provenance.

## Blinding
No FoldX calculation has been run on any validation entry. Measured ddG was used only for class counts and to resolve database disagreements against the original papers.
