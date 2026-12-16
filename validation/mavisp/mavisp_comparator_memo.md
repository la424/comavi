# MAVISp comparator — results

**Release compared:** MAVISp 2025-10-16 (1,016 proteins, 8,090,597 mutations; OSF node ufpzm,
`database/simple_mode`), against COMAVI `reference_outputs/scored_61var_canonical.csv` at
commit e4cc5778.

## 1. Coverage

31 of the 61 benchmark variants are present in MAVISp by exact substitution; 35 have their
mutated gene curated. Absent entirely: **MSH2, KRAS, HBB, CFH, CALM1, TNNI3, VWF** (and the
partners C3, HBA1, CACNA1C, TNNC1, GP1BA, elongin B/C). Covered systems are brca1_bard1 (4/4),
brca1_brct (12/12), mlh1_pms2 (5/7), pi3k (3/5), smad4_smad3 (4/4), vhl_elonginc (3/3).

## 2. What each tool can score, across the 61 benchmark variants

| Axis | COMAVI | MAVISp | Why |
|---|---|---|---|
| Isolated-subunit stability | 61 | 31 | coverage only; MAVISp always on an AlphaFold monomer model |
| Partner binding | 61 | **3** | Local Int. module absent for PIK3CA, PIK3R1, SMAD4, SMAD3, VHL; sparse where present |
| Assembled-complex stability | 61 | **0** | no such module exists |

The binding figure is not a coverage artifact of our set. MAVISp's BRCA1 entry carries a
`Local Int. (Binding with BARD1_1JM7)` column with 19 non-null values across 6,004 variants, and
none for the four benchmark RING-domain variants. The module is real but thinly populated.

## 3. Concordance on the shared axis (isolated-subunit stability, n = 31)

Spearman rho = **0.743** (p = 1.7e-06), Pearson r = **0.794**, mean absolute difference
**0.97 kcal/mol**. Structures differ throughout — MAVISp uses AlphaFold monomer models, COMAVI uses
1JM7, 1JNX, 2HHB or AlphaFold 3 complexes — so that 0.97 kcal/mol is an upper bound on engine
disagreement and includes the structure term.

## 4. Graded head-to-head on the shared axis (n = 20 committed monomer expectations, 2.5 kcal/mol)

- COMAVI: **13/20 = 0.650**
- MAVISp: **12/20 = 0.600**
- Both correct on 11; the tools make a different call on 3 (PIK3CA H1047R, BRCA1 V1665M, BRCA1 L1664P).

The two are statistically indistinguishable on the axis they share. That is the point: COMAVI's
contribution is not better stability prediction, it is having the other two axes at all.

## 5. The complex term, as a licensed ablation

Sections 3-4 establish that COMAVI's isolated-subunit term tracks the field-standard curated
pipeline, so a COMAVI design stripped of the assembled-complex axis is a defensible stand-in for
what existing tools can compute. The right proxy is not isolated-subunit-only but
**isolated-subunit + binding**, which is the two-axis design MAVISp and ELASPIC2 implement:

| Design | Axes | Detection /29 | Attribution /29 | False calls /27 |
|---|---|---|---|---|
| Isolated subunit only | 1 | 7 | 5 | 2 |
| **Isolated subunit + binding** (existing-tool analogue) | 2 | **15** | **9** | 3 |
| Isolated subunit + assembled stability | 2 | 18 | 15 | 5 |
| **COMAVI, all three** | 3 | **20** | **18** | 5 |

Against the two-axis design that existing tools implement, adding assembled-complex stability takes
detection from 15 to 20
of 29 and **attribution from 9 to
18** — it doubles correct mechanism assignment — at a cost of
2 further false calls
among 27 controls. Resampling whole systems, the net gain is 0.3372 with a 95%
interval of 0.0532 to 0.7115
(p at or below zero = 0.0125).

The assembled-stability axis is the first to fire for 11
of the curated disruptions, against 7 for the
isolated subunit and 2 for binding alone.

## 6. Suggested claim, for the manuscript

> Of the 61 benchmark variants, 31 are curated in MAVISp (release 2025-10-16). On the one axis the
> two frameworks share, predictions agree closely (Spearman rho = 0.74 across 31 variants) and grade
> comparably against the curated expectations (13/20 versus 12/20 committed monomer expectations at
> 2.5 kcal/mol). MAVISp reports a partner-binding energy for 3 of the 61 and no assembled-complex
> stability for any, so the two axes carrying most of COMAVI's mechanism signal have no counterpart
> to compare against.

## 7. Caveats to state with it

- Structures are not matched: every MAVISp stability value here is on an AlphaFold monomer model.
- FoldX versions may differ per entry; MAVISp is mid-transition from FoldX 5 to 5.1 and records the
  version per entry. This comparison did not stratify on it.
- n = 20 for the graded comparison. The 0.05 difference between the tools is well within noise and
  should not be reported as COMAVI outperforming MAVISp.
- MAVISp carries modules COMAVI has none of (AlloSigma2 long-range, PTM effects, EFoldMine,
  Rosetta and RaSP stability). This comparison is scoped to the three COMAVI axes and is not an
  assessment of MAVISp as a whole.
