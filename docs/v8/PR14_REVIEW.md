# PR-14 review: real BAF adjudication, GPN-Star hardening, and benchmark drift audit

## Scope

PR-14 closes three gaps exposed by the first external PR-13 run:

1. It pins the successful real FoldX 5.1 BAF pilot as a regression fixture.
2. It prevents a remote GPN-Star backend problem from being mislabeled as true
   allele absence.
3. It adds a read-only audit that distinguishes benchmark-only changes from
   changes that could alter the shared v7 calculation engine, CHD workflow, or
   public workflow.

The frozen v7 benchmark implementation, ISDS-v1, and the gate on mutant
protein-DNA energetics remain unchanged.

## External PR-13 adjudication

The external run used FoldX 5.1 executable SHA-256
`f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50`.
All five experimental-structure BAF substitutions completed five FoldX
replicates and produced 20 successful long-form structural results. The three
ATPase-region substitutions remained geometry-only, as required by the
scientific contract.

| Variant | BuildModel delta-delta-G | Stability delta | Interpretation boundary |
|---|---:|---:|---|
| ACTB E117D | +1.429762 kcal/mol | +1.4254 kcal/mol | Moderate destabilization hypothesis |
| ACTB N296K | +1.34473 kcal/mol | +1.1654 kcal/mol | Moderate destabilization hypothesis |
| ACTL6A R377W | +0.09248845 kcal/mol | +0.0344 kcal/mol | Near-neutral in this structural state |
| SMARCA4 R451P | +2.603796 kcal/mol | +3.1032 kcal/mol | Strongest destabilization hypothesis in this pilot |
| SMARCA4 T453I | -0.8860336 kcal/mol | -0.9502 kcal/mol | Predicted stabilization in this structural state |

The explicit pairwise protein-interface effects were small for the partner
pairs tested. These values are mechanistic hypotheses from a 3.7 A cryo-EM
context; they are not pathogenicity classifications or experimental truth.

AlphaMissense and Franklin import paths passed. AlphaGenome correctly returned
its explicit missing-credential state because no API key was present.


> **PR-15 correction:** The allele `21:5010065 T>A` is an exact vertebrate
> example, not a mammalian sentinel. The release manifest places the mammalian
> chr21 lower bound at `5,010,129`. The empty PR-13 and PR-14 mammalian queries
> were therefore correct cross-model absences, not evidence of a Polars 2.x or
> Polars 1.44.x read defect. ADR 0018 supersedes the version-blocking conclusion
> below while preserving this document as the historical PR-14 review record.

## GPN-Star finding and correction

The PR-13 runner installed Polars 2.1.0 under the broad original dependency
constraint. A query for the official GRCh38 sentinel allele
`chr21:5010065 T>A` returned no row even though the pinned mammalian score table
contains `llr_calibrated=-1.774` and `abs_llr_calibrated=1.774`.

PR-14 therefore:

- Pins the live-tested Polars range to `>=1.42.1,<2`.
- Records the public release revision and immutable Parquet revision
  separately.
- Runs the official sentinel query before accepting any remote lookup.
- Converts sentinel failure into `provider_error`, never `not_available`.
- Reports the Polars version and backend-validation state in provenance.
- Makes `comavi doctor` describe the backend as requiring a live sentinel test,
  rather than claiming readiness from package presence alone.

The correction is deliberately fail-closed. A future Polars 2.x release can be
admitted only after it passes the same immutable sentinel test and receives an
explicit compatibility record.

## FoldX Stability parser correction

The real BAF run showed that FoldX 5.1 can emit a valid headerless Stability
record with one PDB label followed by 23 numeric fields. PR-14 recognizes that
exact format, validates its numeric and residue-count fields, and no longer
labels it as a legacy parser fallback. Short mock/legacy rows remain supported
and visibly identified as legacy format.

## Benchmark impact audit

The public repository review found no change in the shared v7 calculation
engine or the CHD/public entry surfaces among the key files compared with the
frozen `v3.0.1-methods` baseline. The visible post-release work appears to be
benchmark analysis, reporting, documentation, and release structure rather
than FoldX or ISDS calculation logic.

Because local uncommitted work can differ from public GitHub, PR-14 adds:

```bash
comavi audit benchmark-drift /path/to/comavi \
  --baseline v3.0.1-methods \
  --out benchmark_drift_audit
```

The audit separately reports:

- Committed changes from the baseline tag to HEAD.
- Staged changes.
- Unstaged changes.
- Untracked files.
- Shared v7 engine changes.
- CHD/public execution-surface changes.
- Benchmark execution changes.
- Benchmark analysis/result changes.
- V8-only, documentation, and other changes.

Any change under `scripts/comavi_v7/` is a hard review gate. The tool never
modifies the repository.

## Validation boundary

PR-14 does not claim live GPN-Star success until the corrected external runner
passes the immutable sentinel. It also does not claim that public GitHub and the
user's local checkout are identical until the local benchmark-drift audit has
run. All accepted real FoldX BAF evidence is pinned as immutable regression
input with explicit provenance and scientific limitations.
