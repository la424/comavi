# COMAVI v1.0.2

The current Paper 1 release, and the version `CITATION.cff` names. It covers v1.0.1 and v1.0.2,
both tagged on 2026-12-14 after v1.0.0. **No FoldX 5.1 benchmark value differs from v1.0.0.** The
frozen v7 baseline (`v7.7-finalize`, commit `7f60a4e`) and everything under `reference_outputs/`
are unchanged, and `scripts/verify_frozen_v7_boundary.py` passes.

The `v1.0.x` series is the public release line for Paper 1. The `comavi` package keeps its own
version (`pyproject.toml`, 9.1.0b2). Development notes for the internal 8.x line live in `docs/v8/`.

## New

- **Web workbench energy cutoff is a slider.** It runs from 1.0 to 3.5 kcal/mol in 0.5 steps, with
  2.5 kcal/mol as the balanced default; the selected value is passed to the multimer run
  configuration. The modes are labelled exploratory (1.0), moderate (1.5–2.0), balanced (2.5), high
  confidence (3.0) and stringent (3.5). The cutoff applies to mechanism calls only; priority scores
  do not depend on it.
- **S5 Fig: cutoff sweep for FoldX 5.1 and the open-source machine-learning predictors.**
  `figures/submission/make_s5_cutoff_sweep.py` reads every value from
  `validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json`, and its `--check`
  rebuilds the figure byte for byte where Arial is installed.
- **Assembled-complex ablation and the 8 variant-level detection disagreements** are appended to
  `ADR0023_uniform2x_summary.json` (`complex_ablation_2_5`, `detection_disagreements_2_5`). The
  builder asserts both against the benchmark's own grading. All earlier keys are byte-identical.
- **S4 Text** gains the ablation paragraph and a variant-level disagreement table (Table C). Its
  tables now run A–G. It states the 3.0 kcal/mol machine-learning bound as an empirical, post hoc
  prediction-interval bound, and records the Zenodo dataset DOI 10.5281/zenodo.25200570.
- **README:** a summary of the machine-learning predictors, gated by `scripts/audit_readme_claims.py`.

## Changed

- **Fig 8** labels read "Pathogenicity" and "ROC AUC". The generator refuses to render internal
  labels.
- **Web workbench:** crystal-structure B-factors are no longer coloured as AlphaFold pLDDT. The
  viewer falls back to chain colouring with a note.
- **Release metadata:** `CITATION.cff` is version 1.0.2. The Hugging Face Space requirements and its
  export script default to `v1.0.2`, and the export script now accepts any `--ref`.
- **`scripts/verify_paper1_reproducibility.py`** now runs 12 checks, including S5 Fig determinism and
  checksums for Fig 1–8 and S1–S5 Fig.

## Repository housekeeping (after the v1.0.2 tag)

These changes are on `main` and in none of the tagged releases. None of them changes a published value.

- Removed the superseded pre-submission figure drafts at the top of `figures/` and their manifest. They
  remain in the history and in every tag.
- The in-repository SI package (`submission/COMAVI_v11.0_SI/`) now ships the current S1–S4 Fig renders.
  The manuscript's embedded Fig 1–7 images were re-embedded from `figures/submission/`; its text is
  unchanged.
- `scripts/verify_figure_specs.py` holds Fig 8 and S5 Fig, which have their own generators, to the same
  file specification. `scripts/verify_no_duplicated_headlines.py` now matches numbers only as whole
  values. The locked ADR-0023 records that restate the frozen FoldX baseline are gated by
  `tests/v9/test_decision_record_baselines.py`.

## Archives

Software: DOI 10.5281/zenodo.21284083. Structures, inputs and outputs: DOI 10.5281/zenodo.25200570.
