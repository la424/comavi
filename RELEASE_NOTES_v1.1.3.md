# COMAVI v1.1.3

CI and editorial patch release on top of `v1.1.2`. **Every scientific output, FoldX 5.1 and MIT ML
energy, figure, and benchmark value is identical to `v1.1.2`.**

## Fixed

- **Release-tag test parity (`tests/v9` & `.github/workflows/verify.yml`):** Tags the `2c0a667`
  `tests/v9/test_release_v1_reproducibility.py` pin sync so the Zenodo-archived release tag passes
  100% of `tests/v8/` (304), `tests/v9/` (99), and `verification/` (51) suites, and adds
  `tags: ["v*"]` under `on: push:` in `.github/workflows/verify.yml` so `verify` runs automatically
  on every release tag as well as `main`.
- **Supporting text precision & clarity (`S3 Text`, `S4 Text`, Fig 2B caption):** Computed exact
  all-row directional agreement fractions in `docs/manuscript/si/build_v14_si_texts.py` so `S3 Text`
  Section 5 and Table C print `85/121 (0.702)` and net all-row drift `−0.0513` without intermediate
  double-rounding (and updated `−0.0513` in `docs/v9/ADR_0025_v14_citation_and_benchmark_rebaseline.md`);
  clarified in the Fig 2B caption that `Interface (12)` combines the 11 interface destabilizers and
  1 interface stabilizer (`SMAD4 I500V`); expanded `Architecture Decision Record (ADR)` on first use
  in `S4 Text` Section 5.
- **Release metadata:** Updated `CITATION.cff`, `README.md`, `S4_Text_builder.py`, and
  `scripts/build_v14_manuscript.py` to `v1.1.3` (leaving `v1.1.2`, `v1.1.1`, `v1.1.0`, `v1.0.2`,
  `v1.0.0`, `v7.7-finalize`, and `research/chd-study` immutable).

## Archives

Software: DOI `10.5281/zenodo.21284083`. Structures, inputs and outputs: DOI `10.5281/zenodo.25200570`.
