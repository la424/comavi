# COMAVI v1.1.1

CI housekeeping patch release on top of `v1.1.0`. **Every scientific output, FoldX 5.1 and MIT ML
energy, figure, and benchmark value is identical to `v1.1.0`.**

## Fixed

- **Release checksum manifests:** Refreshed stale digests in `reference_outputs/isds_v1/SHA256SUMS.txt`
  (`ISDS_v1_evidence_state_tables.json` and `ISDS_v1_rank_grade_overlap.json`) and
  `reference_outputs/stress_tests/SHA256SUMS.txt` so `ISDS-v1 release checks` passes end to end.
- **Manuscript literal audits (`verify.yml`):** Updated `scripts/audit_evidence_claims.py` and
  `scripts/audit_calibration_claims.py` to audit the v14.0 benchmark and evidence-class counts
  strictly from repo-tracked files (`docs/COMAVI_manuscript_current.txt` and
  `submission/COMAVI_v11.0_SI/S1_Text.docx`).
- **Release metadata:** Updated `CITATION.cff`, `README.md`, `S4_Text_builder.py`, and
  `scripts/build_v14_manuscript.py` to `v1.1.1` (leaving `v1.1.0`, `v1.0.2`, `v1.0.0`,
  `v7.7-finalize`, and `research/chd-study` immutable).

## Archives

Software: DOI `10.5281/zenodo.21284083`. Structures, inputs and outputs: DOI `10.5281/zenodo.25200570`.
