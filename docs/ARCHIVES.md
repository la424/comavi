# Historical archives and companion studies

The `v1.0.x` releases of this repository (latest `v1.0.2`; first `v1.0.0`) cover **Paper 1** (the COMAVI
structural-disruption benchmark and the open MIT ML engines). Two read-only
references preserve everything that was intentionally left out of it.

| Ref | Kind | What it preserves |
| --- | --- | --- |
| `v7.7-finalize` (`7f60a4e`) | branch, also on `origin` | The original frozen FoldX 5.1 baseline. It is the immutable archive of the v7 benchmark scorer, inputs and canonical outputs. Nothing in this release rewrites it. |
| `research/chd-study` / tag `chd-study-archive` (`126f04e`) | branch + annotated tag | The CHD application study (Paper 2): `inputs/chd/`, the CHD runners (`scripts/run_chd*.py`, `scripts/prepare_chd_input.py`, `scripts/comavi_v7/build_chd_config.py`), `configs/chd_systems.yaml`, `reference_outputs/chd_*`, the CHD verification tests, and the BAF/6LTJ pilot in `studies/baf_chd/`. The CHD inputs there include the AlphaMissense transposed-row fix (`3da920b`). |

## How the release stays tied to the frozen baseline

`scripts/verify_frozen_v7_boundary.py` still compares every protected Paper 1
path (`scripts/comavi_v7/`, the benchmark inputs and `reference_outputs/`)
against `7f60a4e` and fails on any modification or addition. Its manifest,
`docs/v8/frozen_v7_paths.json`, lists the archived CHD paths under
`archived_deletions`: those paths may be *absent* from this release, but only
if they are present on `chd-study-archive`.

`scripts/verify_paper1_reproducibility.py` runs that guard together with the
rest of the Paper 1 verification in one offline command.

## Restoring the CHD study

```bash
git checkout research/chd-study      # or: git checkout chd-study-archive
```
