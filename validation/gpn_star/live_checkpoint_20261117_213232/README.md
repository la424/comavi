# Live GPN-Star checkpoint, 2026-11-17 21:32 (operator Mac)

Run with `scripts/run_live_gpn_star_checkpoint_macos.sh` at commit `ca4e877`
(8.0.0a16). Python /opt/homebrew/bin/python3.11, Polars 2.1.0, Biopython 1.88.

- vertebrate 21:5,010,065: pass, 3 rows, exact published T>A values
- mammalian 21:5,010,129: pass, 3 rows
- primate 21:5,010,129: pass, 3 rows
- frozen-v7 guard: pass; benchmark drift: no shared-engine, CHD/public or
  benchmark-execution change

This closes the PR-15 external gate. All 20 result files verified against
RESULT_SHA256SUMS.txt; the full result directory remains on the operator machine.

Note: the drift audit reported `working_tree_dirty: true` because this runner
version installed from the working tree and left `build/`. Fixed in the next
commit: the runner now installs from a `git archive` export of HEAD.
