# PR-16 review: Git integration, guard rebaseline, and checkpoint robustness

## Integration into Git

PR-00 to PR-15 previously existed only as delivered patches. They are now
commits on branch `comavi-v8` (from `v7.7-finalize` at `7f60a4e`), one commit
per patch. Each commit message carries a `Patch-SHA256` trailer. Two defects
surfaced during integration:

1. **Legacy ignore rules dropped 124 of 346 v8 files.** The v7 `.gitignore`
   rules `foldx`, `**/structures/` and `*.fxout` excluded the whole
   `src/comavi/foldx` and `src/comavi/structures` packages, the real FoldX
   regression fixtures, and validation evidence. A plain `git apply` followed
   by `git commit` would have produced a package without its FoldX engine.
   Path-scoped re-include rules now track these files. The FoldX binary,
   `rotabase.txt`, run outputs and AlphaFold structures remain ignored,
   including inside the re-included directories.
2. **PR-14 did not apply on top of the shipped PR-13.** Two README edits from
   the PR-13 working tree (item 53 and revised next-tranche item 3) were never
   included in the PR-13 patch. They are restored in a separate commit, after
   which PR-14 and PR-15 apply with no fuzz.

Verification: every one of the 346 reviewed files is tracked, and its Git blob
equals the reviewed `repo_additions` file. There are no deletions and no
protected-path changes. A wheel built from a fresh clone has the same module
list as the delivered 8.0.0a15 wheel.

## Frozen-v7 guard (ADR 0019)

The guard failed on the pristine `v7.7-finalize` checkout because 54
protected paths had intentionally changed since `v3.0.1-methods`. The drift
audit had cleared those changes. The guard is now pinned to the full commit
`7f60a4e` and fails closed unless the named drift-gate evidence certifies
exactly that commit with no shared-engine, CHD/public or benchmark-execution
change.

## Checkpoint robustness

The PR-15 bundle checkpoint stopped at `comavi --version`. It had installed
the wheel with `--no-deps` into a `--system-site-packages` venv, and
`python3` resolved to an interpreter without Biopython. Under `set -e` the
run then ended without reaching the GPN-Star test.
`scripts/run_live_gpn_star_checkpoint_macos.sh` replaces that pattern. It
uses an isolated venv, installs COMAVI from the repository with its
dependencies, and records every step's exit code. Static regression tests:
`tests/v8/test_checkpoint_runner.py`.

## Test invocation

`[tool.pytest.ini_options] pythonpath = ["."]` lets bare `pytest tests/v8`
and safe-path interpreters (`PYTHONSAFEPATH=1`, `python -P`) import the
repository-level `studies` package. `python -m pytest` and the CI
`unittest discover` command already worked in a normal shell.

## Scientific boundary

Unchanged. No ISDS-v1, frozen benchmark, or mutant protein-DNA energy change.
