#!/bin/bash
# Live GPN-Star + frozen-boundary checkpoint, run from the repository itself.
#
# Replaces the zip-bundle checkpoint runners. Differences that matter:
#   * isolated venv (no --system-site-packages) and COMAVI installed WITH its
#     dependencies, so the result never depends on what the base Python has;
#   * no `set -e`: every step runs, and its stdout, stderr and exit code are
#     recorded, so a failure is reported by name instead of silently aborting;
#   * explicit interpreter choice (COMAVI_PYTHON, else first python3.11+ found).
#
# Sends no user or CHD variants, does not run FoldX, does not modify the repo.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
STAMP="$(date +%Y%m%d_%H%M%S)"
WORK="${COMAVI_CHECKPOINT_ROOT:-$HOME/Documents/COMAVI_checkpoints}/live_gpn_star_$STAMP"
RESULTS="$WORK/results"
LOGS="$WORK/logs"
mkdir -p "$RESULTS" "$LOGS"
: >"$WORK/steps.tsv"

python_bin="${COMAVI_PYTHON:-}"
if [ -z "$python_bin" ]; then
  for candidate in python3.11 python3.12 python3.13 python3.14 python3; do
    path="$(command -v "$candidate" 2>/dev/null || true)"
    if [ -n "$path" ] && "$path" -c 'import sys; raise SystemExit(sys.version_info < (3, 11))' 2>/dev/null; then
      python_bin="$path"
      break
    fi
  done
fi
if [ -z "$python_bin" ]; then
  echo "No Python >= 3.11 found; set COMAVI_PYTHON." >&2
  exit 2
fi

# run_step NAME STDOUT_FILE COMMAND...  (records rc; never aborts the script)
run_step() {
  local name="$1" out="$2"
  shift 2
  "$@" >"$out" 2>"$LOGS/$name.stderr.txt"
  local rc=$?
  printf '%s\t%s\n' "$name" "$rc" >>"$WORK/steps.tsv"
  printf '%-22s rc=%s\n' "$name" "$rc"
  return 0
}

run_step create_venv "$LOGS/create_venv.txt" "$python_bin" -m venv "$WORK/venv"
VPY="$WORK/venv/bin/python"
# Install from an export of the committed HEAD, never from the working tree:
# the check then tests exactly what is committed, and an in-tree setuptools
# build cannot leave build/ or egg-info files in the repository.
mkdir -p "$WORK/source"
run_step export_head "$RESULTS/source_commit.txt" \
  bash -c 'git -C "$1" archive --format=tar HEAD | tar -x -C "$2" && git -C "$1" rev-parse HEAD' _ "$REPO" "$WORK/source"
run_step install_comavi "$LOGS/install_comavi.txt" \
  "$VPY" -m pip install --disable-pip-version-check "$WORK/source[gpn-star]"
run_step pip_freeze "$RESULTS/pip_freeze.txt" "$VPY" -m pip freeze
run_step comavi_version "$RESULTS/comavi_version.txt" "$VPY" -m comavi --version
run_step doctor_live_gpn "$RESULTS/doctor_live_gpn.json" \
  "$VPY" -m comavi doctor --live-gpn-star --json
run_step frozen_guard "$RESULTS/frozen_guard.txt" \
  "$VPY" "$REPO/scripts/verify_frozen_v7_boundary.py" --repo "$REPO"
run_step benchmark_drift "$LOGS/benchmark_drift.json" \
  "$VPY" -m comavi audit benchmark-drift "$REPO" \
  --out "$RESULTS/benchmark_drift" --json

"$VPY" - "$WORK" "$python_bin" <<'PY' >"$RESULTS/checkpoint_summary.json"
import json
import sys
from pathlib import Path

work = Path(sys.argv[1])
steps = dict(
    line.split("\t") for line in (work / "steps.tsv").read_text().splitlines() if line
)
steps = {name: int(rc) for name, rc in steps.items()}
try:
    doctor = json.loads((work / "results" / "doctor_live_gpn.json").read_text())
except (OSError, json.JSONDecodeError):
    doctor = {}
probe = doctor.get("capabilities", {}).get("gpn_star_remote", {}).get("live_probe", {})
score_sets = probe.get("score_sets", []) if isinstance(probe, dict) else []
models = {
    item.get("score_set"): {
        "status": item.get("status"),
        "row_count": item.get("row_count"),
        "position_1based": item.get("position_1based"),
        "failure_reason": item.get("failure_reason"),
    }
    for item in score_sets
    if isinstance(item, dict)
}
gpn_pass = (
    steps.get("doctor_live_gpn") == 0
    and probe.get("status") == "pass"
    and set(models) == {"vertebrate", "mammalian", "primate"}
    and all(m["status"] == "pass" and m["row_count"] == 3 for m in models.values())
)
failed = [name for name, rc in steps.items() if rc != 0]
version = (work / "results" / "comavi_version.txt")
summary = {
    "checkpoint": "COMAVI_live_gpn_star_checkpoint",
    "python": sys.argv[2],
    "comavi_version": version.read_text().strip() if version.is_file() else None,
    "steps": steps,
    "failed_steps": failed,
    "gpn_star_live": "pass" if gpn_pass else "fail",
    "gpn_star_models": models,
    "frozen_guard": "pass" if steps.get("frozen_guard") == 0 else "fail",
    "overall_status": "pass" if gpn_pass and not failed else "fail",
}
print(json.dumps(summary, indent=2, sort_keys=True))
PY

(cd "$WORK" && find results logs steps.tsv -type f -print0 | sort -z | xargs -0 shasum -a 256 >RESULT_SHA256SUMS.txt)
cat "$RESULTS/checkpoint_summary.json"
echo "Checkpoint directory: $WORK"
grep -q '"overall_status": "pass"' "$RESULTS/checkpoint_summary.json"
