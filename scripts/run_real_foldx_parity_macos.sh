#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
WHEEL="${COMAVI_PARITY_WHEEL:-$SCRIPT_DIR/artifacts/comavi-8.0.0a8-py3-none-any.whl}"
if [ -n "${COMAVI_PARITY_FIXTURE:-}" ]; then
    FIXTURE="$COMAVI_PARITY_FIXTURE"
elif [ -d "$SCRIPT_DIR/validation/zic3_foldx_parity_fixture" ]; then
    FIXTURE="$SCRIPT_DIR/validation/zic3_foldx_parity_fixture"
else
    FIXTURE="$SCRIPT_DIR/../validation/foldx/zic3_c297f_runtime_parity"
fi
OUTPUT_ROOT="${COMAVI_PARITY_OUTPUT_ROOT:-$HOME/Desktop}"
REPEATS="${COMAVI_PARITY_REPEATS:-2}"
EXPECTED_TOLERANCE="${COMAVI_PARITY_EXPECTED_TOLERANCE:-0.001}"
REPEAT_TOLERANCE="${COMAVI_PARITY_REPEAT_TOLERANCE:-0.001}"
TIMEOUT="${COMAVI_PARITY_TIMEOUT:-1800}"

usage() {
    cat <<'EOF'
Usage: run_real_foldx_parity_macos.sh [--binary /path/to/foldx] ...

Without --binary, the runner checks FOLDX_BINARY and the two FoldX locations
previously observed on Luke's Mac. Distinct candidates are deduplicated by
SHA-256 and tested separately. The executable and rotabase are never copied.
EOF
}

explicit_candidates=()
while [ "$#" -gt 0 ]; do
    case "$1" in
        --binary)
            if [ "$#" -lt 2 ]; then
                echo "--binary requires a path" >&2
                exit 2
            fi
            explicit_candidates+=("$2")
            shift 2
            ;;
        --help|-h)
            usage
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if [ ! -f "$WHEEL" ]; then
    echo "Missing COMAVI wheel: $WHEEL" >&2
    echo "Run this script from the extracted PR-08 parity-runner package." >&2
    exit 2
fi
if [ ! -d "$FIXTURE" ] || [ ! -f "$FIXTURE/FIXTURE_PROVENANCE.json" ]; then
    echo "Missing parity fixture: $FIXTURE" >&2
    exit 2
fi
mkdir -p "$OUTPUT_ROOT"

candidates=()
if [ "${#explicit_candidates[@]}" -gt 0 ]; then
    candidates+=("${explicit_candidates[@]}")
else
    if [ -n "${FOLDX_BINARY:-}" ]; then
        candidates+=("$FOLDX_BINARY")
    fi
    candidates+=(
        "$HOME/Downloads/foldx5_Mac_0/foldx_20270131"
        "$HOME/mavis_release/foldx/foldx"
    )
fi

sha256_file() {
    if command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$1" | awk '{print $1}'
    elif command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    else
        python3 - "$1" <<'PY'
import hashlib
import pathlib
import sys
path = pathlib.Path(sys.argv[1])
digest = hashlib.sha256()
with path.open("rb") as handle:
    for block in iter(lambda: handle.read(1024 * 1024), b""):
        digest.update(block)
print(digest.hexdigest())
PY
    fi
}

resolved=()
resolved_hashes=()
for candidate in "${candidates[@]}"; do
    [ -n "$candidate" ] || continue
    if [ ! -f "$candidate" ]; then
        continue
    fi
    if [ ! -x "$candidate" ]; then
        echo "Skipping non-executable FoldX candidate: $candidate" >&2
        continue
    fi
    digest="$(sha256_file "$candidate")"
    duplicate=0
    for prior in "${resolved_hashes[@]:-}"; do
        if [ "$digest" = "$prior" ]; then
            duplicate=1
            break
        fi
    done
    if [ "$duplicate" -eq 0 ]; then
        resolved+=("$candidate")
        resolved_hashes+=("$digest")
    fi
done

if [ "${#resolved[@]}" -eq 0 ]; then
    echo "No executable FoldX candidate was found." >&2
    echo "Supply one explicitly:" >&2
    echo "  bash $0 --binary /path/to/foldx" >&2
    exit 2
fi

python_candidate="${COMAVI_PARITY_PYTHON:-}"
if [ -z "$python_candidate" ]; then
    for candidate in \
        "$HOME/Documents/comavi-isds-release/comavi/.venv/bin/python" \
        "$(command -v python3.11 2>/dev/null || true)" \
        "$(command -v python3 2>/dev/null || true)"; do
        if [ -n "$candidate" ] && [ -x "$candidate" ]; then
            if "$candidate" - <<'PY' >/dev/null 2>&1
import sys
raise SystemExit(0 if sys.version_info >= (3, 11) else 1)
PY
            then
                python_candidate="$candidate"
                break
            fi
        fi
    done
fi
if [ -z "$python_candidate" ] || [ ! -x "$python_candidate" ]; then
    echo "Python 3.11 or newer was not found." >&2
    exit 2
fi

stamp="$(date +%Y%m%d_%H%M%S)"
work="$(mktemp -d "${TMPDIR:-/tmp}/comavi-v8-foldx-parity.XXXXXX")"
trap 'rm -rf "$work"' EXIT
site_dir="$work/site-packages"
mkdir -p "$site_dir"
"$python_candidate" -m pip install \
    --disable-pip-version-check \
    --no-deps \
    --target "$site_dir" \
    "$WHEEL" >"$work/pip_install.log" 2>&1

if ! "$python_candidate" - <<'PYBIO' >/dev/null 2>&1
import Bio
PYBIO
then
    if ! "$python_candidate" -m pip install \
        --disable-pip-version-check \
        --target "$site_dir" \
        "biopython>=1.83,<2" >>"$work/pip_install.log" 2>&1; then
        echo "Biopython was unavailable and could not be installed." >&2
        echo "Activate the environment used for COMAVI, or set COMAVI_PARITY_PYTHON." >&2
        exit 2
    fi
fi

comavi_python() {
    PYTHONPATH="$site_dir${PYTHONPATH:+:$PYTHONPATH}" \
        "$python_candidate" -m comavi "$@"
}

package="$work/comavi_v8_foldx_parity_${stamp}"
mkdir -p "$package/attestations"
cp "$work/pip_install.log" "$package/pip_install.log"

cat > "$package/RUN_CONTEXT.json" <<EOF
{
  "captured_utc": "$(date -u +'%Y-%m-%dT%H:%M:%SZ')",
  "host_uname": "$(uname -a | sed 's/"/\\"/g')",
  "python_executable_name": "$(basename "$python_candidate")",
  "repeats": $REPEATS,
  "expected_tolerance": $EXPECTED_TOLERANCE,
  "repeat_tolerance": $REPEAT_TOLERANCE,
  "foldx_candidate_count": ${#resolved[@]}
}
EOF

candidate_index=0
for binary in "${resolved[@]}"; do
    candidate_index=$((candidate_index + 1))
    digest="$(sha256_file "$binary")"
    label="candidate_$(printf '%02d' "$candidate_index")_${digest:0:12}"
    destination="$package/attestations/$label"
    mkdir -p "$destination"
    {
        echo "binary_name=$(basename "$binary")"
        echo "binary_sha256=$digest"
        echo "file_description=$(file -b "$binary" 2>/dev/null || true)"
    } > "$destination/CANDIDATE_METADATA.txt"

    set +e
    comavi_python foldx attest-protein-runtime \
        --fixture "$FIXTURE" \
        --binary "$binary" \
        --repeats "$REPEATS" \
        --expected-tolerance "$EXPECTED_TOLERANCE" \
        --repeat-tolerance "$REPEAT_TOLERANCE" \
        --timeout "$TIMEOUT" \
        --out "$destination/attestation" \
        --allow-review \
        --json \
        > "$destination/cli_summary.json" \
        2> "$destination/cli_stderr.txt"
    return_code=$?
    set -e
    echo "$return_code" > "$destination/cli_return_code.txt"

done

PYTHONPATH="$site_dir${PYTHONPATH:+:$PYTHONPATH}" \
    "$python_candidate" - "$package" <<'PY'
from __future__ import annotations

import hashlib
import json
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
rows = []
for directory in sorted((root / "attestations").iterdir()):
    if not directory.is_dir():
        continue
    metadata = {}
    for line in (directory / "CANDIDATE_METADATA.txt").read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            metadata[key] = value
    summary_path = directory / "attestation" / "foldx_runtime_attestation_summary.json"
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text())
    else:
        summary = {
            "status": "fail",
            "fresh_execution_observed": False,
            "runtime_execution_attested": False,
            "historical_parity_established": False,
            "scientifically_validated": False,
            "metrics": {},
        }
    rows.append(
        {
            "candidate_label": directory.name,
            "binary_name": metadata.get("binary_name"),
            "binary_sha256": metadata.get("binary_sha256"),
            "file_description": metadata.get("file_description"),
            "cli_return_code": int((directory / "cli_return_code.txt").read_text()),
            **summary,
        }
    )

statuses = [row.get("status") for row in rows]
if "pass" in statuses:
    overall = "pass"
elif "review_required" in statuses:
    overall = "review_required"
else:
    overall = "fail"
report = {
    "scope": "comavi_v8_foldx_macos_parity_runner_v1",
    "overall_status": overall,
    "candidate_count": len(rows),
    "candidates": rows,
    "scientifically_validated": False,
    "dna_execution_attested": False,
}
(root / "PARITY_RUNNER_REPORT.json").write_text(
    json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
)

lines = [
    "# COMAVI v8 real FoldX parity run",
    "",
    f"- Overall status: **{overall}**",
    f"- Distinct FoldX candidates tested: {len(rows)}",
    "- Scientifically validated: **False**",
    "- DNA execution attested: **False**",
    "",
    "| Candidate | SHA-256 | Status | Fresh execution | Historical parity |",
    "|---|---|---|---|---|",
]
for row in rows:
    lines.append(
        f"| {row['binary_name']} | `{row['binary_sha256']}` | "
        f"{row['status']} | {row['fresh_execution_observed']} | "
        f"{row['historical_parity_established']} |"
    )
lines.extend(
    [
        "",
        "Passing establishes runtime execution parity for the exact binary and fixture only.",
        "It does not independently validate FoldX energetics or any DNA-aware calculation.",
        "",
    ]
)
(root / "README.md").write_text("\n".join(lines))

hashes = {}
for path in sorted(root.rglob("*")):
    if not path.is_file() or path.name == "SHA256SUMS.txt":
        continue
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    hashes[path.relative_to(root).as_posix()] = digest
(root / "SHA256SUMS.txt").write_text(
    "".join(f"{digest}  {name}\n" for name, digest in hashes.items())
)
PY

archive="$OUTPUT_ROOT/$(basename "$package").zip"
(
    cd "$(dirname "$package")"
    zip -qry "$archive" "$(basename "$package")"
)

echo
echo "COMAVI v8 FoldX parity package created:"
echo "$archive"
echo
echo "Upload that ZIP to the COMAVI development conversation."
