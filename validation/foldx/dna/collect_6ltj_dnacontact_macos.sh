#!/usr/bin/env bash
set -euo pipefail

PDB_PATH="${1:-}"
FOLDX_BIN="${2:-${FOLDX_BINARY:-}}"
DEFAULT_VIEW_SHA="afdca9d9050ec97e0ce3c007bfb2dc27c3ba9ffc3bc04df1c96c7b7cd328a25a"
DEFAULT_FOLDX_SHA="f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50"
EXPECTED_VIEW_SHA="${COMAVI_EXPECTED_VIEW_SHA256:-$DEFAULT_VIEW_SHA}"
EXPECTED_FOLDX_SHA="${COMAVI_EXPECTED_FOLDX_SHA256:-$DEFAULT_FOLDX_SHA}"

if [[ -z "$PDB_PATH" || ! -f "$PDB_PATH" ]]; then
  echo "Usage: $0 /path/to/prepared_view.pdb [/path/to/foldx]" >&2
  exit 2
fi
if [[ -z "$FOLDX_BIN" ]]; then
  for candidate in \
    "$HOME/Downloads/foldx5_Mac_0/foldx_20270131" \
    "$HOME/mavis_release/foldx/foldx"
  do
    if [[ -f "$candidate" && -x "$candidate" ]]; then
      FOLDX_BIN="$candidate"
      break
    fi
  done
fi
if [[ -z "$FOLDX_BIN" || ! -f "$FOLDX_BIN" || ! -x "$FOLDX_BIN" ]]; then
  echo "A readable executable FoldX binary was not found." >&2
  exit 2
fi

sha256_file() {
  if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "$1" | awk '{print $1}'
  else
    sha256sum "$1" | awk '{print $1}'
  fi
}

VIEW_SHA="$(sha256_file "$PDB_PATH")"
FOLDX_SHA="$(sha256_file "$FOLDX_BIN")"
if [[ "$VIEW_SHA" != "$EXPECTED_VIEW_SHA" ]]; then
  echo "Prepared 6LTJ view SHA-256 mismatch." >&2
  echo "Observed: $VIEW_SHA" >&2
  echo "Expected: $EXPECTED_VIEW_SHA" >&2
  exit 3
fi
if [[ "$FOLDX_SHA" != "$EXPECTED_FOLDX_SHA" ]]; then
  echo "FoldX executable SHA-256 mismatch." >&2
  echo "Observed: $FOLDX_SHA" >&2
  echo "Expected: $EXPECTED_FOLDX_SHA" >&2
  exit 3
fi

STAMP="$(date +%Y%m%d_%H%M%S)"
OUT_ROOT="${COMAVI_DNACONTACT_OUTPUT_ROOT:-$HOME/Desktop/comavi_6ltj_dnacontact_capture_$STAMP}"
if [[ -e "$OUT_ROOT" || -e "$OUT_ROOT.zip" ]]; then
  echo "Output path already exists: $OUT_ROOT" >&2
  exit 3
fi
mkdir -p "$OUT_ROOT"

run_foldx() {
  local label="$1"
  local work_dir="$2"
  shift 2
  mkdir -p "$work_dir"
  printf '%q ' "$FOLDX_BIN" "$@" > "$work_dir/command.sh.txt"
  printf '\n' >> "$work_dir/command.sh.txt"
  set +e
  (
    cd "$work_dir"
    "$FOLDX_BIN" "$@"
  ) > "$work_dir/stdout.txt" 2> "$work_dir/stderr.txt"
  local rc=$?
  set -e
  printf '%s\n' "$rc" > "$work_dir/return_code.txt"
  printf '%s\n' "$label" > "$work_dir/run_label.txt"
}

RAW_DIR="$OUT_ROOT/raw_dnacontact"
mkdir -p "$RAW_DIR"
cp "$PDB_PATH" "$RAW_DIR/prepared_view.pdb"
run_foldx \
  "raw_prepared_view_dnacontact" \
  "$RAW_DIR" \
  --command=DNAContact \
  --pdb=prepared_view.pdb

REPAIR_DIR="$OUT_ROOT/repair"
mkdir -p "$REPAIR_DIR"
cp "$PDB_PATH" "$REPAIR_DIR/prepared_view.pdb"
run_foldx \
  "repair_prepared_view" \
  "$REPAIR_DIR" \
  --command=RepairPDB \
  --pdb=prepared_view.pdb \
  --temperature=298 \
  --pH=7 \
  --ionStrength=0.05 \
  --water=-IGNORE

REPAIRED_PDB=""
while IFS= read -r candidate; do
  if [[ "$(basename "$candidate")" != "prepared_view.pdb" ]]; then
    if [[ -n "$REPAIRED_PDB" ]]; then
      echo "Multiple repaired PDB candidates were produced." \
        > "$REPAIR_DIR/repaired_discovery_error.txt"
      REPAIRED_PDB=""
      break
    fi
    REPAIRED_PDB="$candidate"
  fi
done < <(
  find "$REPAIR_DIR" -maxdepth 1 -type f \
    \( -iname '*repair*.pdb' -o -iname '*repaired*.pdb' \) \
    -print | sort
)

if [[ -n "$REPAIRED_PDB" ]]; then
  REPAIRED_DIR="$OUT_ROOT/repaired_dnacontact"
  mkdir -p "$REPAIRED_DIR"
  cp "$REPAIRED_PDB" "$REPAIRED_DIR/repaired_view.pdb"
  run_foldx \
    "repaired_view_dnacontact" \
    "$REPAIRED_DIR" \
    --command=DNAContact \
    --pdb=repaired_view.pdb
else
  printf '%s\n' "No unique repaired PDB was discovered; repaired DNAContact was not run." \
    > "$OUT_ROOT/repaired_dnacontact_not_run.txt"
fi

python3 - "$OUT_ROOT" "$PDB_PATH" "$VIEW_SHA" "$FOLDX_BIN" "$FOLDX_SHA" <<'PY'
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

root = Path(sys.argv[1])
record = {
    "capture_scope": "comavi_6ltj_dnacontact_output_capture_v1",
    "captured_utc": datetime.now(timezone.utc).isoformat(),
    "input_view": {
        "file_name": Path(sys.argv[2]).name,
        "sha256": sys.argv[3],
    },
    "foldx": {
        "binary_name": Path(sys.argv[4]).name,
        "sha256": sys.argv[5],
    },
    "host": {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
    },
    "scientific_contract": {
        "output_capture_only": True,
        "contacts_interpreted": False,
        "dna_energetics_estimated": False,
        "complex_with_dna_executed": False,
        "isds_v1_modified": False,
    },
}
(root / "CAPTURE_CONTEXT.json").write_text(
    json.dumps(record, indent=2, sort_keys=True) + "\n",
    encoding="utf-8",
)
PY

find "$OUT_ROOT" -type f -name 'rotabase.txt' -print0 | while IFS= read -r -d '' rotabase; do
  {
    echo "path_within_capture=${rotabase#$OUT_ROOT/}"
    echo "sha256=$(sha256_file "$rotabase")"
    echo "bytes=$(wc -c < "$rotabase" | tr -d ' ')"
  } >> "$OUT_ROOT/rotabase_metadata.txt"
  rm -f "$rotabase"
done

(
  cd "$OUT_ROOT"
  find . -type f ! -name SHA256SUMS.txt -print0 \
    | sort -z \
    | xargs -0 shasum -a 256 > SHA256SUMS.txt
)

ARCHIVE="$OUT_ROOT.zip"
(
  cd "$(dirname "$OUT_ROOT")"
  zip -qry "$ARCHIVE" "$(basename "$OUT_ROOT")"
)

echo "Created DNAContact capture:"
echo "$ARCHIVE"
