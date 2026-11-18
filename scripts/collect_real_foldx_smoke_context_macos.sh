#!/bin/bash
set -euo pipefail

LIVE_REPO="${LIVE_REPO:-$HOME/Documents/comavi-isds-release/comavi}"
DEFAULT_SMOKE_PARENT="$HOME/Documents/comavi-isds-release/preflight"
DEFAULT_SMOKE_ROOT="$DEFAULT_SMOKE_PARENT/chd-isds-public-closeout"
DEFAULT_SMOKE_ROOT="$DEFAULT_SMOKE_ROOT/foldx-smoke-zic3-mdfi-c297f-v1"
SMOKE_ROOT="${SMOKE_ROOT:-$DEFAULT_SMOKE_ROOT}"
FALLBACK_FOLDX="${FOLDX_BINARY:-$HOME/mavis_release/foldx/foldx}"
STAMP="$(date +%Y%m%d_%H%M%S)"
STAGE="$(mktemp -d)"
OUT="$HOME/Desktop/comavi_real_foldx_smoke_context_${STAMP}.zip"
DEST="$STAGE/comavi_real_foldx_smoke_context"
mkdir -p "$DEST/repository" "$DEST/smoke" "$DEST/foldx"
trap 'rm -rf "$STAGE"' EXIT

if [[ ! -d "$LIVE_REPO" ]]; then
  echo "Current COMAVI repository not found: $LIVE_REPO" >&2
  exit 1
fi
if [[ ! -d "$SMOKE_ROOT" ]]; then
  echo "Existing FoldX smoke directory not found: $SMOKE_ROOT" >&2
  exit 1
fi

RUN_LOG="$SMOKE_ROOT/run.log"
DECLARED_FOLDX=""
if [[ -f "$RUN_LOG" ]]; then
  DECLARED_FOLDX="$(python3 - "$RUN_LOG" <<'PY'
import pathlib
import shlex
import sys

text = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8", errors="replace")
for line in text.splitlines():
    try:
        tokens = shlex.split(line)
    except ValueError:
        continue
    for index, token in enumerate(tokens):
        if token == "--foldx" and index + 1 < len(tokens):
            print(tokens[index + 1])
            raise SystemExit(0)
        if token.startswith("--foldx="):
            print(token.split("=", 1)[1])
            raise SystemExit(0)
PY
)"
fi

FOLDX_BIN=""
FOLDX_DISCOVERY="unresolved"
if [[ -n "$DECLARED_FOLDX" && -f "$DECLARED_FOLDX" ]]; then
  FOLDX_BIN="$DECLARED_FOLDX"
  FOLDX_DISCOVERY="captured_run_command"
elif [[ -f "$FALLBACK_FOLDX" ]]; then
  FOLDX_BIN="$FALLBACK_FOLDX"
  FOLDX_DISCOVERY="fallback_candidate"
fi

{
  echo "Collector schema: comavi_real_foldx_smoke_context_v2"
  echo "Captured UTC: $(date -u +'%Y-%m-%dT%H:%M:%SZ')"
  echo "Live repository basename: $(basename "$LIVE_REPO")"
  echo "Smoke directory basename: $(basename "$SMOKE_ROOT")"
  echo
  echo "[repository state]"
  git -C "$LIVE_REPO" status --short --branch 2>&1 || true
  git -C "$LIVE_REPO" rev-parse HEAD 2>&1 || true
  git -C "$LIVE_REPO" log -n 5 --oneline 2>&1 || true
} > "$DEST/repository/REPO_STATE.txt"

for relative in \
  scripts/comavi_v7/foldx_runner.py \
  scripts/comavi_v7/config.py \
  scripts/comavi_v7/config_io.py \
  requirements.txt; do
  source_file="$LIVE_REPO/$relative"
  if [[ -f "$source_file" ]]; then
    mkdir -p "$DEST/repository/$(dirname "$relative")"
    cp "$source_file" "$DEST/repository/$relative"
  fi
done

while IFS= read -r -d '' source_file; do
  relative="${source_file#"$SMOKE_ROOT"/}"
  base_name="$(basename "$source_file")"
  case "$base_name" in
    rotabase.txt|.env|.env.*|*.pem|*.key|*.p12|*.pfx)
      continue
      ;;
  esac
  case "$source_file" in
    *.pdb|*.fxout|*.txt|*.csv|*.json|*.yaml|*.yml|*.md|*.log|*.sh|*.py)
      size="$(stat -f%z "$source_file" 2>/dev/null || stat -c%s "$source_file")"
      if [[ "$size" -le 25000000 ]]; then
        mkdir -p "$DEST/smoke/$(dirname "$relative")"
        cp "$source_file" "$DEST/smoke/$relative"
      fi
      ;;
  esac
done < <(find "$SMOKE_ROOT" -type f -print0)

{
  echo "Collector schema: comavi_real_foldx_smoke_context_v2"
  echo "Run-declared FoldX path: ${DECLARED_FOLDX:-not recovered}"
  echo "Metadata source: $FOLDX_DISCOVERY"
  if [[ -n "$FOLDX_BIN" ]]; then
    echo "Metadata FoldX path: $FOLDX_BIN"
    echo
    echo "FoldX file type:"
    file "$FOLDX_BIN"
    echo
    echo "FoldX SHA-256:"
    if command -v shasum >/dev/null 2>&1; then
      shasum -a 256 "$FOLDX_BIN"
    else
      sha256sum "$FOLDX_BIN"
    fi
    echo
    echo "FoldX help:"
    "$FOLDX_BIN" --help 2>&1 || true
  else
    echo "Metadata FoldX path: not found"
  fi
} > "$DEST/foldx/FOLDX_METADATA.txt"

cat > "$DEST/README.txt" <<'TXT'
This package contains selected current-COMAVI source files, selected files from
an existing successful FoldX smoke run, repository state, FoldX help text, and
checksums. Collector v2 prefers the executable path recorded by the captured
run and identifies any fallback candidate explicitly. It does not contain the
FoldX executable, rotabase.txt, credentials, or Git repository history.
TXT

(
  cd "$DEST"
  find . -type f ! -name SHA256SUMS.txt -print0 | sort -z |
    while IFS= read -r -d '' path; do
      if command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$path"
      else
        sha256sum "$path"
      fi
    done > SHA256SUMS.txt
)

(
  cd "$STAGE"
  zip -qry "$OUT" "$(basename "$DEST")"
)

echo "Created: $OUT"
echo "Upload that ZIP in the COMAVI development conversation."
