#!/bin/bash
set -euo pipefail

LIVE_REPO="${LIVE_REPO:-$HOME/Documents/comavi-isds-release/comavi}"
SMOKE_ROOT="${SMOKE_ROOT:-$HOME/Documents/comavi-isds-release/preflight/chd-isds-public-closeout/foldx-smoke-zic3-mdfi-c297f-v1}"
FOLDX_BIN="${FOLDX_BINARY:-$HOME/mavis_release/foldx/foldx}"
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
if [[ ! -f "$FOLDX_BIN" ]]; then
  echo "FoldX executable not found: $FOLDX_BIN" >&2
  exit 1
fi

{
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
} > "$DEST/foldx/FOLDX_METADATA.txt"

(
  cd "$DEST"
  find . -type f -print0 | sort -z | while IFS= read -r -d '' path; do
    if command -v shasum >/dev/null 2>&1; then
      shasum -a 256 "$path"
    else
      sha256sum "$path"
    fi
  done > SHA256SUMS.txt
)

cat > "$DEST/README.txt" <<'TXT'
This package contains selected current-COMAVI source files, selected files from
an existing successful FoldX smoke run, repository state, FoldX help text, and
checksums. It does not contain the FoldX executable, rotabase.txt, credentials,
or a Git repository history.
TXT

(
  cd "$STAGE"
  zip -qry "$OUT" "$(basename "$DEST")"
)

echo "Created: $OUT"
echo "Upload that ZIP in the COMAVI development conversation."
