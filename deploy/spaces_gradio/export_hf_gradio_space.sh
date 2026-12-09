#!/usr/bin/env bash
# Export a clean, standalone Hugging Face Spaces Gradio + ZeroGPU bundle
# (README.md, app.py, requirements.txt, packages.txt) without duplicating the repository.
#
# Usage:
#   bash deploy/spaces_gradio/export_hf_gradio_space.sh [--out /tmp/comavi-hf-gradio-space] [--ref comavi-v9] [--dry-run]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="/tmp/comavi-hf-gradio-space"
GIT_REF="comavi-v9"
GIT_URL="https://github.com/la424/comavi.git"
DRY_RUN="0"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out)
      OUT_DIR="$2"
      shift 2
      ;;
    --ref)
      GIT_REF="$2"
      shift 2
      ;;
    --repo-url)
      GIT_URL="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN="1"
      shift
      ;;
    -h|--help)
      echo "Usage: $0 [--out DIR] [--ref BRANCH_OR_TAG] [--repo-url URL] [--dry-run]"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

echo "[export_hf_gradio_space] target=${OUT_DIR} ref=${GIT_REF} repo=${GIT_URL} dry_run=${DRY_RUN}"

if [[ "$DRY_RUN" == "1" ]]; then
  echo "[export_hf_gradio_space] DRY RUN — would write:"
  echo "  - ${OUT_DIR}/README.md"
  echo "  - ${OUT_DIR}/app.py"
  echo "  - ${OUT_DIR}/requirements.txt (comavi installed from ${GIT_URL}@${GIT_REF})"
  echo "  - ${OUT_DIR}/packages.txt"
  exit 0
fi

mkdir -p "${OUT_DIR}"
cp "${SCRIPT_DIR}/README.md" "${OUT_DIR}/README.md"
cp "${SCRIPT_DIR}/app.py" "${OUT_DIR}/app.py"
cp "${SCRIPT_DIR}/packages.txt" "${OUT_DIR}/packages.txt"

sed "s|git+https://github.com/la424/comavi.git@comavi-v9|git+${GIT_URL}@${GIT_REF}|g" \
  "${SCRIPT_DIR}/requirements.txt" > "${OUT_DIR}/requirements.txt"

echo "[export_hf_gradio_space] Exported Gradio + ZeroGPU Space bundle to ${OUT_DIR}"
ls -la "${OUT_DIR}"
