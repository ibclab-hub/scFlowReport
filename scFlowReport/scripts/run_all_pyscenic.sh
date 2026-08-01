#!/usr/bin/env bash

set -euo pipefail

# Backward-compatible alias for the in-container batch runner.
# Keep this filename for existing notes/commands, but route the real logic
# through a name that makes the execution layer explicit.

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
TARGET_SCRIPT="${SCRIPT_DIR}/pyscenic_batch_in_container.sh"

if [ ! -f "${TARGET_SCRIPT}" ]; then
  echo "[scFlowReport] ERROR: target script not found: ${TARGET_SCRIPT}" >&2
  exit 1
fi

exec bash "${TARGET_SCRIPT}" "$@"
