#!/usr/bin/env bash

set -euo pipefail

CELL_TYPE="${1:?Usage: bash scripts/run_pyscenic.sh <cell_type> [project_output_dir_or_scenic_root] [n_workers] [subsample]}"
PATH_ARG="${2:-${PWD}/results/demo_project}"
N_WORKERS="${3:-4}"
SUBSAMPLE="${4:-0}"

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PYTHON_RUNNER="${SCRIPT_DIR}/run_pyscenic.py"

if [ -d "${PATH_ARG}/SCENIC_input" ] || [ -d "${PATH_ARG}/SCENIC_output" ]; then
  SCENIC_ROOT="${PATH_ARG}"
  PROJECT_OUTPUT_DIR=""
else
  PROJECT_OUTPUT_DIR="${PATH_ARG}"
  SCENIC_ROOT="${PROJECT_OUTPUT_DIR}/scenic"
fi

INPUT_DIR="${SCENIC_ROOT}/SCENIC_input"
OUTPUT_DIR="${SCENIC_ROOT}/SCENIC_output"
LOG_DIR="${SCENIC_ROOT}/logs"

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"

LOG_FILE="${LOG_DIR}/pyscenic_$(echo "${CELL_TYPE}" | tr '/ ' '__')_$(date +%Y%m%d_%H%M%S).log"
WRAPPER_STARTED_EPOCH="$(date +%s)"
WRAPPER_STARTED_AT="$(date '+%Y-%m-%d %H:%M:%S %Z')"

echo "[scFlowReport] pySCENIC wrapper"
echo "[scFlowReport] cell type: ${CELL_TYPE}"
if [ -n "${PROJECT_OUTPUT_DIR}" ]; then
  echo "[scFlowReport] project output: ${PROJECT_OUTPUT_DIR}"
fi
echo "[scFlowReport] scenic root: ${SCENIC_ROOT}"
echo "[scFlowReport] scenic input: ${INPUT_DIR}"
echo "[scFlowReport] scenic output: ${OUTPUT_DIR}"
echo "[scFlowReport] log: ${LOG_FILE}"
echo "[scFlowReport] wrapper started at: ${WRAPPER_STARTED_AT}"

set +e
if [ -n "${PROJECT_OUTPUT_DIR}" ]; then
  python3 -u "${PYTHON_RUNNER}" \
    --cell-type "${CELL_TYPE}" \
    --project-output-dir "${PROJECT_OUTPUT_DIR}" \
    --n-workers "${N_WORKERS}" \
    --subsample "${SUBSAMPLE}" 2>&1 | tee "${LOG_FILE}"
else
  python3 -u "${PYTHON_RUNNER}" \
    --cell-type "${CELL_TYPE}" \
    --scenic-root-dir "${SCENIC_ROOT}" \
    --n-workers "${N_WORKERS}" \
    --subsample "${SUBSAMPLE}" 2>&1 | tee "${LOG_FILE}"
fi
PIPE_EXIT="${PIPESTATUS[0]}"
set -e

WRAPPER_FINISHED_EPOCH="$(date +%s)"
WRAPPER_FINISHED_AT="$(date '+%Y-%m-%d %H:%M:%S %Z')"
WRAPPER_ELAPSED_SEC="$((WRAPPER_FINISHED_EPOCH - WRAPPER_STARTED_EPOCH))"

if [ "${PIPE_EXIT}" -ne 0 ]; then
  echo "[scFlowReport] wrapper finished at: ${WRAPPER_FINISHED_AT}" >&2
  echo "[scFlowReport] wrapper elapsed: ${WRAPPER_ELAPSED_SEC}s" >&2
  echo "[scFlowReport] ERROR: pySCENIC failed for ${CELL_TYPE}" >&2
  echo "[scFlowReport] Check log: ${LOG_FILE}" >&2
  exit "${PIPE_EXIT}"
fi

echo "[scFlowReport] wrapper finished at: ${WRAPPER_FINISHED_AT}"
echo "[scFlowReport] wrapper elapsed: ${WRAPPER_ELAPSED_SEC}s"
echo "[scFlowReport] pySCENIC completed for ${CELL_TYPE}"
