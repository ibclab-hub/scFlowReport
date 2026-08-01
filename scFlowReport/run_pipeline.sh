#!/usr/bin/env bash

set -euo pipefail

usage() {
  echo "Usage: bash run_pipeline.sh <config.yaml>"
}

if [ "$#" -ne 1 ]; then
  usage
  exit 1
fi

CONFIG_PATH="$1"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
RUN_PIPELINE_R="${SCRIPT_DIR}/run_pipeline.R"

if [ ! -f "${CONFIG_PATH}" ]; then
  echo "[scFlowReport] ERROR: config file not found: ${CONFIG_PATH}" >&2
  exit 1
fi

if [ ! -f "${RUN_PIPELINE_R}" ]; then
  echo "[scFlowReport] ERROR: pipeline entry R script not found: ${RUN_PIPELINE_R}" >&2
  exit 1
fi

if ! command -v Rscript >/dev/null 2>&1; then
  echo "[scFlowReport] ERROR: Rscript is not available in PATH." >&2
  exit 1
fi

TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
LOG_DIR="${SCRIPT_DIR}/results/run_logs"
mkdir -p "${LOG_DIR}"
LOG_FILE="${LOG_DIR}/pipeline_${TIMESTAMP}.log"
WRAPPER_STARTED_EPOCH="$(date +%s)"
WRAPPER_STARTED_AT="$(date '+%Y-%m-%d %H:%M:%S %Z')"

echo "[scFlowReport] Starting wrapper"
echo "[scFlowReport] Config: ${CONFIG_PATH}"
echo "[scFlowReport] Log: ${LOG_FILE}"
echo "[scFlowReport] Wrapper started at: ${WRAPPER_STARTED_AT}"

set +e
Rscript "${RUN_PIPELINE_R}" "${CONFIG_PATH}" 2>&1 | tee "${LOG_FILE}"
PIPELINE_EXIT="${PIPESTATUS[0]}"
set -e

WRAPPER_FINISHED_EPOCH="$(date +%s)"
WRAPPER_FINISHED_AT="$(date '+%Y-%m-%d %H:%M:%S %Z')"
WRAPPER_ELAPSED_SEC="$((WRAPPER_FINISHED_EPOCH - WRAPPER_STARTED_EPOCH))"

if [ "${PIPELINE_EXIT}" -ne 0 ]; then
  echo "[scFlowReport] Wrapper finished at: ${WRAPPER_FINISHED_AT}" >&2
  echo "[scFlowReport] Wrapper elapsed: ${WRAPPER_ELAPSED_SEC}s" >&2
  echo "[scFlowReport] ERROR: pipeline failed with exit code ${PIPELINE_EXIT}" >&2
  echo "[scFlowReport] Check log: ${LOG_FILE}" >&2
  exit "${PIPELINE_EXIT}"
fi

echo "[scFlowReport] Wrapper finished at: ${WRAPPER_FINISHED_AT}"
echo "[scFlowReport] Wrapper elapsed: ${WRAPPER_ELAPSED_SEC}s"
echo "[scFlowReport] Wrapper finished successfully"
echo "[scFlowReport] Log saved to: ${LOG_FILE}"
