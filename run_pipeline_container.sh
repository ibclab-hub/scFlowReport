#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash run_pipeline_container.sh <config.yaml>

Optional environment variables
  SCFLOWREPORT_R_ANALYSIS_IMAGE   Docker image name for the r-analysis container
                                  default: r-analysis:v3

Notes
  - This wrapper always runs the main pipeline with /opt/conda/envs/r-analysis/bin/Rscript.
  - The repository root is mounted read-write so pipeline outputs and local code changes are visible.
EOF
}

CONFIG_PATH="${1:-}"
if [ -z "${CONFIG_PATH}" ]; then
  usage >&2
  exit 1
fi

R_ANALYSIS_IMAGE="${SCFLOWREPORT_R_ANALYSIS_IMAGE:-nayoungpark/r-analysis:v3}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="${SCRIPT_DIR}"
CONFIG_DIR="$(cd "$(dirname "${CONFIG_PATH}")" && pwd)"
CONFIG_BASENAME="$(basename "${CONFIG_PATH}")"
CONTAINER_REPO_ROOT="/scFlowReport"
CONTAINER_CONFIG_DIR="/opt/scflowreport_config"
CONTAINER_CONFIG_PATH="${CONTAINER_CONFIG_DIR}/${CONFIG_BASENAME}"
R_ANALYSIS_RSCRIPT="/opt/conda/envs/r-analysis/bin/Rscript"
CONTAINER_PIPELINE_R="${CONTAINER_REPO_ROOT}/run_pipeline.R"
OPTIONAL_OUTPUT_HOST_DIR="${SCFLOWREPORT_MOUNT_OUTPUT_HOST_DIR:-}"
OPTIONAL_OUTPUT_CONTAINER_DIR="${SCFLOWREPORT_MOUNT_OUTPUT_CONTAINER_DIR:-/opt/scflowreport_output}"
OPTIONAL_INPUT_HOST_DIR="${SCFLOWREPORT_MOUNT_INPUT_HOST_DIR:-}"
OPTIONAL_INPUT_CONTAINER_DIR="${SCFLOWREPORT_MOUNT_INPUT_CONTAINER_DIR:-/opt/scflowreport_input}"

if [ ! -f "${CONFIG_DIR}/${CONFIG_BASENAME}" ]; then
  echo "[scFlowReport] ERROR: config file not found: ${CONFIG_DIR}/${CONFIG_BASENAME}" >&2
  exit 1
fi

echo "[scFlowReport] Launching r-analysis container"
echo "[scFlowReport] repo root: ${REPO_ROOT}"
echo "[scFlowReport] config: ${CONFIG_DIR}/${CONFIG_BASENAME}"
echo "[scFlowReport] image: ${R_ANALYSIS_IMAGE}"

DOCKER_ARGS=(
  --rm
  -v "${REPO_ROOT}:${CONTAINER_REPO_ROOT}"
  -v "${CONFIG_DIR}:${CONTAINER_CONFIG_DIR}:ro"
  -w "${CONTAINER_REPO_ROOT}"
)

if [ -n "${OPTIONAL_OUTPUT_HOST_DIR}" ]; then
  DOCKER_ARGS+=(-v "${OPTIONAL_OUTPUT_HOST_DIR}:${OPTIONAL_OUTPUT_CONTAINER_DIR}")
  echo "[scFlowReport] extra output mount: ${OPTIONAL_OUTPUT_HOST_DIR} -> ${OPTIONAL_OUTPUT_CONTAINER_DIR}"
fi

if [ -n "${OPTIONAL_INPUT_HOST_DIR}" ]; then
  DOCKER_ARGS+=(-v "${OPTIONAL_INPUT_HOST_DIR}:${OPTIONAL_INPUT_CONTAINER_DIR}:ro")
  echo "[scFlowReport] extra input mount: ${OPTIONAL_INPUT_HOST_DIR} -> ${OPTIONAL_INPUT_CONTAINER_DIR}"
fi

source "${SCRIPT_DIR}/scripts/docker_memtrack.sh"

export CONTAINER_NAME="scflowreport_pass_$(date +%s)_$$"
MEMLOG_DIR="${SCFLOWREPORT_MEMLOG_DIR:-${SCRIPT_DIR}/memlogs}"

run_with_memtrack "r_analysis_pass" "${MEMLOG_DIR}" \
  docker run --name "${CONTAINER_NAME}" "${DOCKER_ARGS[@]}" \
  "${R_ANALYSIS_IMAGE}" \
  bash -lc "
    set -euo pipefail
    if [ ! -f '${CONTAINER_PIPELINE_R}' ]; then
      echo '[scFlowReport] ERROR: run_pipeline.R not found in container repo mount: ${CONTAINER_PIPELINE_R}' >&2
      exit 1
    fi
    ${R_ANALYSIS_RSCRIPT} '${CONTAINER_PIPELINE_R}' '${CONTAINER_CONFIG_PATH}'
  "
