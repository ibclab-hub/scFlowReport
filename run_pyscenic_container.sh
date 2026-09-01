#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash run_pyscenic_container.sh <project_output_dir_or_scenic_root> [n_workers] [subsample]

Required environment variables

Examples
  bash run_pyscenic_container.sh results/demo_project 8 0

Optional environment variables
  SCFLOWREPORT_PYSCENIC_IMAGE      Docker image name for pySCENIC
                                   default: nayoungpark/pyscenic-custom:v1
EOF
}

TARGET_PATH="${1:-}"
N_WORKERS="${2:-4}"
SUBSAMPLE="${3:-0}"

if [ -z "${TARGET_PATH}" ]; then
  usage >&2
  exit 1
fi

PYSCENIC_IMAGE="${SCFLOWREPORT_PYSCENIC_IMAGE:-nayoungpark/pyscenic-custom:v1}"

if [ "${SUBSAMPLE}" != "0" ]; then
  echo "[scFlowReport] ERROR: current container-native run_pyscenic.sh does not support subsample. Use 0." >&2
  exit 1
fi

if [ -d "${TARGET_PATH}/SCENIC_input" ] || [ -d "${TARGET_PATH}/SCENIC_output" ]; then
  HOST_SCENIC_ROOT="${TARGET_PATH}"
else
  HOST_SCENIC_ROOT="${TARGET_PATH}/scenic"
fi

if [ ! -d "${HOST_SCENIC_ROOT}" ]; then
  echo "[scFlowReport] ERROR: scenic root directory not found: ${HOST_SCENIC_ROOT}" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
HOST_SCRIPTS_DIR="${SCRIPT_DIR}/scripts"

if [ ! -d "${HOST_SCRIPTS_DIR}" ]; then
  echo "[scFlowReport] ERROR: scripts directory not found next to wrapper: ${HOST_SCRIPTS_DIR}" >&2
  exit 1
fi

HOST_SCENIC_ROOT="$(cd "${HOST_SCENIC_ROOT}" && pwd)"
CONTAINER_SCENIC_ROOT="/scFlowReport"
CONTAINER_SCRIPTS_DIR="/opt/scflowreport_scripts"
IN_CONTAINER_SCRIPT="${CONTAINER_SCRIPTS_DIR}/pyscenic_batch_in_container.sh"

echo "[scFlowReport] Launching pySCENIC container"
echo "[scFlowReport] host scenic root: ${HOST_SCENIC_ROOT}"
echo "[scFlowReport] host scripts dir: ${HOST_SCRIPTS_DIR}"
echo "[scFlowReport] image: ${PYSCENIC_IMAGE}"
echo "[scFlowReport] container scenic root: ${CONTAINER_SCENIC_ROOT}"
echo "[scFlowReport] container scripts dir: ${CONTAINER_SCRIPTS_DIR}"

source "${SCRIPT_DIR}/scripts/docker_memtrack.sh"

export CONTAINER_NAME="scflowreport_pyscenic_$(date +%s)_$$"
MEMLOG_DIR="${SCFLOWREPORT_MEMLOG_DIR:-${SCRIPT_DIR}/memlogs}"

run_with_memtrack "pyscenic" "${MEMLOG_DIR}" \
  docker run --rm \
  --name "${CONTAINER_NAME}" \
  -v "${HOST_SCENIC_ROOT}:${CONTAINER_SCENIC_ROOT}" \
  -v "${HOST_SCRIPTS_DIR}:${CONTAINER_SCRIPTS_DIR}:ro" \
  -w "${CONTAINER_SCENIC_ROOT}" \
  "${PYSCENIC_IMAGE}" \
  bash "${IN_CONTAINER_SCRIPT}" "${CONTAINER_SCENIC_ROOT}" "${N_WORKERS}" "${SUBSAMPLE}"
