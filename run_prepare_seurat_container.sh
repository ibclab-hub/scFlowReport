#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash run_prepare_seurat_container.sh <input_rds> <output_rds> [assay_name]

Optional environment variables
  SCFLOWREPORT_PREP_IMAGE         Docker image name for the Seurat-v5-capable container
                                  default: r-analysis:v3

Notes
  - This wrapper always runs preprocessing with /opt/conda/bin/Rscript inside the container.
  - The input and output paths are host paths and may live outside this repository.
EOF
}

INPUT_PATH="${1:-}"
OUTPUT_PATH="${2:-}"
ASSAY_NAME="${3:-RNA}"

if [ -z "${INPUT_PATH}" ] || [ -z "${OUTPUT_PATH}" ]; then
  usage >&2
  exit 1
fi

PREP_IMAGE="${SCFLOWREPORT_PREP_IMAGE:-nayoungpark/r-analysis:v3}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
HOST_SCRIPTS_DIR="${SCRIPT_DIR}/scripts"
INPUT_PARENT="$(cd "$(dirname "${INPUT_PATH}")" && pwd)"
INPUT_BASENAME="$(basename "${INPUT_PATH}")"
OUTPUT_PARENT_RAW="$(dirname "${OUTPUT_PATH}")"
OUTPUT_BASENAME="$(basename "${OUTPUT_PATH}")"
CONTAINER_SCRIPTS_DIR="/opt/scflowreport_scripts"
CONTAINER_INPUT_PARENT="/opt/scflowreport_input"
CONTAINER_OUTPUT_PARENT="/opt/scflowreport_output"
CONTAINER_SCRIPT="${CONTAINER_SCRIPTS_DIR}/prepare_seurat_object.R"
V5_RSCRIPT="/opt/conda/bin/Rscript"

if [ ! -f "${INPUT_PARENT}/${INPUT_BASENAME}" ]; then
  echo "[scFlowReport] ERROR: input RDS not found: ${INPUT_PARENT}/${INPUT_BASENAME}" >&2
  exit 1
fi

if [ ! -d "${HOST_SCRIPTS_DIR}" ]; then
  echo "[scFlowReport] ERROR: scripts directory not found next to wrapper: ${HOST_SCRIPTS_DIR}" >&2
  exit 1
fi

mkdir -p "${OUTPUT_PARENT_RAW}"
OUTPUT_PARENT="$(cd "${OUTPUT_PARENT_RAW}" && pwd)"

echo "[scFlowReport] Launching Seurat prepare container"
echo "[scFlowReport] input: ${INPUT_PARENT}/${INPUT_BASENAME}"
echo "[scFlowReport] output: ${OUTPUT_PARENT}/${OUTPUT_BASENAME}"
echo "[scFlowReport] assay: ${ASSAY_NAME}"
echo "[scFlowReport] image: ${PREP_IMAGE}"

source "${SCRIPT_DIR}/scripts/docker_memtrack.sh"

export CONTAINER_NAME="scflowreport_prepare_$(date +%s)_$$"
MEMLOG_DIR="${SCFLOWREPORT_MEMLOG_DIR:-${SCRIPT_DIR}/memlogs}"

run_with_memtrack "prepare_seurat" "${MEMLOG_DIR}" \
  docker run --rm \
  --name "${CONTAINER_NAME}" \
  -v "${HOST_SCRIPTS_DIR}:${CONTAINER_SCRIPTS_DIR}:ro" \
  -v "${INPUT_PARENT}:${CONTAINER_INPUT_PARENT}:ro" \
  -v "${OUTPUT_PARENT}:${CONTAINER_OUTPUT_PARENT}" \
  "${PREP_IMAGE}" \
  "${V5_RSCRIPT}" "${CONTAINER_SCRIPT}" \
  "${CONTAINER_INPUT_PARENT}/${INPUT_BASENAME}" \
  "${CONTAINER_OUTPUT_PARENT}/${OUTPUT_BASENAME}" \
  "${ASSAY_NAME}"
