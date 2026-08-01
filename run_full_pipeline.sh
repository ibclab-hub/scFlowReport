#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash run_full_pipeline.sh <config.yaml> [pyscenic_workers] [pyscenic_subsample]

This orchestrates:
  1. optional Seurat-object preparation
  2. r-analysis pass 1
  3. pySCENIC batch execution
  4. r-analysis pass 2
  5. optional report_bundle zip creation
EOF
}

CONFIG_PATH="${1:-}"
PYSCENIC_WORKERS="${2:-4}"
PYSCENIC_SUBSAMPLE="${3:-0}"

if [ -z "${CONFIG_PATH}" ]; then
  usage >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="${SCRIPT_DIR}"
R_ANALYSIS_IMAGE="${SCFLOWREPORT_R_ANALYSIS_IMAGE:-nayoungpark/r-analysis:v3}"
R_ANALYSIS_RSCRIPT="/opt/conda/envs/r-analysis/bin/Rscript"
CONTAINER_REPO_ROOT="/scFlowReport"
CONTAINER_CONFIG_DIR="/opt/scflowreport_config"
CONTAINER_RUNTIME_DIR="/opt/scflowreport_runtime"
CONTAINER_RENDER_SCRIPT="${CONTAINER_REPO_ROOT}/scripts/render_full_pipeline_configs.R"

CONFIG_DIR="$(cd "$(dirname "${CONFIG_PATH}")" && pwd)"
CONFIG_BASENAME="$(basename "${CONFIG_PATH}")"
CONFIG_HOST="${CONFIG_DIR}/${CONFIG_BASENAME}"

if [ ! -f "${CONFIG_HOST}" ]; then
  echo "[scFlowReport] ERROR: config file not found: ${CONFIG_HOST}" >&2
  exit 1
fi

TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
RUNTIME_DIR="${CONFIG_DIR}/full_pipeline_runtime_${TIMESTAMP}"
mkdir -p "${RUNTIME_DIR}"

ENV_FILE="${RUNTIME_DIR}/full_pipeline.env"
FULL_LOG="${RUNTIME_DIR}/full_pipeline.log"
PREPARE_LOG="${RUNTIME_DIR}/log_prepare_docker"
PASS1_LOG="${RUNTIME_DIR}/log_pass1_docker"
PYSCENIC_LOG="${RUNTIME_DIR}/log_pyscenic_docker"
PASS2_LOG="${RUNTIME_DIR}/log_pass2_docker"

run_and_log() {
  local log_path="$1"
  shift
  set +e
  "$@" 2>&1 | tee "${log_path}"
  local status="${PIPESTATUS[0]}"
  set -e
  return "${status}"
}

{
  echo "[scFlowReport] Full pipeline wrapper started"
  echo "[scFlowReport] Config: ${CONFIG_HOST}"
  echo "[scFlowReport] Runtime dir: ${RUNTIME_DIR}"
  echo "[scFlowReport] r-analysis image: ${R_ANALYSIS_IMAGE}"
  echo "[scFlowReport] pySCENIC workers: ${PYSCENIC_WORKERS}"
  echo "[scFlowReport] pySCENIC subsample: ${PYSCENIC_SUBSAMPLE}"
} | tee "${FULL_LOG}"

run_and_log "${RUNTIME_DIR}/log_render_full_pipeline_configs" \
  docker run --rm \
    -v "${REPO_ROOT}:${CONTAINER_REPO_ROOT}" \
    -v "${CONFIG_DIR}:${CONTAINER_CONFIG_DIR}:ro" \
    -v "${RUNTIME_DIR}:${CONTAINER_RUNTIME_DIR}" \
    -w "${CONTAINER_REPO_ROOT}" \
    "${R_ANALYSIS_IMAGE}" \
    "${R_ANALYSIS_RSCRIPT}" "${CONTAINER_RENDER_SCRIPT}" \
    "${CONTAINER_CONFIG_DIR}/${CONFIG_BASENAME}" \
    "${CONTAINER_RUNTIME_DIR}" \
    "${RUNTIME_DIR}" \
    "${CONTAINER_RUNTIME_DIR}/full_pipeline.env" \
    "${REPO_ROOT}" \
    "${CONTAINER_REPO_ROOT}" \
    "${CONFIG_DIR}"

source "${ENV_FILE}"

mkdir -p "${FULLPIPE_OUTPUT_DIR_HOST}"
mkdir -p "${FULLPIPE_REPORT_BUNDLE_HOST}"

if [ "${FULLPIPE_PREPARE_REQUIRED}" = "true" ]; then
  echo "[scFlowReport] Stage 1/4: Seurat prepare" | tee -a "${FULL_LOG}"
  run_and_log "${PREPARE_LOG}" \
    bash "${SCRIPT_DIR}/run_prepare_seurat_container.sh" \
      "${FULLPIPE_INPUT_OBJECT_HOST}" \
      "${FULLPIPE_PREPARED_OBJECT_HOST}" \
      "${FULLPIPE_ASSAY}"
else
  echo "[scFlowReport] Stage 1/4: Seurat prepare skipped (example input)" | tee -a "${FULL_LOG}"
fi

echo "[scFlowReport] Stage 2/4: r-analysis pass1" | tee -a "${FULL_LOG}"
run_and_log "${PASS1_LOG}" \
  env \
    SCFLOWREPORT_MOUNT_OUTPUT_HOST_DIR="${FULLPIPE_OUTPUT_DIR_HOST}" \
    SCFLOWREPORT_MOUNT_OUTPUT_CONTAINER_DIR="${FULLPIPE_OUTPUT_DIR_CONTAINER}" \
    SCFLOWREPORT_MOUNT_INPUT_HOST_DIR="${FULLPIPE_INPUT_MOUNT_HOST}" \
    SCFLOWREPORT_MOUNT_INPUT_CONTAINER_DIR="/opt/scflowreport_input" \
    bash "${SCRIPT_DIR}/run_pipeline_container.sh" "${FULLPIPE_PASS1_CONFIG_HOST}"

if [ "${FULLPIPE_SCENIC_ENABLED}" = "true" ]; then
  echo "[scFlowReport] Stage 3/4: pySCENIC batch" | tee -a "${FULL_LOG}"
  run_and_log "${PYSCENIC_LOG}" \
    bash "${SCRIPT_DIR}/run_pyscenic_container.sh" "${FULLPIPE_SCENIC_ROOT_HOST}" "${PYSCENIC_WORKERS}" "${PYSCENIC_SUBSAMPLE}"
else
  echo "[scFlowReport] Stage 3/4: pySCENIC batch skipped (run_scenic=false)" | tee -a "${FULL_LOG}"
fi

echo "[scFlowReport] Stage 4/4: r-analysis pass2" | tee -a "${FULL_LOG}"
run_and_log "${PASS2_LOG}" \
  env \
    SCFLOWREPORT_MOUNT_OUTPUT_HOST_DIR="${FULLPIPE_OUTPUT_DIR_HOST}" \
    SCFLOWREPORT_MOUNT_OUTPUT_CONTAINER_DIR="${FULLPIPE_OUTPUT_DIR_CONTAINER}" \
    SCFLOWREPORT_MOUNT_INPUT_HOST_DIR="${FULLPIPE_INPUT_MOUNT_HOST}" \
    SCFLOWREPORT_MOUNT_INPUT_CONTAINER_DIR="/opt/scflowreport_input" \
    bash "${SCRIPT_DIR}/run_pipeline_container.sh" "${FULLPIPE_PASS2_CONFIG_HOST}"

if [ "${FULLPIPE_REPORT_REQUESTED}" = "true" ] && [ -d "${FULLPIPE_REPORT_BUNDLE_HOST}" ]; then
  echo "[scFlowReport] Finalizing report zip: ${FULLPIPE_REPORT_ZIP_HOST}" | tee -a "${FULL_LOG}"
  python3 - "${FULLPIPE_REPORT_BUNDLE_HOST}" "${FULLPIPE_REPORT_ZIP_HOST}" <<'PY'
import os
import sys
import zipfile

src_dir = sys.argv[1]
zip_path = sys.argv[2]

os.makedirs(os.path.dirname(zip_path), exist_ok=True)
if os.path.exists(zip_path):
    os.remove(zip_path)

with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
    for root, _, files in os.walk(src_dir):
        for name in files:
            abs_path = os.path.join(root, name)
            rel_path = os.path.relpath(abs_path, os.path.dirname(src_dir))
            zf.write(abs_path, rel_path)

print(zip_path)
PY
else
  echo "[scFlowReport] Report bundle zip skipped (report disabled or report_bundle missing)" | tee -a "${FULL_LOG}"
fi

{
  echo "[scFlowReport] Full pipeline completed successfully"
  echo "[scFlowReport] Output directory: ${FULLPIPE_OUTPUT_DIR_HOST}"
  echo "[scFlowReport] Scenic root: ${FULLPIPE_SCENIC_ROOT_HOST}"
  echo "[scFlowReport] pass1 config: ${FULLPIPE_PASS1_CONFIG_HOST}"
  echo "[scFlowReport] pass2 config: ${FULLPIPE_PASS2_CONFIG_HOST}"
  echo "[scFlowReport] prepare log: ${PREPARE_LOG}"
  echo "[scFlowReport] pass1 log: ${PASS1_LOG}"
  echo "[scFlowReport] pySCENIC log: ${PYSCENIC_LOG}"
  echo "[scFlowReport] pass2 log: ${PASS2_LOG}"
  if [ -f "${FULLPIPE_REPORT_ZIP_HOST}" ]; then
    echo "[scFlowReport] report zip: ${FULLPIPE_REPORT_ZIP_HOST}"
  fi
} | tee -a "${FULL_LOG}"
