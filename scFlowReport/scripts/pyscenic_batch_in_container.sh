#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash scripts/pyscenic_batch_in_container.sh <project_output_dir_or_scenic_root> [n_workers] [subsample]

Examples
  bash scripts/pyscenic_batch_in_container.sh results/demo_project 8 0
  bash scripts/pyscenic_batch_in_container.sh results/demo_project/scenic 8 0

Notes
  - This script is intended to run inside the pySCENIC container.
  - The container is expected to provide:
      /data/run_pyscenic.sh
      /data/SCENIC_databases
EOF
}

PATH_ARG="${1:-}"
N_WORKERS="${2:-4}"
SUBSAMPLE="${3:-0}"

if [ -z "${PATH_ARG}" ]; then
  usage >&2
  exit 1
fi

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
TMP_DIR="${SCENIC_ROOT}/tmp"
DATA_DIR="/data"
NATIVE_RUNNER="${DATA_DIR}/run_pyscenic.sh"
NATIVE_DB_DIR="${DATA_DIR}/SCENIC_databases"
RUNNER_LINK="${SCENIC_ROOT}/run_pyscenic.sh"
DB_LINK="${SCENIC_ROOT}/SCENIC_databases"

if [ "${SUBSAMPLE}" != "0" ]; then
  echo "[scFlowReport] ERROR: current docker-native run_pyscenic.sh does not support subsample. Use 0." >&2
  exit 1
fi

if [ ! -d "${INPUT_DIR}" ]; then
  echo "[scFlowReport] ERROR: SCENIC input directory not found: ${INPUT_DIR}" >&2
  exit 1
fi

if [ ! -f "${NATIVE_RUNNER}" ]; then
  echo "[scFlowReport] ERROR: native runner not found in container: ${NATIVE_RUNNER}" >&2
  exit 1
fi

if [ ! -d "${NATIVE_DB_DIR}" ]; then
  echo "[scFlowReport] ERROR: native SCENIC database directory not found in container: ${NATIVE_DB_DIR}" >&2
  exit 1
fi

mkdir -p "${OUTPUT_DIR}" "${LOG_DIR}"
ln -sfn "${NATIVE_RUNNER}" "${RUNNER_LINK}"
ln -sfn "${NATIVE_DB_DIR}" "${DB_LINK}"

cleanup() {
  rm -f "${RUNNER_LINK}"
  rm -f "${DB_LINK}"
}
trap cleanup EXIT

echo "[scFlowReport] pySCENIC batch runner (in container)"
if [ -n "${PROJECT_OUTPUT_DIR}" ]; then
  echo "[scFlowReport] project output: ${PROJECT_OUTPUT_DIR}"
fi
echo "[scFlowReport] scenic root: ${SCENIC_ROOT}"
echo "[scFlowReport] docker-native runner: ${NATIVE_RUNNER}"
echo "[scFlowReport] docker-native db: ${NATIVE_DB_DIR}"
echo "[scFlowReport] workers: ${N_WORKERS}"
echo "[scFlowReport] subsample: ${SUBSAMPLE}"

mapfile -t INPUT_FILES < <(find "${INPUT_DIR}" -maxdepth 1 -type f -name '*_exprMat.csv' | sort)

if [ "${#INPUT_FILES[@]}" -eq 0 ]; then
  echo "[scFlowReport] ERROR: no *_exprMat.csv files found under ${INPUT_DIR}" >&2
  exit 1
fi

CMD_FILE="${LOG_DIR}/pyscenic_cmds_$(date +%Y%m%d_%H%M%S).txt"
SUMMARY_FILE="${LOG_DIR}/pyscenic_batch_summary_$(date +%Y%m%d_%H%M%S).tsv"

: > "${CMD_FILE}"
printf "cell_type\tstatus\n" > "${SUMMARY_FILE}"

success_count=0
failure_count=0

for input_path in "${INPUT_FILES[@]}"; do
  input_name="$(basename "${input_path}")"
  cell_type="${input_name%_exprMat.csv}"
  cell_log="${LOG_DIR}/log_${cell_type}"

  printf "bash run_pyscenic.sh %q %q &> %q\n" \
    "${cell_type}" "${N_WORKERS}" "${cell_log}" >> "${CMD_FILE}"

  echo "[scFlowReport] Running pySCENIC for ${cell_type}"

  if bash "${RUNNER_LINK}" "${cell_type}" "${N_WORKERS}" &> "${cell_log}"; then
    printf "%s\tsuccess\n" "${cell_type}" >> "${SUMMARY_FILE}"
    success_count="$((success_count + 1))"
  else
    printf "%s\tfailed\n" "${cell_type}" >> "${SUMMARY_FILE}"
    failure_count="$((failure_count + 1))"
    echo "[scFlowReport] ERROR: pySCENIC failed for ${cell_type}. Check ${cell_log}" >&2
  fi
done

if [ -d "${TMP_DIR}" ]; then
  rm -rf "${TMP_DIR}"
fi

echo "[scFlowReport] Command log: ${CMD_FILE}"
echo "[scFlowReport] Batch summary: ${SUMMARY_FILE}"
echo "[scFlowReport] pySCENIC batch summary: success=${success_count}, failed=${failure_count}"

if [ "${failure_count}" -gt 0 ]; then
  exit 1
fi

echo "[scFlowReport] pySCENIC batch completed"
