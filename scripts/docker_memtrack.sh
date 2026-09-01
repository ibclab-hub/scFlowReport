#!/usr/bin/env bash
# Shared helper: run a `docker run ...` invocation while polling `docker stats`
# in the background, so peak memory usage can be reported even though the
# containers are started with --rm (and therefore lose cgroup accounting on exit).
#
# Usage (source this file, then call):
#   run_with_memtrack "<stage_label>" "<memlog_dir>" docker run --rm --name "$CONTAINER_NAME" ...
#
# Requirements:
#   - The docker run command passed in MUST include an explicit `--name "$CONTAINER_NAME"`
#     argument, and the caller must export CONTAINER_NAME before calling this function,
#     so the poller knows which container to query.
#
# Output:
#   - Writes raw `docker stats` samples to "<memlog_dir>/<stage_label>_<container_name>.memlog"
#   - Prints the parsed peak memory (in MiB) to stdout after the container finishes
#   - Preserves and returns the exit status of the docker run command

run_with_memtrack() {
  local stage_label="$1"
  shift
  local memlog_dir="$1"
  shift

  if [ -z "${CONTAINER_NAME:-}" ]; then
    echo "[docker_memtrack] ERROR: CONTAINER_NAME must be exported before calling run_with_memtrack" >&2
    return 1
  fi

  mkdir -p "${memlog_dir}"
  local memlog_file="${memlog_dir}/${stage_label}_${CONTAINER_NAME}.memlog"
  : > "${memlog_file}"

  # Run the actual docker command in the background so we can poll alongside it.
  "$@" &
  local docker_pid=$!

  # Poll docker stats while the docker run process is alive. Early iterations
  # may fail silently before the container is visible to `docker stats`; this
  # is expected and harmless.
  while kill -0 "${docker_pid}" 2>/dev/null; do
    docker stats --no-stream --format "{{.MemUsage}}" "${CONTAINER_NAME}" 2>/dev/null >> "${memlog_file}" || true
    sleep 2
  done

  set +e
  wait "${docker_pid}"
  local status=$?
  set -e

  local peak_mib
  peak_mib="$(parse_memlog_peak_mib "${memlog_file}")"
  echo "[docker_memtrack] stage=${stage_label} container=${CONTAINER_NAME} peak_mem_mib=${peak_mib} log=${memlog_file}"

  return "${status}"
}

# Parses a memlog file of lines like "512MiB / 7.775GiB" (docker stats MemUsage
# format) and prints the maximum "used" value converted to MiB.
parse_memlog_peak_mib() {
  local memlog_file="$1"
  if [ ! -s "${memlog_file}" ]; then
    echo "NA"
    return 0
  fi

  awk '
    {
      used = $1
      value = used
      gsub(/[A-Za-z]/, "", value)
      unit = used
      gsub(/[0-9.]/, "", unit)

      if (unit == "GiB")      { mib = value * 1024 }
      else if (unit == "KiB") { mib = value / 1024 }
      else if (unit == "B")   { mib = value / (1024 * 1024) }
      else                    { mib = value + 0 }

      if (mib > max) { max = mib }
    }
    END {
      if (max == "") { print "NA" } else { printf "%.1f\n", max }
    }
  ' "${memlog_file}"
}
