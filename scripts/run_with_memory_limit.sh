#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_with_memory_limit.sh [options] -- command [args...]

Run a command under a best-effort process-tree memory limit.

Options:
  --memory-max SIZE       Total memory budget for the command process tree.
                          Default: 64G
  --memory-swap-max SIZE  Swap budget where supported. Default: 0
  --label NAME            Label for systemd/cgroup names.
                          Default: sequenza-task
  -h, --help              Show this help

Limit strategy:
  1) systemd-run with MemoryMax/MemorySwapMax, if systemd-run works.
  2) cgroup v2 memory.max/memory.swap.max, if writable.
  3) ulimit -v fallback. This limits each process, not the whole process tree.
USAGE
}

memory_max="64G"
memory_swap_max="0"
label="sequenza-task"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --label)
      label="$2"; shift 2 ;;
    --)
      shift
      break ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

if [[ "$#" -eq 0 ]]; then
  echo "Error: missing command after --" >&2
  usage >&2
  exit 1
fi

sanitize_label() {
  local s="$1"
  s="$(printf '%s' "$s" | tr -cs 'A-Za-z0-9_.-' '_')"
  s="${s##_}"
  s="${s%%_}"
  printf '%s\n' "${s:0:80}"
}

size_to_bytes() {
  local raw="$1"
  local s="${raw^^}"
  local num suffix factor

  if [[ "$s" == "MAX" ]]; then
    printf '%s\n' "max"
    return 0
  fi
  if [[ "$s" =~ ^([0-9]+)([KMGT]?)B?$ ]]; then
    num="${BASH_REMATCH[1]}"
    suffix="${BASH_REMATCH[2]}"
  else
    echo "Error: unsupported memory size: $raw" >&2
    exit 1
  fi

  case "$suffix" in
    "") factor=1 ;;
    K) factor=1024 ;;
    M) factor=$((1024 * 1024)) ;;
    G) factor=$((1024 * 1024 * 1024)) ;;
    T) factor=$((1024 * 1024 * 1024 * 1024)) ;;
    *)
      echo "Error: unsupported memory size suffix: $raw" >&2
      exit 1 ;;
  esac
  printf '%s\n' "$((num * factor))"
}

size_to_kbytes() {
  local bytes
  bytes="$(size_to_bytes "$1")"
  if [[ "$bytes" == "max" ]]; then
    echo "Error: ulimit fallback cannot use memory size 'max'" >&2
    exit 1
  fi
  printf '%s\n' "$(((bytes + 1023) / 1024))"
}

prepare_limited_env() {
  export SEQUENZA_MEMORY_LIMITED=1
  export MAKEFLAGS="${MAKEFLAGS:--j1}"
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
  export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
  export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
  export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
  export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-1}"
}

unit_label="$(sanitize_label "$label")"
if [[ -z "$unit_label" ]]; then
  unit_label="sequenza-task"
fi

run_with_systemd() {
  local probe_unit="${unit_label}-probe-$$"
  local unit="${unit_label}-$$"

  if ! command -v systemd-run >/dev/null 2>&1; then
    return 125
  fi
  if ! systemd-run --quiet --wait --collect --pipe --same-dir \
      --unit "$probe_unit" true >/dev/null 2>&1; then
    return 125
  fi

  echo "[INFO] Memory limit: systemd-run MemoryMax=${memory_max} MemorySwapMax=${memory_swap_max}" >&2
  systemd-run \
    --quiet \
    --wait \
    --collect \
    --pipe \
    --same-dir \
    --unit "$unit" \
    --property "MemoryMax=${memory_max}" \
    --property "MemorySwapMax=${memory_swap_max}" \
    --setenv=SEQUENZA_MEMORY_LIMITED=1 \
    --setenv=MAKEFLAGS="${MAKEFLAGS:--j1}" \
    --setenv=OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" \
    --setenv=OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" \
    --setenv=MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}" \
    --setenv=VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}" \
    --setenv=NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-1}" \
    -- "$@"
}

run_with_cgroup_v2() {
  local root="${SEQUENZA_CGROUP_ROOT:-/sys/fs/cgroup}"
  local cg="${root}/${unit_label}-$$"
  local mem_bytes swap_bytes rc

  [[ -f "${root}/cgroup.controllers" ]] || return 125
  mkdir "$cg" 2>/dev/null || return 125

  mem_bytes="$(size_to_bytes "$memory_max")"
  swap_bytes="$(size_to_bytes "$memory_swap_max")"

  if ! printf '%s\n' "$mem_bytes" > "${cg}/memory.max" 2>/dev/null; then
    rmdir "$cg" 2>/dev/null || true
    return 125
  fi
  if [[ -f "${cg}/memory.swap.max" ]]; then
    printf '%s\n' "$swap_bytes" > "${cg}/memory.swap.max" 2>/dev/null || true
  fi

  echo "[INFO] Memory limit: cgroup v2 memory.max=${memory_max} memory.swap.max=${memory_swap_max}" >&2
  (
    printf '%s\n' "$BASHPID" > "${cg}/cgroup.procs"
    prepare_limited_env
    exec "$@"
  )
  rc="$?"
  rmdir "$cg" 2>/dev/null || true
  return "$rc"
}

run_with_ulimit() {
  local kb
  kb="$(size_to_kbytes "$memory_max")"
  echo "[WARN] Falling back to ulimit -v ${kb} KB; this is per process, not a process-tree memory cap." >&2
  prepare_limited_env
  ulimit -v "$kb"
  exec "$@"
}

if [[ "${SEQUENZA_MEMORY_LIMITED:-0}" == "1" ]]; then
  prepare_limited_env
  exec "$@"
fi

if run_with_systemd "$@"; then
  exit 0
else
  rc="$?"
  if [[ "$rc" -ne 125 ]]; then
    exit "$rc"
  fi
fi

if run_with_cgroup_v2 "$@"; then
  exit 0
else
  rc="$?"
  if [[ "$rc" -ne 125 ]]; then
    exit "$rc"
  fi
fi

run_with_ulimit "$@"
