#!/usr/bin/env bash
set -euo pipefail
work=/root/sequenza1/ephemeral_build_testdata/release-wes.xwmd3E
label="$1"
duration="$2"
shift 2
[[ "$label" =~ ^[a-z0-9-]+$ ]] || exit 2
mkdir -p "$work/tmp"
export TMPDIR="$work/tmp"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j2
free_kib=$(df -Pk "$work" | awk 'NR == 2 {print $4}')
(( free_kib >= 100 * 1024 * 1024 )) || exit 1
setsid timeout --kill-after=10s "$duration" "$@" > "$work/$label.log" 2>&1 &
task_pid=$!
stop_task() {
  kill -TERM -- "-$task_pid" 2>/dev/null || true
  sleep 2
  kill -KILL -- "-$task_pid" 2>/dev/null || true
}
trap 'stop_task; exit 130' INT TERM
while kill -0 "$task_pid" 2>/dev/null; do
  free_kib=$(df -Pk "$work" | awk 'NR == 2 {print $4}')
  scratch_kib=$(du -sk "$work" | awk '{print $1}')
  printf '%s phase=%s free_kib=%s scratch_kib=%s\n' \
    "$(date -u +%FT%TZ)" "$label" "$free_kib" "$scratch_kib" >> "$work/resources.log"
  if (( free_kib < 100 * 1024 * 1024 || scratch_kib > 4 * 1024 * 1024 )); then
    printf 'FAIL: storage guard stopped %s\n' "$label" >> "$work/resources.log"
    stop_task
    wait "$task_pid" || true
    exit 1
  fi
  sleep 10
done
set +e
wait "$task_pid"
task_status=$?
set -e
printf '%s exit=%s\n' "$label" "$task_status" | tee "$work/$label.status"
exit "$task_status"
