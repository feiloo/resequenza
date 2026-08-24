#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  test_all.sh [options]

Run both:
  1) redesign equality test
  2) redesign benchmark test

Options:
  --sex female|male        Required sample sex for generated CNV results
  --threads N              Passed to test_redesign_equal.sh
  --wipe-caches            Passed to test_redesign_equal.sh
  --force                  Passed to test_redesign_equal.sh
  --old-copynumber-src D   Passed to test_redesign_equal.sh
  --copynumber-src D       Passed to test_redesign_equal.sh (legacy alias for old)
  --skip-equal             Skip equality test
  --skip-benchmark         Skip benchmark test
  --max-precision-drop X   Passed to test_redesign_benchmark.sh
  --max-recall-drop X      Passed to test_redesign_benchmark.sh
  --max-f1-drop X          Passed to test_redesign_benchmark.sh
  --compare-events LIST    Passed to test_redesign_benchmark.sh (default: ALL)
  -h, --help               Show help

Examples:
  bash test_all.sh --sex female --wipe-caches --threads 20
  bash test_all.sh --sex female --max-f1-drop 0.01 --compare-events ALL,DEL,DUP
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

run_equal=1
run_benchmark=1
sex=""
equal_args=()
benchmark_args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sex)
      sex="$2"
      equal_args+=("$1" "$2")
      benchmark_args+=("$1" "$2")
      shift 2 ;;
    --threads)
      equal_args+=("$1" "$2"); shift 2 ;;
    --old-copynumber-src|--copynumber-src)
      equal_args+=("$1" "$2"); shift 2 ;;
    --wipe-caches|--force)
      equal_args+=("$1"); shift ;;
    --skip-equal)
      run_equal=0; shift ;;
    --skip-benchmark)
      run_benchmark=0; shift ;;
    --max-precision-drop|--max-recall-drop|--max-f1-drop|--compare-events)
      benchmark_args+=("$1" "$2"); shift 2 ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

if [[ "$sex" != "female" && "$sex" != "male" ]]; then
  echo "Error: --sex is required and must be 'female' or 'male'" >&2
  exit 1
fi

if [[ "$run_equal" -eq 0 && "$run_benchmark" -eq 0 ]]; then
  echo "Error: both --skip-equal and --skip-benchmark are set; nothing to run." >&2
  exit 1
fi

if [[ "$run_equal" -eq 1 ]]; then
  echo "[INFO] Running equality test"
  bash "$script_dir/test_redesign_equal.sh" "${equal_args[@]}"
else
  echo "[INFO] Skipping equality test"
fi

if [[ "$run_benchmark" -eq 1 ]]; then
  echo "[INFO] Running benchmark test"
  bash "$script_dir/test_redesign_benchmark.sh" "${benchmark_args[@]}"
else
  echo "[INFO] Skipping benchmark test"
fi

echo "[OK] test_all completed."
