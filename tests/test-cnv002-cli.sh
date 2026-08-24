#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

expect_failure() {
  local expected="$1"
  shift
  local output
  if output="$({ "$@"; } 2>&1)"; then
    echo "[FAIL] command unexpectedly succeeded: $*" >&2
    exit 1
  fi
  if [[ "$output" != *"$expected"* ]]; then
    echo "[FAIL] command did not report '$expected': $*" >&2
    printf '%s\n' "$output" >&2
    exit 1
  fi
}

expect_source_contract() {
  local file="$1"
  local expected="$2"
  if ! grep -Fq -- "$expected" "$file"; then
    echo "[FAIL] missing source contract in ${file}: ${expected}" >&2
    exit 1
  fi
}

for runner in run_sequenza_redesign.sh run_sequenza_cnv.sh; do
  expect_failure "--sex is required" \
    bash "${script_dir}/${runner}" --no-memory-limit
  expect_failure "--sex must be 'female' or 'male'" \
    bash "${script_dir}/${runner}" --no-memory-limit --sex unknown
done

expect_failure "--sex is required" \
  bash "${script_dir}/run_seqc2_wgs_redesign.sh"
expect_failure "--sex must be 'female' or 'male'" \
  bash "${script_dir}/run_seqc2_wgs_redesign.sh" --sex unknown
expect_failure "--sex is required" \
  bash "${script_dir}/test_redesign_equal.sh" --no-memory-limit
expect_failure "--sex must be 'female' or 'male'" \
  bash "${script_dir}/test_redesign_equal.sh" --no-memory-limit --sex unknown

expect_source_contract "${script_dir}/run_sequenza_redesign.sh" \
  'cp_table <- sequenza.fit(seqz_data, sex = sex)'
expect_source_contract "${script_dir}/run_sequenza_redesign.sh" \
  'sex = sex'
expect_source_contract "${script_dir}/run_sequenza_redesign.sh" \
  '_run_manifest.tsv'
expect_source_contract "${script_dir}/run_sequenza_cnv.sh" \
  'sex.arguments <- if ("sex" %in% names(formals(sequenza.fit)))'
expect_source_contract "${script_dir}/run_sequenza_cnv.sh" \
  'result.sex.arguments <- if ("sex" %in% names(formals(sequenza.results)))'
expect_source_contract "${script_dir}/run_sequenza_cnv.sh" \
  '_run_manifest.tsv'
expect_source_contract "${script_dir}/test_redesign_equal.sh" \
  "printf 'sample_id=%s\\nassembly=%s\\nsex=%s\\nbin_width=%s\\n'"
expect_source_contract "${script_dir}/run_seqc2_wgs_redesign.sh" \
  '--sex "$sex"'

echo "[OK] CNV-002 CLI sex contract"
