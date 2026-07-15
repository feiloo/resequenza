#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage: $0 MANIFEST BASE_DIR EXPECTED_RELATIVE_FILE..." >&2
  exit 2
fi

manifest="$1"
base_dir="$2"
shift 2
expected_files=("$@")

if [[ ! -f "$manifest" ]]; then
  echo "[ERROR] SHA-256 manifest not found: $manifest" >&2
  exit 1
fi
if [[ ! -d "$base_dir" ]]; then
  echo "[ERROR] SHA-256 manifest base directory not found: $base_dir" >&2
  exit 1
fi

declare -A expected_set=()
declare -A recorded_hashes=()
failed=0

for relative_path in "${expected_files[@]}"; do
  if [[ -z "$relative_path" || "$relative_path" == /* || "$relative_path" == ".." || \
        "$relative_path" == */../* || "$relative_path" == ../* || \
        "$relative_path" == */.. || "$relative_path" == *$'\n'* || \
        "$relative_path" == *$'\t'* || "$relative_path" == *\\* ]]; then
    echo "[ERROR] Unsafe expected manifest path: $relative_path" >&2
    exit 1
  fi
  if [[ -n "${expected_set[$relative_path]:-}" ]]; then
    echo "[ERROR] Duplicate expected manifest path: $relative_path" >&2
    exit 1
  fi
  expected_set["$relative_path"]=1
done

while IFS= read -r line || [[ -n "$line" ]]; do
  recorded_hash="${line%%[[:space:]]*}"
  relative_path="${line#"$recorded_hash"}"
  relative_path="${relative_path#  }"

  if [[ ! "$recorded_hash" =~ ^[[:xdigit:]]{64}$ || "$relative_path" == "$line" || \
        -z "$relative_path" ]]; then
    echo "[ERROR] Malformed SHA-256 manifest record in $manifest: $line" >&2
    failed=1
    continue
  fi
  if [[ -z "${expected_set[$relative_path]:-}" ]]; then
    echo "[ERROR] Unexpected SHA-256 manifest path in $manifest: $relative_path" >&2
    failed=1
    continue
  fi
  if [[ -n "${recorded_hashes[$relative_path]:-}" ]]; then
    echo "[ERROR] Duplicate SHA-256 manifest path in $manifest: $relative_path" >&2
    failed=1
    continue
  fi
  recorded_hashes["$relative_path"]="${recorded_hash,,}"
done < "$manifest"

for relative_path in "${expected_files[@]}"; do
  artifact_path="${base_dir}/${relative_path}"
  expected_hash="${recorded_hashes[$relative_path]:-MISSING}"
  if [[ "$expected_hash" == "MISSING" ]]; then
    echo "[ERROR] Missing SHA-256 manifest record: $relative_path" >&2
    failed=1
    continue
  fi
  if [[ ! -f "$artifact_path" ]]; then
    echo "[ERROR] Cached artifact missing: $artifact_path" >&2
    echo "[ERROR]   expected sha256: $expected_hash" >&2
    echo "[ERROR]   actual sha256:   MISSING" >&2
    failed=1
    continue
  fi
  if ! actual_hash="$(sha256sum -- "$artifact_path" | awk '{print $1}')"; then
    echo "[ERROR] Failed to hash cached artifact: $artifact_path" >&2
    failed=1
    continue
  fi
  if [[ "$actual_hash" != "$expected_hash" ]]; then
    echo "[ERROR] Cached artifact hash mismatch: $artifact_path" >&2
    echo "[ERROR]   expected sha256: $expected_hash" >&2
    echo "[ERROR]   actual sha256:   $actual_hash" >&2
    failed=1
  fi
done

exit "$failed"
