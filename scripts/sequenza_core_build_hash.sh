#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 SEQUENZA_UTILS_PROJECT_DIR" >&2
  exit 2
fi

project_dir="$1"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

for path in \
  "${project_dir}/CMakeLists.txt" \
  "${project_dir}/CMakePresets.json" \
  "${project_dir}/sequenza_core"
do
  if [[ ! -e "$path" ]]; then
    echo "Error: sequenza_core build input not found: $path" >&2
    exit 1
  fi
done

project_dir="$(cd "$project_dir" && pwd -P)"
core_hash="$("${script_dir}/hash_source_tree.sh" "${project_dir}/sequenza_core")"

{
  printf 'core=%s\n' "$core_hash"
  sha256sum -- \
    "${project_dir}/CMakeLists.txt" \
    "${project_dir}/CMakePresets.json"
} | sha256sum | awk '{print $1}'
