#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 SEQUENZA_UTILS_PROJECT_DIR" >&2
  exit 2
fi

project_dir="$1"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

for command_name in cmake sha256sum; do
  if ! command -v "$command_name" >/dev/null 2>&1; then
    echo "Error: required command not found: $command_name" >&2
    exit 1
  fi
done

project_dir="$(cd "$project_dir" && pwd -P)"
build_dir="$(cd "${project_dir}/.." && pwd -P)/ephemeral_build_testdata/sequenza_utils_redesign_core_build"
static_lib="${build_dir}/libsequenza_core.a"
hash_marker="${build_dir}/.sequenza_core_build_hash"
build_hash="$("${script_dir}/sequenza_core_build_hash.sh" "$project_dir")"

echo "[INFO] Configuring sequenza_core"
(
  cd "$project_dir"
  cmake --preset sequenza-core
)

if [[ ! -s "$static_lib" || ! -f "$hash_marker" || "$(cat "$hash_marker")" != "$build_hash" ]]; then
  echo "[INFO] Rebuilding sequenza_core from a clean native build cache"
  (
    cd "$project_dir"
    cmake --build --preset sequenza-core --clean-first
  )
else
  echo "[INFO] Reusing source-matched sequenza_core build cache"
  (
    cd "$project_dir"
    cmake --build --preset sequenza-core
  )
fi

if [[ ! -s "$static_lib" ]]; then
  echo "Error: sequenza_core build did not produce: $static_lib" >&2
  exit 1
fi

printf '%s\n' "$build_hash" > "${hash_marker}.tmp"
mv -f "${hash_marker}.tmp" "$hash_marker"
