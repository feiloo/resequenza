#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 SOURCE_DIR" >&2
  exit 2
fi

source_dir="$1"
if [[ ! -d "$source_dir" ]]; then
  echo "Error: source directory not found: $source_dir" >&2
  exit 1
fi

for command_name in find sort sha256sum; do
  if ! command -v "$command_name" >/dev/null 2>&1; then
    echo "Error: required command not found: $command_name" >&2
    exit 1
  fi
done

source_dir="$(cd "$source_dir" && pwd -P)"

(
  cd "$source_dir"
  find . -type f \
    ! -path './.git/*' \
    ! -path './.Rcheck/*' \
    ! -name '*.o' \
    ! -name '*.so' \
    ! -name '*.a' \
    ! -name '*.dll' \
    ! -name '*.dylib' \
    ! -name '*.pyc' \
    -print0 \
    | LC_ALL=C sort -z \
    | while IFS= read -r -d '' path; do
        relative_path="${path#./}"
        file_hash="$(sha256sum -- "$path" | awk '{print $1}')"
        printf '%s\0%s\0' "$relative_path" "$file_hash"
      done
) | sha256sum | awk '{print $1}'
