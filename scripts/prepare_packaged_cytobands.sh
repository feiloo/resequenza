#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 SEQUENZA_PACKAGE_SOURCE_DIR OUTPUT_R" >&2
  exit 2
fi

package_src="$1"
output_r="$2"

for command_name in Rscript sha256sum; do
  if ! command -v "$command_name" >/dev/null 2>&1; then
    echo "Error: required command not found: $command_name" >&2
    exit 1
  fi
done

package_src="$(cd "$package_src" && pwd -P)"
raw_cytobands="${package_src}/cytobands/source/hg38/cytoBand.txt.gz"
raw_checksum="${raw_cytobands}.sha256"
generator="${package_src}/data-raw/prepare-cytobands.R"
committed_output="${package_src}/R/hg38-cytobands-minimal.R"

for path in "$raw_cytobands" "$raw_checksum" "$generator" "$committed_output"; do
  if [[ ! -s "$path" ]]; then
    echo "Error: required cytoband input not found or empty: $path" >&2
    exit 1
  fi
done

echo "[INFO] Verifying committed hg38 cytoband source checksum"
(
  cd "$(dirname "$raw_cytobands")"
  sha256sum -c "$(basename "$raw_checksum")"
)

mkdir -p "$(dirname "$output_r")"
temporary_output="$(mktemp "${output_r}.tmp.XXXXXX")"
trap 'rm -f "$temporary_output"' EXIT

echo "[INFO] Regenerating minimized hg38 cytobands"
Rscript "$generator" "$raw_cytobands" "$temporary_output"

generated_hash="$(sha256sum "$temporary_output" | awk '{print $1}')"
committed_hash="$(sha256sum "$committed_output" | awk '{print $1}')"
if [[ "$generated_hash" != "$committed_hash" ]]; then
  echo "Error: committed minimized cytobands are not reproducible from the verified source." >&2
  echo "Error: generated sha256=${generated_hash}" >&2
  echo "Error: committed sha256=${committed_hash}" >&2
  echo "Regenerate and review the committed artifact explicitly with:" >&2
  printf '  Rscript %q %q %q\n' \
    "$generator" "$raw_cytobands" "$committed_output" >&2
  exit 1
fi

chmod 0644 "$temporary_output"
mv -f "$temporary_output" "$output_r"
trap - EXIT
echo "[OK] Reproduced minimized cytobands: $output_r"
