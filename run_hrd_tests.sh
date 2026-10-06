#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for cmd in Rscript python3 sha256sum; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: HRD tests require $cmd" >&2
    exit 1
  fi
done
(
  cd "${script_dir}/tests/fixtures/scarhrd-upstream"
  sha256sum --check --quiet SHA256SUMS
)
Rscript --vanilla "${script_dir}/tests/test-hrd.R" "$script_dir"
python3 "${script_dir}/tests/test-hrd-cli.py"
