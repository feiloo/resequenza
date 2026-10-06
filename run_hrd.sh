#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if ! command -v Rscript >/dev/null 2>&1; then
  echo "Error: HRD scoring requires Rscript (R only; no add-on packages)." >&2
  exit 1
fi
exec Rscript --vanilla "${script_dir}/scripts/run_hrd.R" "$@"
