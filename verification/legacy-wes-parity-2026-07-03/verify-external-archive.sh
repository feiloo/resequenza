#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"
archive_dir="${1:-${repo_root}/external_archive/legacy-wes-parity-2026-07-03}"
tracked_manifest="${script_dir}/external-archive.sha256"
archive_manifest="${archive_dir}/MANIFEST.sha256"

if [[ ! -d "$archive_dir" ]]; then
  echo "Error: archive directory not found: $archive_dir" >&2
  exit 1
fi
if [[ ! -s "$tracked_manifest" ]]; then
  echo "Error: tracked manifest not found or empty: $tracked_manifest" >&2
  exit 1
fi
if [[ ! -s "$archive_manifest" ]]; then
  echo "Error: archive manifest not found or empty: $archive_manifest" >&2
  exit 1
fi

tracked_hash="$(sha256sum "$tracked_manifest" | awk '{print $1}')"
archive_hash="$(sha256sum "$archive_manifest" | awk '{print $1}')"
if [[ "$tracked_hash" != "$archive_hash" ]]; then
  echo "Error: archive manifest differs from the Git-tracked manifest" >&2
  echo "Error: expected sha256: $tracked_hash" >&2
  echo "Error: actual sha256:   $archive_hash" >&2
  echo "Error: path: $archive_manifest" >&2
  echo "Remove or replace the external copy manually only after investigating." >&2
  exit 1
fi

(
  cd "$archive_dir"
  sha256sum --check MANIFEST.sha256
)

echo "[OK] External archive matches the tracked manifest: $archive_dir"
