#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
runtime=podman
tag=localhost/scarhrdcore:latest
while [[ $# -gt 0 ]]; do
  case "$1" in
    --runtime|--tag)
      [[ $# -ge 2 && -n "$2" && "$2" != -* ]] || { echo "Error: $1 requires a value" >&2; exit 1; }
      if [[ "$1" == --runtime ]]; then runtime="$2"; else tag="$2"; fi
      shift 2 ;;
    -h|--help)
      echo "Usage: build_hrd_container.sh [--runtime podman|docker] [--tag IMAGE]"
      echo "Build directly from src/hrd; no tarball, host R, or full-stack dependencies."
      echo "Default image: localhost/scarhrdcore:latest. Always run a tiny real-container smoke."
      exit 0 ;;
    *) echo "Error: unknown argument: $1" >&2; exit 1 ;;
  esac
done
case "$runtime" in podman|docker) ;; *) echo "Error: runtime must be podman or docker" >&2; exit 1 ;; esac
command -v "$runtime" >/dev/null || { echo "Error: container runtime not found: $runtime" >&2; exit 127; }
"$runtime" info >/dev/null || {
  status=$?
  echo "Error: $runtime info failed; no container build or tests attempted." >&2
  exit "$status"
}
df -h "$root"
"$runtime" build -f "$root/src/hrd/Containerfile" -t "$tag" "$root/src/hrd"

# No network or writable root filesystem. Stdin works with remote engines too;
# /data is a small writable mount for the smoke's input and atomic output.
run=("$runtime" run --rm --network none --read-only --cap-drop ALL
  --security-opt no-new-privileges --tmpfs /tmp:rw,nosuid,nodev,size=32m
  --tmpfs /data:rw,nosuid,nodev,size=1m,mode=1777)
"${run[@]}" "$tag" hrd-score --version
"${run[@]}" "$tag" hrd-score --help >/dev/null
"${run[@]}" "$tag" >/dev/null # No command still defaults to CLI help.
# Exercise a workflow-style shell launch without an --entrypoint override.
"${run[@]}" -i "$tag" /bin/bash -uec 'exec Rscript --vanilla -' < "$root/tests/smoke-hrd-container.R"
"$runtime" image inspect --format 'Image: {{.Id}}; size: {{.Size}} bytes' "$tag"
echo "[OK] Built and smoke-tested $tag with $runtime."
