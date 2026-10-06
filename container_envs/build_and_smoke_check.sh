#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$script_dir/.." && pwd)

runtime="podman"
target="all"

usage() {
    cat <<USAGE
Usage: $(basename "$0") [--runtime podman|docker] [--target <name>]

Targets:
  fedora-42
  fedora-43
  opensuse-leap-15.6
  opensuse-leap-16.0
  ubuntu-24.04
  all
USAGE
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --runtime)
            runtime=${2:?missing runtime}
            shift 2
            ;;
        --target)
            target=${2:?missing target}
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

case "$runtime" in
    podman|docker) ;;
    *)
        echo "Unsupported runtime: $runtime" >&2
        exit 1
        ;;
esac

all_targets=(
    fedora-42
    fedora-43
    opensuse-leap-15.6
    opensuse-leap-16.0
    ubuntu-24.04
)

if [[ "$target" == "all" ]]; then
    selected_targets=("${all_targets[@]}")
else
    selected_targets=("$target")
fi

check_target_name() {
    local name=$1
    local found=0
    for t in "${all_targets[@]}"; do
        if [[ "$t" == "$name" ]]; then
            found=1
            break
        fi
    done
    if [[ $found -ne 1 ]]; then
        echo "Unknown target: $name" >&2
        exit 1
    fi
}

for t in "${selected_targets[@]}"; do
    check_target_name "$t"
done

if ! command -v "$runtime" >/dev/null 2>&1; then
    echo "Error: container runtime not found: $runtime" >&2
    exit 127
fi

echo "==> Checking container runtime: $runtime"
if "$runtime" info >/dev/null; then
    echo "[OK] Container runtime is usable: $runtime"
else
    status=$?
    echo "[ERROR] Container runtime preflight failed: $runtime info" >&2
    echo "[ERROR] No container builds or tests were attempted." >&2
    exit "$status"
fi

smoke_cmd=$(cat <<'CMD'
set -euo pipefail
for bin in bwa samtools tabix bgzip python3 Rscript cmake gcc g++; do
    command -v "$bin" >/dev/null
    echo "found $bin: $(command -v "$bin")"
done
python3 --version
Rscript --version
samtools --version | head -n 1
tabix --version | head -n 1
bgzip --version | head -n 1
pkg-config --modversion htslib
CMD
)

for t in "${selected_targets[@]}"; do
    containerfile="$repo_root/container_envs/Containerfile.$t"
    image_tag="sequenza1:$t"

    echo "==> Building $t"
    "$runtime" build -f "$containerfile" -t "$image_tag" "$script_dir"

    echo "==> Smoke checking $t"
    "$runtime" run --rm "$image_tag" bash -lc "$smoke_cmd"
done
