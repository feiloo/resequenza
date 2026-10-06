#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$script_dir/.." && pwd)

runtime="podman"
target="all"
threads=8
min_free_gb=100
reuse_images=0
skip_package_check=0

usage() {
    cat <<USAGE
Usage: $(basename "$0") [options]

Build and smoke-check the selected distro images with a real container runtime,
then run the repository CI suite inside each image with WGS disabled.

Options:
  --runtime podman|docker   Container runtime (default: podman)
  --target NAME            One distro target or all (default: all)
  --threads N              WES worker count passed to ci.sh (default: 8)
  --min-free-gb N          Required host/container free-space reserve (default: 100)
  --reuse-images           Reuse existing image tags instead of rebuilding
  --skip-package-check     Pass --skip-package-check to ci.sh
  -h, --help               Show this help

Targets:
  fedora-42
  fedora-43
  opensuse-leap-15.6
  opensuse-leap-16.0
  ubuntu-24.04
  all

The runtime preflight is mandatory. If the runtime info command fails, this script exits
immediately and does not build an image, create logs, or fall back to another
execution mechanism.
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
        --threads)
            threads=${2:?missing thread count}
            shift 2
            ;;
        --min-free-gb)
            min_free_gb=${2:?missing free-space reserve}
            shift 2
            ;;
        --reuse-images)
            reuse_images=1
            shift
            ;;
        --skip-package-check)
            skip_package_check=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Error: unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

case "$runtime" in
    podman|docker) ;;
    *)
        echo "Error: unsupported runtime: $runtime" >&2
        exit 1
        ;;
esac

if ! [[ "$threads" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
    exit 1
fi
if ! [[ "$min_free_gb" =~ ^[0-9]+$ ]]; then
    echo "Error: --min-free-gb must be an integer >= 0 (got: $min_free_gb)" >&2
    exit 1
fi

all_targets=(
    fedora-42
    fedora-43
    opensuse-leap-15.6
    opensuse-leap-16.0
    ubuntu-24.04
)

target_is_known() {
    local candidate=$1
    local known
    for known in "${all_targets[@]}"; do
        if [[ "$known" == "$candidate" ]]; then
            return 0
        fi
    done
    return 1
}

if [[ "$target" == "all" ]]; then
    selected_targets=("${all_targets[@]}")
elif target_is_known "$target"; then
    selected_targets=("$target")
else
    echo "Error: unknown target: $target" >&2
    exit 1
fi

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

primary_testdata_dir="${repo_root}/primary_testdata"
required_primary_files=(
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai"
    "${primary_testdata_dir}/reference/Homo_sapiens_assembly38.fasta"
    "${primary_testdata_dir}/reference/Homo_sapiens_assembly38.fasta.fai"
)
for path in "${required_primary_files[@]}"; do
    if [[ ! -s "$path" ]]; then
        echo "Error: required primary test input is missing or empty: $path" >&2
        exit 1
    fi
done

available_kb() {
    df -Pk "$repo_root" | awk 'NR == 2 {print $4}'
}

require_free_space() {
    local label=$1
    local required_kb=$((min_free_gb * 1024 * 1024))
    local free_kb
    if [[ "$min_free_gb" -eq 0 ]]; then
        return
    fi
    free_kb=$(available_kb)
    if [[ "$free_kb" -lt "$required_kb" ]]; then
        echo "Error: insufficient free disk before $label" >&2
        echo "Error: available=$((free_kb / 1024 / 1024))G required_reserve=${min_free_gb}G path=$repo_root" >&2
        exit 1
    fi
}

image_exists() {
    local image=$1
    case "$runtime" in
        podman)
            podman image exists "$image"
            ;;
        docker)
            docker image inspect "$image" >/dev/null 2>&1
            ;;
    esac
}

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

echo "==> Building and smoke-checking all selected images"
for distro in "${selected_targets[@]}"; do
    require_free_space "building $distro"
    containerfile="${script_dir}/Containerfile.${distro}"
    image="sequenza1:${distro}"

    if [[ "$reuse_images" -eq 1 ]] && image_exists "$image"; then
        echo "[INFO] Reusing image: $image"
    else
        echo "==> Building $distro"
        "$runtime" build -f "$containerfile" -t "$image" "$script_dir"
    fi

    echo "==> Smoke checking $distro"
    "$runtime" run --rm "$image" bash -lc "$smoke_cmd"
done

case "$runtime" in
    podman)
        repo_mount="${repo_root}:/src:ro"
        primary_mount="${primary_testdata_dir}:/primary_testdata_ro:ro"
        runtime_security_args=(--security-opt label=disable)
        ;;
    docker)
        repo_mount="${repo_root}:/src:ro"
        primary_mount="${primary_testdata_dir}:/primary_testdata_ro:ro"
        runtime_security_args=()
        ;;
esac

inner_cmd=$(cat <<'CMD'
set -euo pipefail
mkdir -p /work/repo
tar \
    --exclude='./.git' \
    --exclude='./.agents' \
    --exclude='./.codex' \
    --exclude='./primary_testdata' \
    --exclude='./ephemeral_build_testdata' \
    --exclude='./external_archive' \
    -C /src -cf - . | tar -C /work/repo -xf -
cd /work/repo
exec bash ci.sh "$@"
CMD
)

ci_args=(
    --threads "$threads"
    --min-free-gb "$min_free_gb"
    --primary-testdata /primary_testdata_ro
    --work-dir /work/repo/ephemeral_build_testdata
    --skip-downloads
    --skip-wgs
    --no-memory-limit
)
if [[ "$skip_package_check" -eq 1 ]]; then
    ci_args+=(--skip-package-check)
fi

echo "==> Running non-WGS CI in all selected images"
for distro in "${selected_targets[@]}"; do
    require_free_space "running non-WGS CI for $distro"
    image="sequenza1:${distro}"
    echo "==> Non-WGS CI: $distro"
    "$runtime" run --rm \
        "${runtime_security_args[@]}" \
        -v "$repo_mount" \
        -v "$primary_mount" \
        "$image" \
        bash -lc "$inner_cmd" container-non-wgs-ci "${ci_args[@]}"
done

echo "[OK] Non-WGS container CI completed for: ${selected_targets[*]}"
