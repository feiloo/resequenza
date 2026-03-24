#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$script_dir/.." && pwd)

runtime="podman"
image_tag="sequenza1:fedora-42"
rebuild_image=0

usage() {
    cat <<USAGE
Usage: $(basename "$0") [--runtime podman|docker] [--rebuild-image] [--] [test_redesign_equal args...]

Runs \`test_redesign_equal.sh\` inside the Fedora 42 container against a clean clone
of the repository. Only \`primary_testdata\` is reused from the host, mounted
read-only at an external path. Host \`ephemeral_build_testdata\` is not mounted
into the container.

Examples:
  bash container_envs/run_test_redesign_equal_fedora_42.sh
  bash container_envs/run_test_redesign_equal_fedora_42.sh -- --wipe-cache
  bash container_envs/run_test_redesign_equal_fedora_42.sh --runtime docker -- --force
USAGE
}

image_exists() {
    local tag=$1
    case "$runtime" in
        podman)
            podman image exists "$tag"
            ;;
        docker)
            docker image inspect "$tag" >/dev/null 2>&1
            ;;
        *)
            echo "Unsupported runtime: $runtime" >&2
            return 1
            ;;
    esac
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --runtime)
            runtime=${2:?missing runtime}
            shift 2
            ;;
        --rebuild-image)
            rebuild_image=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            break
            ;;
        *)
            break
            ;;
    esac
done

case "$runtime" in
    podman|docker) ;;
    *)
        echo "Unsupported runtime: $runtime" >&2
        usage >&2
        exit 1
        ;;
esac

primary_testdata_dir="${repo_root}/primary_testdata"
if [[ ! -d "${primary_testdata_dir}" ]]; then
    echo "Missing primary testdata directory: ${primary_testdata_dir}" >&2
    exit 1
fi

required_primary_files=(
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
    "${primary_testdata_dir}/reference/Homo_sapiens_assembly38.fasta"
)
for f in "${required_primary_files[@]}"; do
    if [[ ! -s "${f}" ]]; then
        echo "Missing required primary testdata file: ${f}" >&2
        exit 1
    fi
done

if git -C "${repo_root}" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    if [[ -n "$(git -C "${repo_root}" status --porcelain --untracked-files=no)" ]]; then
        echo "[WARN] Repository has uncommitted tracked changes." >&2
        echo "[WARN] The container run uses a clean git clone of committed content only." >&2
    fi
fi

containerfile="${repo_root}/container_envs/Containerfile.fedora-42"

if [[ ${rebuild_image} -eq 1 ]] || ! image_exists "${image_tag}"; then
    echo "[INFO] Building ${image_tag}"
    "${runtime}" build -f "${containerfile}" -t "${image_tag}" "${repo_root}"
fi

case "$runtime" in
    podman)
        repo_mount="${repo_root}:/src:ro,z"
        primary_mount="${primary_testdata_dir}:/primary_testdata_ro:ro,z"
        ;;
    docker)
        repo_mount="${repo_root}:/src:ro"
        primary_mount="${primary_testdata_dir}:/primary_testdata_ro:ro"
        ;;
esac

inner_cmd=$'set -euo pipefail\n'
inner_cmd+=$'git clone --no-hardlinks /src /work/repo >/dev/null\n'
inner_cmd+=$'cd /work/repo\n'
inner_cmd+=$'bash test_redesign_equal.sh \\\n'
inner_cmd+=$'  --tumor-bam /primary_testdata_ro/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam \\\n'
inner_cmd+=$'  --normal-bam /primary_testdata_ro/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam \\\n'
inner_cmd+=$'  --reference /primary_testdata_ro/reference/Homo_sapiens_assembly38.fasta \\\n'
inner_cmd+=$'  "$@"\n'

echo "[INFO] Running test_redesign_equal.sh in ${image_tag}"
"${runtime}" run --rm \
    -v "${repo_mount}" \
    -v "${primary_mount}" \
    "${image_tag}" \
    bash -lc "${inner_cmd}" container-bash "$@"
