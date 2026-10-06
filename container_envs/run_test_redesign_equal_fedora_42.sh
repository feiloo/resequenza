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
of the repository, then overlays the host working-tree versions of the equality
harness scripts into that clone. Only \`primary_testdata\` is reused from the
host, mounted read-only at an external path. Host \`ephemeral_build_testdata\`
is not mounted into the container.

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
if [[ ! -d "${primary_testdata_dir}" ]]; then
    echo "Missing primary testdata directory: ${primary_testdata_dir}" >&2
    exit 1
fi

host_r_lib_root="${repo_root}/ephemeral_build_testdata/r_libs"
host_old_lib="${host_r_lib_root}/old_sequenza_300"
host_redesign_lib="${host_r_lib_root}/redesign_sequenza_300"

pkg_version_from_lib() {
    local lib_dir=$1
    local pkg_name=$2
    local desc_path="${lib_dir}/${pkg_name}/DESCRIPTION"
    if [[ ! -f "${desc_path}" ]]; then
        return 0
    fi
    awk -F': *' '/^Version: / { print $2; exit }' "${desc_path}"
}

first_nonempty() {
    local val
    for val in "$@"; do
        if [[ -n "${val}" ]]; then
            printf '%s' "${val}"
            return 0
        fi
    done
    return 0
}

host_pbapply_version=$(
    first_nonempty \
        "$(pkg_version_from_lib "${host_old_lib}" pbapply)" \
        "$(pkg_version_from_lib "${host_redesign_lib}" pbapply)"
)
host_squash_version=$(
    first_nonempty \
        "$(pkg_version_from_lib "${host_old_lib}" squash)"
)
host_readr_version=$(
    first_nonempty \
        "$(pkg_version_from_lib "${host_old_lib}" readr)"
)

required_primary_files=(
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
    "${primary_testdata_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai"
    "${primary_testdata_dir}/reference/Homo_sapiens_assembly38.fasta"
)
for f in "${required_primary_files[@]}"; do
    if [[ ! -s "${f}" ]]; then
        echo "Missing required primary testdata file: ${f}" >&2
        exit 1
    fi
done

overlay_files=(
    "test_redesign_equal.sh"
    "run_sequenza_redesign.sh"
    "run_sequenza_cnv.sh"
    "compose_sequenza_redesign_cran_bundle.sh"
    "scripts/hash_source_tree.sh"
    "scripts/sequenza_core_build_hash.sh"
    "scripts/build_sequenza_core.sh"
    "scripts/prepare_packaged_cytobands.sh"
    "scripts/verify_sha256_manifest.sh"
    "sequenza-utils_redesign/sequenza_core/src/core.cpp"
    "sequenza-utils_redesign/sequenza_core/src/parsers.cpp"
    "sequenza-utils_redesign/test/test_commands.py"
    "sequenza-utils_redesign/test/test_pileup.py"
    "sequenza_redesign/src/core_bindings.cpp"
    "sequenza_redesign/tests/testthat.R"
    "sequenza_redesign/tests/testthat/test.sequenza_core_bindings.R"
)

if git -C "${repo_root}" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    if [[ -n "$(git -C "${repo_root}" status --porcelain --untracked-files=no)" ]]; then
        echo "[WARN] Repository has uncommitted tracked changes." >&2
        echo "[WARN] The container run will clone committed content, then overlay these host working-tree files:" >&2
        printf '  - %s\n' "${overlay_files[@]}" >&2
    fi
fi

containerfile="${repo_root}/container_envs/Containerfile.fedora-42"

if [[ ${rebuild_image} -eq 1 ]] || ! image_exists "${image_tag}"; then
    echo "[INFO] Building ${image_tag}"
    "${runtime}" build -f "${containerfile}" -t "${image_tag}" "${script_dir}"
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

inner_script_rel="ephemeral_build_testdata/container_run_test_redesign_equal_fedora_42.sh"
inner_script_host="${repo_root}/${inner_script_rel}"
mkdir -p "$(dirname "${inner_script_host}")"
cat > "${inner_script_host}" <<EOF
#!/usr/bin/env bash
set -euo pipefail

git clone --no-hardlinks /src /work/repo >/dev/null
EOF
for rel in "${overlay_files[@]}"; do
    printf 'cp /src/%s /work/repo/%s\n' "${rel}" "${rel}" >> "${inner_script_host}"
done
cat >> "${inner_script_host}" <<EOF
cd /work/repo
mkdir -p /work/repo/ephemeral_build_testdata/r_libs/old_sequenza_300 /work/repo/ephemeral_build_testdata/r_libs/redesign_sequenza_300
HOST_PBAPPLY_VERSION='${host_pbapply_version}' \\
HOST_SQUASH_VERSION='${host_squash_version}' \\
HOST_READR_VERSION='${host_readr_version}' \\
Rscript --vanilla - /work/repo/ephemeral_build_testdata/r_libs/old_sequenza_300 /work/repo/ephemeral_build_testdata/r_libs/redesign_sequenza_300 <<'RS'
args <- commandArgs(trailingOnly = TRUE)
old_lib <- args[[1]]
redesign_lib <- args[[2]]
old_versions <- c(
  pbapply = Sys.getenv("HOST_PBAPPLY_VERSION"),
  squash = Sys.getenv("HOST_SQUASH_VERSION"),
  readr = Sys.getenv("HOST_READR_VERSION")
)
redesign_versions <- character()
hard_dep_types <- c("Depends", "Imports", "LinkingTo")
repos <- getOption("repos")
repos_cran <- if (!is.null(repos) && ("CRAN" %in% names(repos))) unname(repos["CRAN"]) else ""
if (is.null(repos) || !("CRAN" %in% names(repos)) || identical(repos_cran, "@CRAN@") || !nzchar(repos_cran)) {
  repos["CRAN"] <- "https://cloud.r-project.org"
}
options(repos = repos)
installed_version <- function(lib_dir, pkg) {
  ip <- tryCatch(installed.packages(lib.loc = lib_dir), error = function(e) NULL)
  if (is.null(ip) || !(pkg %in% rownames(ip))) {
    return("")
  }
  as.character(ip[pkg, "Version"])
}
ensure_pkg <- function(lib_dir, pkg, target_version) {
  if (!nzchar(target_version)) {
    return(invisible(TRUE))
  }
  current <- installed_version(lib_dir, pkg)
  if (identical(current, target_version)) {
    cat("[INFO] Container lib already has", pkg, target_version, "in", lib_dir, "\n")
    return(invisible(TRUE))
  }
  cat("[INFO] Preseeding", pkg, "target", target_version, "into", lib_dir, "from CRAN\n")
  install.packages(pkg, lib = lib_dir, dependencies = hard_dep_types)
  current <- installed_version(lib_dir, pkg)
  if (!identical(current, target_version)) {
    cat("[WARN] Installed", pkg, "version", current, "but host target is", target_version, "- trying exact tarball\n")
    urls <- c(
      sprintf("%s/src/contrib/%s_%s.tar.gz", repos["CRAN"], pkg, target_version),
      sprintf("%s/src/contrib/Archive/%s/%s_%s.tar.gz", repos["CRAN"], pkg, pkg, target_version)
    )
    exact_ok <- FALSE
    for (u in urls) {
      tryCatch(
        install.packages(u, repos = NULL, type = "source", lib = lib_dir),
        error = function(e) NULL
      )
      current <- installed_version(lib_dir, pkg)
      if (identical(current, target_version)) {
        exact_ok <- TRUE
        break
      }
    }
    if (!exact_ok) {
      stop(sprintf("installed %s version %s in %s, expected host version %s", pkg, current, lib_dir, target_version))
    }
  }
}
dir.create(old_lib, recursive = TRUE, showWarnings = FALSE)
dir.create(redesign_lib, recursive = TRUE, showWarnings = FALSE)
for (pkg in names(old_versions)) {
  ensure_pkg(old_lib, pkg, old_versions[[pkg]])
}
for (pkg in names(redesign_versions)) {
  ensure_pkg(redesign_lib, pkg, redesign_versions[[pkg]])
}
RS
bash test_redesign_equal.sh \\
  --tumor-bam /primary_testdata_ro/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam \\
  --normal-bam /primary_testdata_ro/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam \\
  --reference /primary_testdata_ro/reference/Homo_sapiens_assembly38.fasta \\
  --sex female \\
  "\$@"
EOF
chmod +x "${inner_script_host}"

echo "[INFO] Running test_redesign_equal.sh in ${image_tag}"
"${runtime}" run --rm \
    -v "${repo_mount}" \
    -v "${primary_mount}" \
    "${image_tag}" \
    bash "/src/${inner_script_rel}" "$@"
