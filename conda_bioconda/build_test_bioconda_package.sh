#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  build_test_bioconda_package.sh [options]

Build and test a local Bioconda-style conda package for sequenza_redesign.

The script keeps the repository clean by staging all generated files in a
temporary workdir under ephemeral_build_testdata/conda_bioconda by default.

Options:
  --work-parent DIR        Parent directory for generated tempdirs
                           (default: ./ephemeral_build_testdata/conda_bioconda)
  --workdir DIR            Use an explicit workdir instead of mktemp
  --keep-workdir           Do not remove the workdir at exit
  --conda EXE              Conda executable for env creation
                           (default: auto-detect conda)
  --conda-build EXE        conda-build executable
                           (default: conda-build, or `conda build`)
  --no-bootstrap-build-env Do not create a temporary conda-build env if
                           conda-build is missing
  --channel NAME           Conda channel; repeatable
                           (default: conda-forge, then bioconda)
  --memory-max SIZE        Memory budget passed to package composition
                           (default: 64G)
  --memory-swap-max SIZE   Swap budget passed to package composition
                           (default: 0)
  --no-memory-limit        Disable memory limiter for package composition
  -h, --help               Show this help

Examples:
  bash conda_bioconda/build_test_bioconda_package.sh
  bash conda_bioconda/build_test_bioconda_package.sh --keep-workdir
  bash conda_bioconda/build_test_bioconda_package.sh --conda /path/to/miniforge/bin/conda
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"

work_parent="${repo_dir}/ephemeral_build_testdata/conda_bioconda"
workdir=""
keep_workdir=0
conda_frontend=""
conda_build_exe=""
bootstrap_build_env=1
memory_max="64G"
memory_swap_max="0"
enable_memory_limit=1
channels=("conda-forge" "bioconda")

while [[ $# -gt 0 ]]; do
  case "$1" in
    --work-parent)
      work_parent="$2"; shift 2 ;;
    --workdir)
      workdir="$2"; shift 2 ;;
    --keep-workdir)
      keep_workdir=1; shift ;;
    --conda)
      conda_frontend="$2"; shift 2 ;;
    --conda-build)
      conda_build_exe="$2"; shift 2 ;;
    --no-bootstrap-build-env)
      bootstrap_build_env=0; shift ;;
    --channel)
      if [[ "${channels[*]}" == "conda-forge bioconda" ]]; then
        channels=()
      fi
      channels+=("$2"); shift 2 ;;
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --no-memory-limit|--no-systemd-limit)
      enable_memory_limit=0; shift ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

check_cmd() {
  local cmd="$1"
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: required command not found: $cmd" >&2
    exit 1
  fi
}

detect_conda_frontend() {
  local candidate
  candidate="conda"
  if command -v "$candidate" >/dev/null 2>&1; then
    printf '%s\n' "$candidate"
    return 0
  fi
  return 1
}

make_channel_args() {
  local channel
  for channel in "$@"; do
    printf '%s\0%s\0' "-c" "$channel"
  done
  for channel in "${channels[@]}"; do
    printf '%s\0%s\0' "-c" "$channel"
  done
}

run_conda_create() {
  local env_prefix="$1"
  shift
  local -a extra_channels=()
  local -a channel_args=()
  local item

  while [[ $# -ge 2 && "$1" == "--extra-channel" ]]; do
    extra_channels+=("$2")
    shift 2
  done

  while IFS= read -r -d '' item; do
    channel_args+=("$item")
  done < <(make_channel_args "${extra_channels[@]}")

  "$conda_frontend" create -y -p "$env_prefix" \
    --override-channels "${channel_args[@]}" "$@"
}

find_conda_build_cmd() {
  if [[ -n "$conda_build_exe" ]]; then
    if ! command -v "$conda_build_exe" >/dev/null 2>&1; then
      echo "Error: --conda-build executable not found: $conda_build_exe" >&2
      exit 1
    fi
    printf '%s\n' "$conda_build_exe"
    return
  fi

  if command -v conda-build >/dev/null 2>&1; then
    printf '%s\n' "conda-build"
    return
  fi

  if command -v conda >/dev/null 2>&1 && conda build --help >/dev/null 2>&1; then
    printf '%s\n' "conda build"
    return
  fi

  if [[ "$bootstrap_build_env" -ne 1 ]]; then
    cat >&2 <<'EOF'
Error: conda-build is not available.
Install it manually, for example:
  conda install -n base -c conda-forge conda-build
or rerun without --no-bootstrap-build-env.
EOF
    exit 1
  fi

  local build_env="${workdir}/conda-build-env"
  echo "[INFO] conda-build not found; creating temporary build-tool env: $build_env" >&2
  run_conda_create "$build_env" conda-build >&2
  printf '%s\n' "${build_env}/bin/conda-build"
}

ensure_compose_r() {
  if command -v R >/dev/null 2>&1; then
    echo "[INFO] Using R for source composition: $(command -v R)"
    return
  fi

  local compose_env="${workdir}/compose-r-env"
  echo "[INFO] R not found on host PATH; creating temporary compose R env: $compose_env"
  run_conda_create "$compose_env" r-base
  export PATH="${compose_env}/bin:${PATH}"
  if ! command -v R >/dev/null 2>&1; then
    echo "Error: R still not found after creating compose R env" >&2
    exit 1
  fi
  echo "[INFO] Using R for source composition: $(command -v R)"
}

write_recipe() {
  local recipe_dir="$1"
  local source_dir="$2"
  local version="$3"

  mkdir -p "$recipe_dir"
  cat >"${recipe_dir}/meta.yaml" <<EOF
{% set version = "${version}" %}

package:
  name: r-sequenza
  version: "{{ version }}"

source:
  path: ${source_dir}

build:
  number: 0
  rpaths:
    - lib/R/lib/
    - lib/

requirements:
  build:
    - {{ compiler('cxx') }}
    - diffutils
    - make
  host:
    - diffutils
    - htslib
    - r-base
    - zlib
  run:
    - htslib
    - r-base
    - zlib

test:
  requires:
    - diffutils
  commands:
    - "\$R -e \"library('sequenza')\""

about:
  home: https://sequenzatools.bitbucket.io
  license: GPL-3.0-only
  summary: Copy number estimation from tumor genome sequencing data.

extra:
  recipe-maintainers:
    - local
EOF

  cat >"${recipe_dir}/build.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

mkdir -p "${PREFIX}/lib/R/library"
"${R}" CMD INSTALL --build .
EOF
  chmod +x "${recipe_dir}/build.sh"

  cat >"${recipe_dir}/conda_build_config.yaml" <<'EOF'
r_base:
  - 4.6
EOF
}

check_cmd awk
check_cmd bash
check_cmd find
check_cmd sed
check_cmd sort

if [[ -z "$conda_frontend" ]]; then
  if ! conda_frontend="$(detect_conda_frontend)"; then
    cat >&2 <<'EOF'
Error: conda executable not found.
Install Miniforge or another conda distribution.
EOF
    exit 1
  fi
elif ! command -v "$conda_frontend" >/dev/null 2>&1; then
  echo "Error: --conda executable not found: $conda_frontend" >&2
  exit 1
fi

mkdir -p "$work_parent"
if [[ -z "$workdir" ]]; then
  workdir="$(mktemp -d "${work_parent}/build-test.XXXXXXXX")"
else
  mkdir -p "$workdir"
  workdir="$(cd "$workdir" && pwd -P)"
fi
mkdir -p "${workdir}/tmp"
export TMPDIR="${workdir}/tmp"

cleanup() {
  if [[ "$keep_workdir" -eq 1 ]]; then
    echo "[INFO] Keeping workdir: $workdir"
  else
    rm -rf "$workdir"
  fi
}
trap cleanup EXIT

echo "[INFO] Workdir: $workdir"
echo "[INFO] Conda frontend: $conda_frontend"
echo "[INFO] Channels: ${channels[*]}"

ensure_compose_r

compose_args=(
  --workdir "${workdir}/cran-bundle"
  --no-check
  --force
  --memory-max "$memory_max"
  --memory-swap-max "$memory_swap_max"
)
if [[ "$enable_memory_limit" -eq 0 ]]; then
  compose_args+=(--no-memory-limit)
fi

echo "[INFO] Composing CRAN-style source package"
bash "${repo_dir}/compose_sequenza_redesign_cran_bundle.sh" "${compose_args[@]}"

staged_source="${workdir}/cran-bundle/sequenza_redesign"
if [[ ! -f "${staged_source}/DESCRIPTION" ]]; then
  echo "Error: staged source not found: $staged_source" >&2
  exit 1
fi
version="$(awk '/^Version:[[:space:]]*/ { print $2; exit }' "${staged_source}/DESCRIPTION")"
if [[ -z "$version" ]]; then
  echo "Error: could not read package Version from ${staged_source}/DESCRIPTION" >&2
  exit 1
fi

recipe_dir="${workdir}/recipe/r-sequenza"
write_recipe "$recipe_dir" "$staged_source" "$version"
echo "[INFO] Wrote temporary recipe: $recipe_dir"

conda_build_cmd="$(find_conda_build_cmd)"
read -r -a conda_build_cmd_array <<< "$conda_build_cmd"

conda_bld="${workdir}/conda-bld"
conda_croot="${workdir}/conda-croot"
conda_pkgs="${workdir}/conda-pkgs"
mkdir -p "$conda_bld" "$conda_croot" "$conda_pkgs"

channel_args=()
while IFS= read -r -d '' item; do
  channel_args+=("$item")
done < <(make_channel_args)

echo "[INFO] Building conda package"
CONDA_PKGS_DIRS="$conda_pkgs" "${conda_build_cmd_array[@]}" \
  "$recipe_dir" \
  --no-anaconda-upload \
  --override-channels "${channel_args[@]}" \
  --croot "$conda_croot" \
  --output-folder "$conda_bld"

package_path="$(
  find "$conda_bld" -type f \( -name 'r-sequenza-*.conda' -o -name 'r-sequenza-*.tar.bz2' \) \
    | sort \
    | tail -n 1
)"
if [[ -z "$package_path" ]]; then
  echo "Error: conda package was not produced under $conda_bld" >&2
  exit 1
fi
echo "[OK] Built conda package: $package_path"

test_env="${workdir}/test-env"
echo "[INFO] Creating clean conda test env: $test_env"
CONDA_PKGS_DIRS="$conda_pkgs" run_conda_create \
  "$test_env" \
  --extra-channel "file://${conda_bld}" \
  "r-sequenza=${version}"

if [[ ! -x "${test_env}/bin/Rscript" ]]; then
  echo "Error: Rscript not found in test env: ${test_env}/bin/Rscript" >&2
  exit 1
fi

echo "[INFO] Testing R package and conda-resolved dependencies"
"${test_env}/bin/Rscript" - <<'RS'
cat("[INFO] R version:", R.version.string, "\n")
library(sequenza)

cat("[INFO] sequenza version:", as.character(utils::packageVersion("sequenza")), "\n")

ns <- asNamespace("sequenza")
stopifnot(exists("sequenza_core_run_mpile2seqz_binning", envir = ns, inherits = FALSE))
native <- getNativeSymbolInfo("_sequenza_sequenza_core_run_mpile2seqz_binning",
                              PACKAGE = "sequenza")
stopifnot(!is.null(native))

cyto <- sequenza:::get_cytobands("hg38")
stopifnot(is.data.frame(cyto), nrow(cyto) > 0L)
err <- tryCatch({
  sequenza:::get_cytobands("hg19")
  NULL
}, error = conditionMessage)
stopifnot(!is.null(err), grepl("hg38", err, fixed = TRUE))

cat("[OK] conda R dependency smoke passed\n")
RS

echo "[OK] Conda/Bioconda package build and test completed"
