#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  compose_sequenza_redesign_cran_bundle.sh [options]

Compose a CRAN-style staged copy of sequenza_redesign under
ephemeral_build_testdata/, inject sequenza_core source into that staged copy,
and build the staged package with R CMD build. Optionally install the built
tarball too.

Options:
  --package-src DIR   Source package dir (default: ./sequenza_redesign)
  --core-src DIR      sequenza_core source dir
                      Default detection order:
                        1) ./sequenza_core
                        2) ./sequenza-utils_redesign/sequenza_core
  --workdir DIR       Staging root dir
                      (default: ./ephemeral_build_testdata/sequenza_redesign_cran_bundle)
  --install-lib DIR   Optional R library dir for R CMD INSTALL of built tarball
  --check-lib DIR     R library dir visible to R CMD check
                      (default: ./ephemeral_build_testdata/r_libs/redesign_sequenza_300)
  --no-check          Skip the default strict R CMD check --as-cran step
  --memory-max SIZE   Process-tree memory budget where supported
                      (default: 64G)
  --memory-swap-max N Swap budget where supported (default: 0)
  --no-memory-limit   Disable memory limiting
  --force             Replace an existing staged package dir
  -h, --help          Show this help

Behavior:
  - Copies sequenza_redesign into the workdir
  - Verifies the committed UCSC cytoband source checksum and deterministically
    regenerates the minimized package artifact
  - Removes external-link configure/Makevars from the staged copy
  - Vendors sequenza_core source only into the staged copy under src/
  - Writes src/Makevars and src/Makevars.win for in-package compilation
  - Rewrites SystemRequirements in the staged DESCRIPTION to remove the
    prebuilt-library requirement
  - Runs R CMD build on the staged package
  - Runs R CMD check --as-cran on the built tarball by default
  - Optionally runs R CMD INSTALL on the built tarball
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
script_path="${script_dir}/$(basename "${BASH_SOURCE[0]}")"
original_args=("$@")

package_src="${script_dir}/sequenza_redesign"
core_src=""
workdir="${script_dir}/ephemeral_build_testdata/sequenza_redesign_cran_bundle"
install_lib=""
check_lib="${script_dir}/ephemeral_build_testdata/r_libs/redesign_sequenza_300"
run_check=1
force=0
memory_max="64G"
memory_swap_max="0"
enable_memory_limit=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --package-src)
      package_src="$2"; shift 2 ;;
    --core-src)
      core_src="$2"; shift 2 ;;
    --workdir)
      workdir="$2"; shift 2 ;;
    --install-lib)
      install_lib="$2"; shift 2 ;;
    --check-lib)
      check_lib="$2"; shift 2 ;;
    --no-check)
      run_check=0; shift ;;
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --no-memory-limit|--no-systemd-limit)
      enable_memory_limit=0; shift ;;
    --force)
      force=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
    exit 1
  fi
}

check_dir() {
  local d="$1"
  if [[ ! -d "$d" ]]; then
    echo "Error: directory not found: $d" >&2
    exit 1
  fi
}

check_file() {
  local f="$1"
  if [[ ! -f "$f" ]]; then
    echo "Error: file not found: $f" >&2
    exit 1
  fi
}

detect_core_src() {
  local candidate
  for candidate in \
    "${script_dir}/sequenza_core" \
    "${script_dir}/sequenza-utils_redesign/sequenza_core"
  do
    if [[ -d "$candidate/include/sequenza_core" && -f "$candidate/src/core.cpp" ]]; then
      printf '%s\n' "$candidate"
      return 0
    fi
  done
  return 1
}

write_staged_makevars() {
  local out="$1"
  cat >"$out" <<'EOF'
CXX_STD = CXX17

SEQUENZA_CORE_DIR = sequenza_core

PKG_CPPFLAGS = -I$(SEQUENZA_CORE_DIR)/include -I$(SEQUENZA_CORE_DIR)/src
PKG_LIBS = -lhts -lz

OBJECTS = core_bindings.o sequenza_core_core.o sequenza_core_parsers.o

all: $(SHLIB)

sequenza_core_core.o: $(SEQUENZA_CORE_DIR)/src/core.cpp
	$(CXX) $(ALL_CPPFLAGS) $(ALL_CXXFLAGS) -c $< -o $@

sequenza_core_parsers.o: $(SEQUENZA_CORE_DIR)/src/parsers.cpp
	$(CXX) $(ALL_CPPFLAGS) $(ALL_CXXFLAGS) -c $< -o $@
EOF
}

check_cmd R
check_cmd Rscript
check_cmd sed
check_cmd cp
check_cmd sha256sum
check_file "${script_dir}/scripts/prepare_packaged_cytobands.sh"

if [[ "$enable_memory_limit" -eq 1 && "${SEQUENZA_MEMORY_LIMITED:-0}" != "1" ]]; then
  check_file "${script_dir}/scripts/run_with_memory_limit.sh"
  exec "${script_dir}/scripts/run_with_memory_limit.sh" \
    --memory-max "$memory_max" \
    --memory-swap-max "$memory_swap_max" \
    --label "sequenza-redesign-cran-bundle" \
    -- "$script_path" "${original_args[@]}"
fi

check_dir "$package_src"
check_file "${package_src}/DESCRIPTION"
check_file "${package_src}/NAMESPACE"
check_file "${package_src}/src/core_bindings.cpp"
package_src="$(cd "$package_src" && pwd -P)"

if [[ -z "$core_src" ]]; then
  if ! core_src="$(detect_core_src)"; then
    echo "Error: could not detect sequenza_core source dir." >&2
    echo "Use --core-src DIR." >&2
    exit 1
  fi
fi

check_dir "$core_src"
check_file "${core_src}/include/sequenza_core/core.hpp"
check_file "${core_src}/src/core.cpp"
check_file "${core_src}/src/parsers.cpp"
check_file "${core_src}/src/parsers.h"
core_src="$(cd "$core_src" && pwd -P)"

mkdir -p "$workdir"
workdir="$(cd "$workdir" && pwd -P)"
distdir="${workdir}/dist"
mkdir -p "$distdir"

raw_cytobands="${package_src}/cytobands/source/hg38/cytoBand.txt.gz"
raw_cytobands_checksum="${raw_cytobands}.sha256"
prepare_cytobands_script="${package_src}/data-raw/prepare-cytobands.R"
committed_cytobands="${package_src}/R/hg38-cytobands-minimal.R"
prepared_dir="${workdir}/prepared-cytobands"
prepared_cytobands="${prepared_dir}/hg38-cytobands-minimal.R"

check_file "$raw_cytobands"
check_file "$raw_cytobands_checksum"
check_file "$prepare_cytobands_script"
check_file "$committed_cytobands"
mkdir -p "$prepared_dir"
"${script_dir}/scripts/prepare_packaged_cytobands.sh" \
  "$package_src" "$prepared_cytobands"

stage_pkg_dir="${workdir}/$(basename "$package_src")"
if [[ -e "$stage_pkg_dir" ]]; then
  if [[ "$force" -ne 1 ]]; then
    echo "Error: staged package dir already exists: $stage_pkg_dir" >&2
    echo "Use --force to replace it." >&2
    exit 1
  fi
  rm -rf "$stage_pkg_dir"
fi

echo "[INFO] Staging package copy: $stage_pkg_dir"
cp -a "$package_src" "$stage_pkg_dir"
cp "$prepared_cytobands" "${stage_pkg_dir}/R/hg38-cytobands-minimal.R"
mkdir -p "${stage_pkg_dir}/inst/cytobands/metadata"
cp "${package_src}/cytobands/README.md" \
  "${stage_pkg_dir}/inst/cytobands/metadata/README.md"
cp "$raw_cytobands_checksum" \
  "${stage_pkg_dir}/inst/cytobands/metadata/cytoBand.txt.gz.sha256"

# Source package stage must be rebuilt from source in every environment.
# Strip any accidentally present local build artefacts from the copied tree.
find "${stage_pkg_dir}/src" -maxdepth 1 -type f \
  \( -name '*.o' -o -name '*.so' -o -name '*.a' -o -name '*.dll' -o -name '*.dylib' \) \
  -delete

echo "[INFO] Composing sequenza_core source from: $core_src"
rm -f "${stage_pkg_dir}/configure" \
      "${stage_pkg_dir}/src/Makevars" \
      "${stage_pkg_dir}/src/Makevars.in" \
      "${stage_pkg_dir}/src/Makevars.win" \
      "${stage_pkg_dir}/R/sysdata.rda"
rm -rf "${stage_pkg_dir}/src/sequenza_core"
cp -a "$core_src" "${stage_pkg_dir}/src/sequenza_core"

write_staged_makevars "${stage_pkg_dir}/src/Makevars"
cp "${stage_pkg_dir}/src/Makevars" "${stage_pkg_dir}/src/Makevars.win"

sed -i \
  's/^SystemRequirements:.*/SystemRequirements: C++17, zlib, HTSlib, tabix/' \
  "${stage_pkg_dir}/DESCRIPTION"

echo "[INFO] Building CRAN-style source tarball"
(
  cd "$distdir"
  R CMD build "$stage_pkg_dir"
)

tarball="$(find "$distdir" -maxdepth 1 -type f -name 'sequenza_*.tar.gz' | sort | tail -n 1)"
if [[ -z "$tarball" ]]; then
  echo "Error: R CMD build did not produce a tarball under $distdir" >&2
  exit 1
fi

echo "[OK] Built tarball: $tarball"
echo "[OK] Staged package dir: $stage_pkg_dir"

if [[ -n "$install_lib" ]]; then
  mkdir -p "$install_lib"
  echo "[INFO] Installing built tarball into: $install_lib"
  R CMD INSTALL --library="$install_lib" "$tarball"
  echo "[OK] Installed tarball into: $install_lib"
fi

if [[ "$run_check" -eq 1 ]]; then
  checkdir="${workdir}/check"
  mkdir -p "$checkdir"
  echo "[INFO] Running strict R CMD check --as-cran"
  echo "[INFO] R CMD check library: $check_lib"
  mkdir -p "$check_lib"
  echo "[INFO] Ensuring build/test-only dependency: testthat"
  R_LIBS_USER="$check_lib" R_LIBS="$check_lib" R_LIBS_SITE="" \
    Rscript --vanilla - "$check_lib" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]
if (!requireNamespace("testthat", quietly = TRUE, lib.loc = lib_dir)) {
    repos <- getOption("repos")
    cran_repo <- if (!is.null(repos) && "CRAN" %in% names(repos)) {
        unname(repos[["CRAN"]])
    } else {
        ""
    }
    if (!nzchar(cran_repo) || identical(cran_repo, "@CRAN@")) {
        repos <- c(CRAN = "https://cloud.r-project.org")
    }
    install.packages(
        "testthat",
        lib = lib_dir,
        repos = repos,
        dependencies = c("Depends", "Imports", "LinkingTo")
    )
}
if (!requireNamespace("testthat", quietly = TRUE, lib.loc = lib_dir)) {
    stop("testthat is required for strict package checking")
}
RS
  (
    cd "$checkdir"
    R_LIBS_USER="$check_lib" R_LIBS="$check_lib" R_LIBS_SITE="" \
      _R_CHECK_FORCE_SUGGESTS_=true R CMD check --as-cran "$tarball"
  )
  echo "[OK] R CMD check --as-cran completed"
fi
