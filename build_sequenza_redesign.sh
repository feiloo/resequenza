#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  build_sequenza_redesign.sh <target>

Targets:
  build-sequenza-core       Build the native sequenza_core static library
  prepare-cytobands         Verify and minimize the committed hg38 cytobands
  merge-minimized-cytobands Stage a bundled sequenza_redesign source tree and
                            merge the minimized cytobands artifact into it
  build-sequenza-redesign   Run all prior steps and build the staged R package
  all                       Alias for build-sequenza-redesign

Behavior:
  - Uses the committed raw UCSC hg38 cytobands source artifact
  - Verifies its checksum before preparing the minimized artifact
  - Vendors sequenza_core source into the staged R package
  - Merges the minimized cytobands source into the staged package under R/
  - Builds the staged package with R CMD build
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
package_src="${script_dir}/sequenza_redesign"
core_project_dir="${script_dir}/sequenza-utils_redesign"
core_src="${script_dir}/sequenza-utils_redesign/sequenza_core"
workdir="${script_dir}/ephemeral_build_testdata/sequenza_redesign_build"
raw_cytobands="${package_src}/cytobands/source/hg38/cytoBand.txt.gz"
raw_checksum="${package_src}/cytobands/source/hg38/cytoBand.txt.gz.sha256"
prepared_cytobands="${workdir}/cytobands/hg38-cytobands-minimal.R"
stage_pkg_dir="${workdir}/stage/sequenza_redesign"
distdir="${workdir}/dist"

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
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

check_dir() {
  local d="$1"
  if [[ ! -d "$d" ]]; then
    echo "Error: directory not found: $d" >&2
    exit 1
  fi
}

write_staged_makevars() {
  local out="$1"
  cat >"$out" <<'EOF'
CXX_STD = CXX17

SEQUENZA_CORE_DIR = sequenza_core

PKG_CPPFLAGS = -I$(SEQUENZA_CORE_DIR)/include -I$(SEQUENZA_CORE_DIR)/src
PKG_LIBS = -lz

OBJECTS = core_bindings.o sequenza_core_core.o sequenza_core_parsers.o

.DEFAULT_GOAL := all
all: $(SHLIB)

sequenza_core_core.o: $(SEQUENZA_CORE_DIR)/src/core.cpp
	$(CXX) $(ALL_CPPFLAGS) $(ALL_CXXFLAGS) -c $< -o $@

sequenza_core_parsers.o: $(SEQUENZA_CORE_DIR)/src/parsers.cpp
	$(CXX) $(ALL_CPPFLAGS) $(ALL_CXXFLAGS) -c $< -o $@
EOF
}

build_sequenza_core() {
  check_cmd cmake
  check_dir "${core_project_dir}"
  check_dir "${core_src}"
  echo "[INFO] Building sequenza_core"
  (
    cd "${core_project_dir}"
    cmake --preset sequenza-core
    cmake --build --preset sequenza-core
  )
}

prepare_cytobands() {
  check_cmd sha256sum
  check_cmd Rscript
  check_file "${raw_cytobands}"
  check_file "${raw_checksum}"
  check_file "${package_src}/data-raw/prepare-cytobands.R"

  mkdir -p "$(dirname "${prepared_cytobands}")"

  echo "[INFO] Verifying committed hg38 cytobands checksum"
  (
    cd "$(dirname "${raw_cytobands}")"
    sha256sum -c "$(basename "${raw_checksum}")"
  )

  echo "[INFO] Preparing minimized cytobands"
  Rscript "${package_src}/data-raw/prepare-cytobands.R" \
    "${raw_cytobands}" \
    "${prepared_cytobands}"
}

merge_minimized_cytobands() {
  check_cmd cp
  check_cmd sed
  check_file "${prepared_cytobands}"
  check_dir "${package_src}"
  check_dir "${core_src}"

  mkdir -p "${workdir}/stage" "${distdir}"
  rm -rf "${stage_pkg_dir}"

  echo "[INFO] Staging sequenza_redesign source"
  cp -a "${package_src}" "${stage_pkg_dir}"

  rm -f "${stage_pkg_dir}/configure" \
        "${stage_pkg_dir}/src/Makevars" \
        "${stage_pkg_dir}/src/Makevars.in" \
        "${stage_pkg_dir}/src/Makevars.win" \
        "${stage_pkg_dir}/src/"*.o \
        "${stage_pkg_dir}/src/"*.so \
        "${stage_pkg_dir}/R/sysdata.rda"
  rm -rf "${stage_pkg_dir}/src/sequenza_core"
  cp -a "${core_src}" "${stage_pkg_dir}/src/sequenza_core"

  write_staged_makevars "${stage_pkg_dir}/src/Makevars"
  cp "${stage_pkg_dir}/src/Makevars" "${stage_pkg_dir}/src/Makevars.win"

  sed -i \
    's/^SystemRequirements:.*/SystemRequirements: C++17, zlib/' \
    "${stage_pkg_dir}/DESCRIPTION"

  mkdir -p "${stage_pkg_dir}/inst/cytobands/metadata"
  cp "${prepared_cytobands}" \
    "${stage_pkg_dir}/R/hg38-cytobands-minimal.R"
  cp "${package_src}/cytobands/README.md" \
    "${stage_pkg_dir}/inst/cytobands/metadata/README.md"
  cp "${raw_checksum}" \
    "${stage_pkg_dir}/inst/cytobands/metadata/cytoBand.txt.gz.sha256"

  echo "[OK] Staged package with minimized cytobands: ${stage_pkg_dir}"
}

build_sequenza_redesign() {
  check_cmd R
  build_sequenza_core
  prepare_cytobands
  merge_minimized_cytobands

  mkdir -p "${distdir}"
  echo "[INFO] Building staged sequenza_redesign package"
  (
    cd "${distdir}"
    R CMD build "${stage_pkg_dir}"
  )
  echo "[OK] Built tarballs in ${distdir}"
}

target="${1:-}"
case "${target}" in
  build-sequenza-core)
    build_sequenza_core
    ;;
  prepare-cytobands)
    prepare_cytobands
    ;;
  merge-minimized-cytobands)
    prepare_cytobands
    merge_minimized_cytobands
    ;;
  build-sequenza-redesign|all)
    build_sequenza_redesign
    ;;
  -h|--help|"")
    usage
    exit 0
    ;;
  *)
    echo "Error: unknown target '${target}'" >&2
    usage >&2
    exit 1
    ;;
esac
