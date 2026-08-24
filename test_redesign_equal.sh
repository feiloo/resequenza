#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  test_redesign_equal.sh [options]

Run baseline (run_sequenza_cnv.sh) vs redesign (run_sequenza_redesign.sh)
and compare key result files for equality.

Defaults assume this repository layout and WES demo BAMs.

Options:
  --tumor-bam FILE       Tumor BAM
                         (default: primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam)
  --normal-bam FILE      Normal BAM
                         (default: primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam)
  --reference FILE       Reference FASTA
                         (default: primary_testdata/reference/Homo_sapiens_assembly38.fasta)
  --old-sequenza-src DIR Old/reference sequenza source dir (default: sequenza)
  --new-sequenza-src DIR Redesign sequenza source dir (default: sequenza_redesign)
  --new-sequenza-utils-src DIR
                         Redesign sequenza-utils source dir (default: sequenza-utils_redesign)
  --sample-id ID         Sample id/prefix (default: tumor_vs_normal)
  --assembly NAME        Genome assembly / cytoband set for segmentation
                         (default: hg38)
  --sex female|male      Required normal sex-chromosome copy-number model
  --threads N            Threads/workers (default: 20)
  --bin-width N          seqz binning window (default: 50)
  --old-outdir DIR       Baseline output directory (default: ephemeral_build_testdata/out_wes_old300)
  --new-outdir DIR       Redesign output directory (default: ephemeral_build_testdata/out_wes_redesign300)
  --tmpdir DIR           Temporary working directory (default: ephemeral_build_testdata/tmp/redesign_equal)
  --cache-r-lib DIR      Optional shared cache lib to copy packages from first
                         (default: ephemeral_build_testdata/r_libs/cache)
  --old-copynumber-src DIR
                         Local copynumber source dir for baseline (default: copynumber)
  --copynumber-src DIR   Legacy alias for --old-copynumber-src
  --old-r-lib DIR        R library for baseline run (default: ephemeral_build_testdata/r_libs/old_sequenza_300)
  --new-r-lib DIR        R library for redesign run (default: ephemeral_build_testdata/r_libs/redesign_sequenza_300)
  --memory-max SIZE      Process-tree memory budget where supported
                         (default: 64G)
  --memory-swap-max N    Swap budget where supported (default: 0)
  --no-memory-limit      Disable memory limiting
  --min-free-gb N        Required free disk reserve before pileup work
                         and pileup merge (default: 20; 0 disables)
  --alt-slpp-abs-tol X   Absolute tolerance for SLPP numeric drift in
                         alternative_solutions comparison (default: 0.01)
  --wipe-cache           Remove cached seqz/results artifacts before running
  --wipe-caches          Alias of --wipe-cache
  --wipe-pileups         Also remove cached normal/tumor pileups
  --deps-only            Install deps + sequenza in old/new libs, then exit
  --force                Re-run all steps even if cached outputs exist
  -h, --help             Show this help

Behavior:
  - Installs missing R deps separately for old and redesign libs.
  - Pins old/reference iotools to 0.3-2 for sequenza 3.0.0 compatibility.
  - Reuses cached package dirs from --cache-r-lib when available.
  - --wipe-cache/--wipe-caches removes cached run artifacts (not pileups).
  - --wipe-pileups additionally removes cached pileup artifacts.
  - --force re-runs steps even if cached outputs exist and removes stale
    redesign pileups before rebuilding them.
  - With --deps-only, skips pipeline execution after dependency install.
  - Installs sequenza from each source dir into its corresponding lib.
  - Composes a CRAN-style staged copy of sequenza_redesign with bundled
    sequenza_core source and installs/tests that staged package.
  - Runs old pipeline from BAM inputs.
  - Generates indexed normal/tumor pileups from BAMs.
  - Runs redesign pipeline from those pileups.
  - Enables redesign auto-filtering of non-chr contigs to skip viral/extra
    contigs in these WES test inputs.
  - Compares key text outputs:
      *_segments.txt
      *_mutations.txt
      *_alternative_solutions.txt
      *_confints_CP.txt
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
script_path="${script_dir}/$(basename "${BASH_SOURCE[0]}")"
original_args=("$@")
input_root="${script_dir}/primary_testdata"
work_root="${script_dir}/ephemeral_build_testdata"

tumor_bam="${input_root}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
normal_bam="${input_root}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
reference="${input_root}/reference/Homo_sapiens_assembly38.fasta"
old_sequenza_src="${script_dir}/sequenza"
new_sequenza_src="${script_dir}/sequenza_redesign"
new_sequenza_utils_src="${script_dir}/sequenza-utils_redesign"
compose_redesign_script="${script_dir}/compose_sequenza_redesign_cran_bundle.sh"
sample_id="tumor_vs_normal"
assembly="hg38"
sex=""
threads=20
bin_width=50
old_outdir="${work_root}/out_wes_old300"
new_outdir="${work_root}/out_wes_redesign300"
tmpdir="${work_root}/tmp/redesign_equal"
cache_r_lib="${work_root}/r_libs/cache"
old_copynumber_src="${script_dir}/copynumber"
old_iotools_pin="0.3-2"
old_r_lib="${work_root}/r_libs/old_sequenza_300"
new_r_lib="${work_root}/r_libs/redesign_sequenza_300"
wipe_caches=0
wipe_pileups=0
deps_only=0
force=0
memory_max="64G"
memory_swap_max="0"
enable_memory_limit=1
min_free_gb=20
alt_slpp_abs_tol="0.01"
declare -a pileup_chromosomes=()

detect_sequenza_core_src() {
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

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tumor-bam)
      tumor_bam="$2"; shift 2 ;;
    --normal-bam)
      normal_bam="$2"; shift 2 ;;
    --reference)
      reference="$2"; shift 2 ;;
    --old-sequenza-src)
      old_sequenza_src="$2"; shift 2 ;;
    --new-sequenza-src)
      new_sequenza_src="$2"; shift 2 ;;
    --new-sequenza-utils-src)
      new_sequenza_utils_src="$2"; shift 2 ;;
    --sample-id)
      sample_id="$2"; shift 2 ;;
    --assembly)
      assembly="$2"; shift 2 ;;
    --sex)
      sex="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --bin-width)
      bin_width="$2"; shift 2 ;;
    --old-outdir)
      old_outdir="$2"; shift 2 ;;
    --new-outdir)
      new_outdir="$2"; shift 2 ;;
    --tmpdir)
      tmpdir="$2"; shift 2 ;;
    --cache-r-lib)
      cache_r_lib="$2"; shift 2 ;;
    --old-copynumber-src)
      old_copynumber_src="$2"; shift 2 ;;
    --copynumber-src)
      old_copynumber_src="$2"; shift 2 ;;
    --old-r-lib)
      old_r_lib="$2"; shift 2 ;;
    --new-r-lib)
      new_r_lib="$2"; shift 2 ;;
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --no-memory-limit|--no-systemd-limit)
      enable_memory_limit=0; shift ;;
    --min-free-gb)
      min_free_gb="$2"; shift 2 ;;
    --alt-slpp-abs-tol)
      alt_slpp_abs_tol="$2"; shift 2 ;;
    --wipe-cache|--wipe-caches)
      wipe_caches=1; shift ;;
    --wipe-pileups)
      wipe_pileups=1; shift ;;
    --deps-only)
      deps_only=1; shift ;;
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

if [[ "$deps_only" -eq 0 && -z "$sex" ]]; then
  echo "Error: --sex is required and must be 'female' or 'male'" >&2
  exit 1
fi
if [[ -n "$sex" && "$sex" != "female" && "$sex" != "male" ]]; then
  echo "Error: --sex must be 'female' or 'male' (got: $sex)" >&2
  exit 1
fi

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
    exit 1
  fi
}

check_file() {
  local f="$1"
  if [[ ! -s "$f" ]]; then
    echo "Error: file not found or empty: $f" >&2
    exit 1
  fi
}

has_index() {
  local f="$1"
  [[ -f "${f}.tbi" || -f "${f}.csi" ]]
}

canonical_dir() {
  local dir="$1"
  mkdir -p "$dir"
  (cd "$dir" && pwd -P)
}

assert_under_work_root() {
  local dir="$1"
  local label="$2"
  local abs_dir
  local abs_work_root

  abs_dir="$(canonical_dir "$dir")"
  abs_work_root="$(canonical_dir "$work_root")"
  case "${abs_dir}/" in
    "${abs_work_root}/"*) ;;
    *)
      echo "Error: refusing to wipe ${label} outside ephemeral_build_testdata: $abs_dir" >&2
      echo "Error: expected path below: $abs_work_root" >&2
      exit 1
      ;;
  esac
}

available_kb_for_path() {
  local path="$1"
  df -Pk "$path" | awk 'NR == 2 {print $4}'
}

require_free_space_gb() {
  local path="$1"
  local min_gb="$2"
  local label="$3"
  local available_kb
  local required_kb

  if [[ "$min_gb" -eq 0 ]]; then
    return
  fi

  mkdir -p "$path"
  available_kb="$(available_kb_for_path "$path")"
  required_kb=$((min_gb * 1024 * 1024))
  if [[ "$available_kb" -lt "$required_kb" ]]; then
    echo "Error: insufficient free disk before ${label}" >&2
    echo "Error: available=$((available_kb / 1024 / 1024))G required_reserve=${min_gb}G path=$path" >&2
    echo "Error: clean stale files in ephemeral_build_testdata or rerun with a larger filesystem" >&2
    exit 1
  fi
}

if ! [[ "$min_free_gb" =~ ^[0-9]+$ ]]; then
  echo "Error: --min-free-gb must be an integer >= 0 (got: $min_free_gb)" >&2
  exit 1
fi
if ! [[ "$alt_slpp_abs_tol" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]]; then
  echo "Error: --alt-slpp-abs-tol must be a non-negative number (got: $alt_slpp_abs_tol)" >&2
  exit 1
fi

if [[ "$enable_memory_limit" -eq 1 && "${SEQUENZA_MEMORY_LIMITED:-0}" != "1" ]]; then
  check_file "${script_dir}/scripts/run_with_memory_limit.sh"
  exec "${script_dir}/scripts/run_with_memory_limit.sh" \
    --memory-max "$memory_max" \
    --memory-swap-max "$memory_swap_max" \
    --label "sequenza-redesign-equality-${sample_id}" \
    -- "$script_path" "${original_args[@]}"
fi

memory_limit_child_args=(--memory-max "$memory_max" --memory-swap-max "$memory_swap_max")
if [[ "$enable_memory_limit" -eq 0 ]]; then
  memory_limit_child_args+=(--no-memory-limit)
fi

wipe_run_cache() {
  local outdir="$1"
  local sid="$2"
  local gc_file="${outdir}/seqz/$(basename "$reference").gc${bin_width}.wig.gz"
  local chr

  echo "[INFO] Wiping cached run artifacts in: $outdir"
  rm -f "$gc_file"
  rm -f "${outdir}/seqz/${sid}.seqz" "${outdir}/seqz/${sid}.seqz.tbi" "${outdir}/seqz/${sid}.seqz.csi"
  rm -f "${outdir}/seqz/${sid}.seqz.tmp" "${outdir}/seqz/${sid}.seqz.tmp.tbi" "${outdir}/seqz/${sid}.seqz.tmp.csi"
  rm -f "${outdir}/seqz/${sid}.seqz.gz" "${outdir}/seqz/${sid}.seqz.gz.tbi" "${outdir}/seqz/${sid}.seqz.gz.csi"
  rm -f "${outdir}/seqz/${sid}.seqz.gz.tmp" "${outdir}/seqz/${sid}.seqz.gz.tmp.tbi" "${outdir}/seqz/${sid}.seqz.gz.tmp.csi"
  rm -f "${outdir}/seqz/${sid}.small.seqz" "${outdir}/seqz/${sid}.small.seqz.tbi" "${outdir}/seqz/${sid}.small.seqz.csi"
  rm -f "${outdir}/seqz/${sid}.small.seqz.tmp" "${outdir}/seqz/${sid}.small.seqz.tmp.tbi" "${outdir}/seqz/${sid}.small.seqz.tmp.csi"
  rm -f "${outdir}/seqz/${sid}.small.seqz.gz" "${outdir}/seqz/${sid}.small.seqz.gz.tbi" "${outdir}/seqz/${sid}.small.seqz.gz.csi"
  rm -f "${outdir}/seqz/${sid}.small.seqz.gz.tmp" "${outdir}/seqz/${sid}.small.seqz.gz.tmp.tbi" "${outdir}/seqz/${sid}.small.seqz.gz.tmp.csi"
  for chr in {1..22} X Y; do
    rm -f "${outdir}/seqz/${sid}.small.seqz_chr${chr}"
  done
  rm -f \
    "${outdir}/seqz/${sid}.small.seqz.cache-key" \
    "${outdir}/seqz/${sid}.small.seqz.partitions.sha256" \
    "${outdir}/seqz/${sid}.small.seqz.partitions.tsv"
  rm -f "${outdir}/seqz/${sid}.parallel"*.seqz.gz "${outdir}/seqz/${sid}.parallel"*.seqz.gz.tbi "${outdir}/seqz/${sid}.parallel"*.seqz.gz.csi
  rm -f "${outdir}/results/${sid}_"*
}

wipe_stale_pileup_parts() {
  local tmp="$1"
  local sid="$2"
  local pileup_dir="${tmp}/pileup"

  assert_under_work_root "$pileup_dir" "stale pileup parts"
  find "$pileup_dir" -maxdepth 1 -type d \
    \( -name ".${sid}.normal.pileup.gz.parts.*" -o -name ".${sid}.tumor.pileup.gz.parts.*" \) \
    -prune -exec rm -rf {} +
}

wipe_pileup_cache() {
  local tmp="$1"
  local sid="$2"
  local pileup_dir="${tmp}/pileup"

  assert_under_work_root "$pileup_dir" "pileup cache"
  echo "[INFO] Wiping cached pileups in: $pileup_dir"
  rm -f \
    "${pileup_dir}/${sid}.normal.pileup.gz" \
    "${pileup_dir}/${sid}.normal.pileup.gz.tbi" \
    "${pileup_dir}/${sid}.normal.pileup.gz.csi" \
    "${pileup_dir}/${sid}.normal.pileup.gz.tmp" \
    "${pileup_dir}/${sid}.normal.pileup.gz.tmp.tbi" \
    "${pileup_dir}/${sid}.normal.pileup.gz.tmp.csi" \
    "${pileup_dir}/${sid}.tumor.pileup.gz" \
    "${pileup_dir}/${sid}.tumor.pileup.gz.tbi" \
    "${pileup_dir}/${sid}.tumor.pileup.gz.csi" \
    "${pileup_dir}/${sid}.tumor.pileup.gz.tmp" \
    "${pileup_dir}/${sid}.tumor.pileup.gz.tmp.tbi" \
    "${pileup_dir}/${sid}.tumor.pileup.gz.tmp.csi"
  wipe_stale_pileup_parts "$tmp" "$sid"
}

check_cmd samtools
check_cmd bgzip
check_cmd tabix
check_cmd Rscript
check_cmd diff
check_cmd curl
check_cmd cmake
check_cmd sha256sum
check_cmd stat
check_file "${script_dir}/scripts/hash_source_tree.sh"
check_file "${script_dir}/scripts/sequenza_core_build_hash.sh"
check_file "${script_dir}/scripts/build_sequenza_core.sh"
check_file "${script_dir}/scripts/prepare_packaged_cytobands.sh"
check_file "${script_dir}/scripts/verify_sha256_manifest.sh"

old_script="${script_dir}/run_sequenza_cnv.sh"
new_script="${script_dir}/run_sequenza_redesign.sh"
check_file "$old_script"
check_file "$new_script"
check_file "$compose_redesign_script"
check_file "${old_sequenza_src}/DESCRIPTION"
check_file "${new_sequenza_src}/DESCRIPTION"
check_file "$tumor_bam"
check_file "$normal_bam"
check_file "$reference"
if [[ ! -d "$old_copynumber_src" ]]; then
  echo "Error: old copynumber source dir not found: $old_copynumber_src" >&2
  exit 1
fi

if ! grep -q '^Version:[[:space:]]*3\.0\.0' "${old_sequenza_src}/DESCRIPTION"; then
  echo "Error: ${old_sequenza_src}/DESCRIPTION is not version 3.0.0" >&2
  exit 1
fi

if ! new_sequenza_core_src="$(detect_sequenza_core_src)"; then
  echo "Error: could not detect sequenza_core source dir." >&2
  exit 1
fi

new_sequenza_utils_src_abs="$(cd "$new_sequenza_utils_src" && pwd)"
new_sequenza_core_build_dir="$(dirname "$new_sequenza_utils_src_abs")/ephemeral_build_testdata/sequenza_utils_redesign_core_build"
new_sequenza_core_static_lib="${new_sequenza_core_build_dir}/libsequenza_core.a"
new_sequenza_bundle_workdir="${work_root}/sequenza_redesign_cran_bundle_for_equal"
new_sequenza_bundle_src="${new_sequenza_bundle_workdir}/$(basename "$new_sequenza_src")"
new_sequenza_bundle_marker="${new_sequenza_bundle_workdir}/.compose_complete"
new_sequenza_test_src="$new_sequenza_bundle_src"

mkdir -p "$old_r_lib" "$new_r_lib" "$tmpdir" "$old_outdir" "$new_outdir"
wipe_stale_pileup_parts "$tmpdir" "$sample_id"

if [[ "$wipe_caches" -eq 1 || "$force" -eq 1 ]]; then
  wipe_run_cache "$old_outdir" "$sample_id"
  wipe_run_cache "$new_outdir" "$sample_id"
fi

if [[ "$wipe_pileups" -eq 1 || "$force" -eq 1 ]]; then
  wipe_pileup_cache "$tmpdir" "$sample_id"
fi

old_seq_version="$(grep -E '^Version:' "${old_sequenza_src}/DESCRIPTION" | awk '{print $2}')"

compose_redesign_test_source_if_needed() {
  local need_compose=0
  local package_hash core_hash script_hash cytoband_helper_hash expected_compose_hash

  package_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$new_sequenza_src")"
  core_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$new_sequenza_core_src")"
  script_hash="$(sha256sum "$compose_redesign_script" | awk '{print $1}')"
  cytoband_helper_hash="$(sha256sum "${script_dir}/scripts/prepare_packaged_cytobands.sh" | awk '{print $1}')"
  expected_compose_hash="$(printf 'package=%s\ncore=%s\ncompose=%s\ncytoband_helper=%s\n' \
    "$package_hash" "$core_hash" "$script_hash" "$cytoband_helper_hash" | sha256sum | awk '{print $1}')"

  if [[ "$force" -eq 1 ]]; then
    need_compose=1
  elif [[ ! -d "$new_sequenza_bundle_src" || ! -f "$new_sequenza_bundle_marker" ]]; then
    need_compose=1
  elif [[ "$(cat "$new_sequenza_bundle_marker")" != "$expected_compose_hash" ]]; then
    need_compose=1
  fi

  if [[ "$need_compose" -eq 1 ]]; then
    echo "[INFO] Composing staged redesign package for equality testing"
    "$compose_redesign_script" \
      --package-src "$new_sequenza_src" \
      --core-src "$new_sequenza_core_src" \
      --workdir "$new_sequenza_bundle_workdir" \
      --memory-max "$memory_max" \
      --memory-swap-max "$memory_swap_max" \
      --no-check \
      --force
    printf '%s\n' "$expected_compose_hash" > "${new_sequenza_bundle_marker}.tmp"
    mv -f "${new_sequenza_bundle_marker}.tmp" "$new_sequenza_bundle_marker"
  else
    echo "[INFO] Reusing staged redesign package: $new_sequenza_bundle_src"
  fi

  check_file "${new_sequenza_bundle_src}/DESCRIPTION"
}

is_bundled_sequenza_source() {
  local src_dir="$1"
  [[ -f "${src_dir}/src/Makevars" && -d "${src_dir}/src/sequenza_core/include/sequenza_core" ]]
}

compose_redesign_test_source_if_needed
new_seq_version="$(grep -E '^Version:' "${new_sequenza_test_src}/DESCRIPTION" | awk '{print $2}')"

ensure_r_deps_for_lib() {
  local lib_dir="$1"
  local lib_label="$2"
  local src_dir="$3"
  local cache_lib="${4:-}"
  local local_copynumber_src="${5:-}"
  local pinned_iotools_version="${6:-0.3-2}"
  local desc_file="${src_dir}/DESCRIPTION"

  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript --vanilla - "$lib_dir" "$desc_file" "$lib_label" "$cache_lib" "$local_copynumber_src" "$pinned_iotools_version" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]
desc_file <- args[[2]]
lib_label <- args[[3]]
cache_lib <- ifelse(length(args) >= 4, args[[4]], "")
copynumber_src <- ifelse(length(args) >= 5, args[[5]], "")
pinned_iotools_version <- ifelse(length(args) >= 6, args[[6]], "0.3-2")
options(Ncpus = 1L)

dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
unlink(Sys.glob(file.path(lib_dir, "00LOCK*")), recursive = TRUE, force = TRUE)
desc <- read.dcf(desc_file)
fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(desc))
raw <- trimws(unlist(strsplit(paste(desc[1, fields], collapse = ","), ",")))
raw <- raw[nzchar(raw)]
pkgs <- unique(gsub("\\s*\\(.*\\)$", "", raw))
pkgs <- setdiff(pkgs, "R")

is_available_anywhere <- function(p) {
  suppressWarnings(requireNamespace(p, quietly = TRUE))
}

normalize_version <- function(v) gsub("-", ".", v, fixed = TRUE)

iotools_version_in_lib <- function() {
  ip <- tryCatch(installed.packages(lib.loc = lib_dir), error = function(e) NULL)
  if (is.null(ip) || !("iotools" %in% rownames(ip))) {
    return("")
  }
  as.character(ip["iotools", "Version"])
}

iotools_is_pinned_ok <- function() {
  cur <- iotools_version_in_lib()
  if (!nzchar(cur)) {
    return(FALSE)
  }
  identical(normalize_version(cur), normalize_version(pinned_iotools_version))
}

install_iotools_pinned <- function() {
  target <- pinned_iotools_version
  target_norm <- normalize_version(target)
  if (iotools_is_pinned_ok()) {
    return(TRUE)
  }
  cat("[INFO] Pinning old dependency iotools to", target, "(required by sequenza 3.0.0)\n")
  urls <- c(
    sprintf("https://cran.r-project.org/src/contrib/Archive/iotools/iotools_%s.tar.gz", target),
    sprintf("https://cloud.r-project.org/src/contrib/Archive/iotools/iotools_%s.tar.gz", target)
  )
  for (u in urls) {
    ok <- TRUE
    tryCatch(
      install.packages(u, repos = NULL, type = "source", lib = lib_dir),
      error = function(e) ok <<- FALSE
    )
    if (ok && iotools_is_pinned_ok()) {
      cat("[INFO] Installed pinned iotools version", target_norm, "for old lib.\n")
      return(TRUE)
    }
  }
  FALSE
}

missing <- pkgs[!vapply(pkgs, is_available_anywhere, logical(1))]
if (identical(lib_label, "old") && !iotools_is_pinned_ok()) {
  missing <- unique(c(missing, "iotools"))
}
if (length(missing) == 0) {
  cat("[INFO] R deps already cached in", lib_label, "lib:", lib_dir, "\n")
  quit(status = 0)
}

cat("[INFO] Installing missing R deps in", lib_label, "lib:", paste(missing, collapse = ", "), "\n")
repos <- getOption("repos")
repos_cran <- if (!is.null(repos) && ("CRAN" %in% names(repos))) unname(repos["CRAN"]) else ""
if (is.null(repos) || !("CRAN" %in% names(repos)) || identical(repos_cran, "@CRAN@") || !nzchar(repos_cran)) {
  repos["CRAN"] <- "https://cloud.r-project.org"
}
options(repos = repos)

install_pkg <- function(pkg) {
  is_installed <- function(p) is_available_anywhere(p)
  hard_dep_types <- c("Depends", "Imports", "LinkingTo")
  parse_desc_deps <- function(desc_obj, exclude = character()) {
    dep_fields <- c("Depends", "Imports", "LinkingTo")
    fields <- intersect(dep_fields, colnames(desc_obj))
    if (length(fields) == 0) {
      return(character(0))
    }
    dep_raw <- trimws(unlist(strsplit(paste(desc_obj[1, fields], collapse = ","), ",")))
    dep_raw <- dep_raw[nzchar(dep_raw)]
    dep_pkgs <- unique(gsub("\\s*\\(.*\\)$", "", dep_raw))
    setdiff(dep_pkgs, c("R", exclude))
  }

  ensure_pkg_deps_from_desc <- function(desc_obj, pkg_name) {
    dep_pkgs <- parse_desc_deps(desc_obj, exclude = pkg_name)
    if (length(dep_pkgs) == 0) {
      return(TRUE)
    }
    cat("[INFO] Resolving dependencies for", pkg_name, ":", paste(dep_pkgs, collapse = ", "), "\n")
    for (dp in dep_pkgs) {
      if (!is_installed(dp)) {
        if (!install_pkg(dp)) {
          cat("[WARN] Failed dependency", dp, "required by", pkg_name, "\n")
          return(FALSE)
        }
      }
    }
    TRUE
  }

  install_from_local_source <- function(pkg_name, src_dir) {
    install_copynumber_offline_fallback <- function(src_dir_local) {
      # Offline fallback: strip Bioconductor hard deps/imports from local copynumber.
      if (pkg_name != "copynumber") {
        return(FALSE)
      }
      if (!dir.exists(src_dir_local)) {
        return(FALSE)
      }
      patched_src <- tempfile(pattern = "copynumber_offline_")
      dir.create(patched_src, recursive = TRUE, showWarnings = FALSE)
      ok_copy <- TRUE
      tryCatch(
        file.copy(src_dir_local, patched_src, recursive = TRUE),
        error = function(e) ok_copy <<- FALSE
      )
      if (!ok_copy) {
        return(FALSE)
      }
      pkg_dir <- file.path(patched_src, basename(src_dir_local))
      desc_path2 <- file.path(pkg_dir, "DESCRIPTION")
      ns_path2 <- file.path(pkg_dir, "NAMESPACE")
      if (!file.exists(desc_path2) || !file.exists(ns_path2)) {
        return(FALSE)
      }

      # Rewrite DESCRIPTION to remove Bioconductor package requirements.
      desc2 <- tryCatch(read.dcf(desc_path2), error = function(e) NULL)
      if (is.null(desc2)) {
        return(FALSE)
      }
      desc2[1, "Depends"] <- "R (>= 2.10)"
      if ("Imports" %in% colnames(desc2)) {
        desc2 <- desc2[, setdiff(colnames(desc2), "Imports"), drop = FALSE]
      }
      ok_desc_write <- TRUE
      tryCatch(
        write.dcf(desc2, file = desc_path2),
        error = function(e) ok_desc_write <<- FALSE
      )
      if (!ok_desc_write) {
        return(FALSE)
      }

      ns_lines <- tryCatch(readLines(ns_path2, warn = FALSE), error = function(e) character())
      if (length(ns_lines) == 0) {
        return(FALSE)
      }
      ns_lines <- ns_lines[!grepl("^import\\(S4Vectors\\)$", ns_lines)]
      ns_lines <- ns_lines[!grepl("^importFrom\\(IRanges, IRanges\\)$", ns_lines)]
      ns_lines <- ns_lines[!grepl("^importFrom\\(GenomicRanges, GRanges\\)$", ns_lines)]
      ns_lines <- ns_lines[!grepl("^importFrom\\(GenomicRanges, \"mcols<-\"\\)$", ns_lines)]
      ok_ns_write <- TRUE
      tryCatch(
        writeLines(ns_lines, con = ns_path2),
        error = function(e) ok_ns_write <<- FALSE
      )
      if (!ok_ns_write) {
        return(FALSE)
      }

      ok_install <- TRUE
      tryCatch(
        install.packages(pkg_dir, repos = NULL, type = "source", lib = lib_dir),
        error = function(e) ok_install <<- FALSE
      )
      ok_install && is_installed("copynumber")
    }

    if (!nzchar(src_dir) || !dir.exists(src_dir)) {
      return(FALSE)
    }
    if (identical(lib_label, "old") && pkg_name == "copynumber") {
      cat("[INFO] Installing old baseline copynumber via offline fallback from", src_dir, "\n")
      if (install_copynumber_offline_fallback(src_dir)) {
        cat("[INFO] Installed copynumber via offline fallback.\n")
        return(TRUE)
      }
      return(FALSE)
    }
    desc_path <- file.path(src_dir, "DESCRIPTION")
    if (!file.exists(desc_path)) {
      return(FALSE)
    }
    cat("[INFO] Trying local source for", pkg_name, "from", src_dir, "\n")
    dep_desc <- tryCatch(read.dcf(desc_path), error = function(e) NULL)
    if (!is.null(dep_desc)) {
      if (!ensure_pkg_deps_from_desc(dep_desc, pkg_name)) {
        cat("[WARN] Could not install local source dependencies for", pkg_name, "\n")
        if (pkg_name == "copynumber") {
          cat("[INFO] Trying offline fallback install for copynumber (no Bioconductor deps).\n")
          if (install_copynumber_offline_fallback(src_dir)) {
            cat("[INFO] Installed copynumber via offline fallback.\n")
            return(TRUE)
          }
        }
        return(FALSE)
      }
    }
    ok <- TRUE
    tryCatch(
      install.packages(src_dir, repos = NULL, type = "source", lib = lib_dir),
      error = function(e) {
        cat("[WARN] Local source install failed for", pkg_name, ":", conditionMessage(e), "\n")
        ok <<- FALSE
      }
    )
    if (!ok && pkg_name == "copynumber") {
      cat("[INFO] Trying offline fallback install for copynumber (no Bioconductor deps).\n")
      if (install_copynumber_offline_fallback(src_dir)) {
        cat("[INFO] Installed copynumber via offline fallback.\n")
        return(TRUE)
      }
    }
    if (ok && is_installed(pkg_name)) {
      cat("[INFO] Installed", pkg_name, "from local source.\n")
    }
    ok && is_installed(pkg_name)
  }

  copy_from_cache <- function(p) {
    if (!nzchar(cache_lib) || !dir.exists(cache_lib)) {
      return(FALSE)
    }
    src <- file.path(cache_lib, p)
    dst <- file.path(lib_dir, p)
    if (!dir.exists(src)) {
      return(FALSE)
    }
    if (identical(lib_label, "old") && p == "iotools") {
      src_desc <- file.path(src, "DESCRIPTION")
      src_ver <- tryCatch(
        if (file.exists(src_desc)) as.character(read.dcf(src_desc)[1, "Version"]) else "",
        error = function(e) ""
      )
      if (!identical(src_ver, normalize_version(pinned_iotools_version))) {
        return(FALSE)
      }
    }
    if (dir.exists(dst)) {
      return(TRUE)
    }
    ok <- TRUE
    tryCatch(
      file.copy(src, lib_dir, recursive = TRUE),
      error = function(e) ok <<- FALSE
    )
    ok && dir.exists(dst)
  }

  ensure_deps_for_installed_pkg_dir <- function(p) {
    pkg_desc <- file.path(lib_dir, p, "DESCRIPTION")
    if (!file.exists(pkg_desc)) {
      return(TRUE)
    }
    desc_obj <- tryCatch(read.dcf(pkg_desc), error = function(e) NULL)
    if (is.null(desc_obj)) {
      return(TRUE)
    }
    ensure_pkg_deps_from_desc(desc_obj, p)
  }

  if (identical(lib_label, "old") && pkg == "iotools") {
    if (iotools_is_pinned_ok()) {
      return(TRUE)
    }
    return(install_iotools_pinned())
  }

  if (is_installed(pkg)) {
    return(TRUE)
  }
  if (pkg == "copynumber" && install_from_local_source(pkg, copynumber_src)) {
    return(TRUE)
  }
  if (copy_from_cache(pkg)) {
    if (!ensure_deps_for_installed_pkg_dir(pkg)) {
      return(FALSE)
    }
    if (is_installed(pkg)) {
      return(TRUE)
    }
  }

  ensure_biocmanager <- function() {
    if (is_installed("BiocManager")) {
      return(TRUE)
    }
    ok <- TRUE
    tryCatch(
      install.packages("BiocManager", lib = lib_dir, dependencies = hard_dep_types),
      error = function(e) ok <<- FALSE
    )
    ok && is_installed("BiocManager")
  }

  install_from_bioc <- function(p) {
    parse_pkg_version <- function(lines, pkg_name) {
      idx <- which(lines == paste0("Package: ", pkg_name))
      if (length(idx) == 0) {
        return(NULL)
      }
      i <- idx[1] + 1
      while (i <= length(lines) && nzchar(lines[i])) {
        if (startsWith(lines[i], "Version: ")) {
          return(sub("^Version:\\s*", "", lines[i]))
        }
        i <- i + 1
      }
      NULL
    }

    install_from_bioc_manual <- function(pkg_name) {
      # Try current and older Bioconductor release indices and install from tarball.
      releases <- if (identical(lib_label, "old")) {
        "3.9"
      } else {
        c(
          "release", "3.22", "3.21", "3.20", "3.19", "3.18", "3.17",
          "3.16", "3.15", "3.14", "3.13", "3.12", "3.11", "3.10", "3.9", "3.8"
        )
      }
      for (rel in releases) {
        packages_url <- sprintf(
          "https://bioconductor.org/packages/%s/bioc/src/contrib/PACKAGES",
          rel
        )
        packages_file <- tempfile(fileext = ".PACKAGES")
        st <- tryCatch(
          system2(
            "curl",
            c(
              "-fsSL", "--retry", "3", "--retry-delay", "2",
              "--max-time", "30", packages_url, "-o", packages_file
            ),
            stdout = FALSE, stderr = FALSE
          ),
          error = function(e) 1L
        )
        if (!identical(st, 0L) || !file.exists(packages_file)) {
          next
        }
        lines <- tryCatch(readLines(packages_file, warn = FALSE), error = function(e) character())
        version <- parse_pkg_version(lines, pkg_name)
        if (is.null(version) || !nzchar(version)) {
          next
        }

        tar_url <- sprintf(
          "https://bioconductor.org/packages/%s/bioc/src/contrib/%s_%s.tar.gz",
          rel, pkg_name, version
        )
        tar_file <- tempfile(fileext = ".tar.gz")
        st2 <- tryCatch(
          system2(
            "curl",
            c(
              "-fsSL", "--retry", "3", "--retry-delay", "2",
              "--max-time", "60", tar_url, "-o", tar_file
            ),
            stdout = FALSE, stderr = FALSE
          ),
          error = function(e) 1L
        )
        if (!identical(st2, 0L) || !file.exists(tar_file) || file.size(tar_file) == 0) {
          next
        }

        # Install dependencies declared in the downloaded tarball first.
        deps_ok <- TRUE
        dep_desc <- NULL
        dep_dir <- tempfile(pattern = "dep_desc_")
        dir.create(dep_dir, recursive = TRUE, showWarnings = FALSE)
        tryCatch(
          {
            untar(tar_file, exdir = dep_dir)
            desc_candidates <- list.files(
              dep_dir, pattern = "^DESCRIPTION$", recursive = TRUE, full.names = TRUE
            )
            desc_candidates <- unique(c(desc_candidates, file.path(dep_dir, "DESCRIPTION")))
            desc_candidates <- desc_candidates[file.exists(desc_candidates)]
            if (length(desc_candidates) > 0) {
              dep_desc <- read.dcf(desc_candidates[1])
            }
          },
          error = function(e) dep_desc <<- NULL
        )
        if (!is.null(dep_desc)) {
          dep_pkgs <- parse_desc_deps(dep_desc, exclude = pkg_name)
          for (dp in dep_pkgs) {
            if (!is_installed(dp)) {
              if (!install_pkg(dp)) {
                deps_ok <- FALSE
                break
              }
            }
          }
        }
        if (!deps_ok) {
          next
        }

        ok <- TRUE
        tryCatch(
          install.packages(tar_file, repos = NULL, type = "source", lib = lib_dir),
          error = function(e) ok <<- FALSE
        )
        if (ok && is_installed(pkg_name)) {
          return(TRUE)
        }
      }
      FALSE
    }

    if (identical(lib_label, "old")) {
      return(install_from_bioc_manual(p))
    }
    if (!ensure_biocmanager()) {
      return(install_from_bioc_manual(p))
    }
    ok <- TRUE
    tryCatch(
      BiocManager::install(p, ask = FALSE, update = FALSE, lib = lib_dir, quiet = TRUE),
      error = function(e) ok <<- FALSE
    )
    if (ok && is_installed(p)) {
      return(TRUE)
    }
    install_from_bioc_manual(p)
  }

  if (pkg == "seqminer") {
    ok <- TRUE
    tryCatch(
      install.packages("seqminer", lib = lib_dir, dependencies = hard_dep_types),
      error = function(e) ok <<- FALSE
    )
    if (!is_installed("seqminer")) {
      ok <- TRUE
      tryCatch(
        install.packages(
          "https://cran.r-project.org/src/contrib/Archive/seqminer/seqminer_8.0.tar.gz",
          repos = NULL,
          type = "source",
          lib = lib_dir
        ),
        error = function(e) ok <<- FALSE
      )
    }
    if (is_installed("seqminer")) {
      return(TRUE)
    }
    return(install_from_bioc("seqminer"))
  }

  # Known Bioconductor dependency in sequenza 3.x.
  if (pkg == "copynumber") {
    return(install_from_bioc(pkg))
  }

  ok <- TRUE
  tryCatch(
    install.packages(pkg, lib = lib_dir, dependencies = hard_dep_types),
    error = function(e) ok <<- FALSE
  )
  if (ok && is_installed(pkg)) {
    return(TRUE)
  }

  # Fallback for packages unavailable on CRAN for current R version.
  install_from_bioc(pkg)
}

failed <- character(0)
for (pkg in missing) {
  if (!install_pkg(pkg)) {
    failed <- c(failed, pkg)
  }
}

if (length(failed) > 0) {
  cat("[ERROR] Failed to install R deps:", paste(failed, collapse = ", "), "\n")
  quit(status = 1)
}

cat("[INFO] R dependency install complete for", lib_label, "lib.\n")
RS
}

ensure_sequenza_in_lib() {
  local lib_dir="$1"
  local lib_label="$2"
  local src_dir="$3"
  local expected_version="$4"
  local local_copynumber_src="$5"
  local src_abs
  local marker
  local hash_marker
  local core_marker
  local source_hash
  local install_hash
  local core_source_hash
  local need_install=0
  local uses_bundled_core=0

  src_abs="$(cd "$src_dir" && pwd)"
  marker="${lib_dir}/.sequenza_source_path"
  hash_marker="${lib_dir}/.sequenza_source_hash"
  core_marker="${lib_dir}/.sequenza_core_static_lib"

  if [[ "$lib_label" == "redesign" ]] && is_bundled_sequenza_source "$src_dir"; then
    uses_bundled_core=1
  fi

  ensure_r_deps_for_lib "$lib_dir" "$lib_label" "$src_dir" "$cache_r_lib" "$local_copynumber_src" "$old_iotools_pin"

  if [[ "$lib_label" == "redesign" && "$uses_bundled_core" -eq 0 ]]; then
    echo "[INFO] Building redesign sequenza_core static library"
    "${script_dir}/scripts/build_sequenza_core.sh" "$new_sequenza_utils_src"
    check_file "$new_sequenza_core_static_lib"
  fi

  source_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$src_abs")"
  install_hash="$source_hash"
  if [[ "$lib_label" == "redesign" && "$uses_bundled_core" -eq 0 ]]; then
    core_source_hash="$("${script_dir}/scripts/sequenza_core_build_hash.sh" "$new_sequenza_utils_src_abs")"
    install_hash="$(printf 'package=%s\ncore=%s\n' "$source_hash" "$core_source_hash" | sha256sum | awk '{print $1}')"
  fi

  if ! R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
      Rscript -e "ok <- requireNamespace('sequenza', quietly=TRUE) && as.character(utils::packageVersion('sequenza')) == '${expected_version}'; quit(status=ifelse(ok, 0, 1))"; then
    need_install=1
  elif [[ ! -f "$marker" ]] || [[ "$(cat "$marker")" != "$src_abs" ]]; then
    need_install=1
  elif [[ ! -f "$hash_marker" ]] || [[ "$(cat "$hash_marker")" != "$install_hash" ]]; then
    need_install=1
  elif [[ "$lib_label" == "redesign" && "$uses_bundled_core" -eq 0 ]] && {
    [[ ! -f "$core_marker" ]] ||
    [[ "$(cat "$core_marker")" != "$new_sequenza_core_static_lib" ]] ||
    [[ "$new_sequenza_core_static_lib" -nt "$marker" ]];
  }; then
    need_install=1
  fi

  if [[ "$need_install" -eq 1 ]]; then
    echo "[INFO] Installing sequenza ${expected_version} into ${lib_label} lib: $lib_dir"
    if [[ "$lib_label" == "redesign" && "$uses_bundled_core" -eq 0 ]]; then
      SEQUENZA_CORE_ROOT="$new_sequenza_utils_src_abs" \
      SEQUENZA_CORE_BUILD_DIR="$new_sequenza_core_build_dir" \
      R_LIBS="$lib_dir" R_LIBS_SITE="" R CMD INSTALL --library="$lib_dir" "$src_dir"
      printf '%s\n' "$new_sequenza_core_static_lib" > "$core_marker"
    else
      R_LIBS="$lib_dir" R_LIBS_SITE="" R CMD INSTALL --library="$lib_dir" "$src_dir"
      if [[ "$lib_label" == "redesign" ]]; then
        rm -f "$core_marker"
      fi
    fi
    printf '%s\n' "$src_abs" > "${marker}.tmp"
    mv -f "${marker}.tmp" "$marker"
    printf '%s\n' "$install_hash" > "${hash_marker}.tmp"
    mv -f "${hash_marker}.tmp" "$hash_marker"
  fi

  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript -e "cat('[INFO] sequenza version in', '${lib_label}', 'lib:', as.character(utils::packageVersion('sequenza')), '\n')"
}

build_pair_pileups() {
  local normal_bam_in="$1"
  local normal_out="$2"
  local tumor_bam_in="$3"
  local tumor_out="$4"
  local normal_needed=1
  local tumor_needed=1
  local jobs_needed=0
  local parallel_jobs=1
  local threads_per_job=1
  local -a force_args=()
  local -a disk_args=(--min-free-gb "$min_free_gb")
  local -a chromosome_args=()
  local chr

  if [[ "$force" -eq 1 ]]; then
    force_args=(--force)
  fi
  for chr in "${pileup_chromosomes[@]}"; do
    chromosome_args+=(--chromosome "$chr")
  done

  if [[ "$force" -eq 0 && -s "$normal_out" ]] && has_index "$normal_out"; then
    normal_needed=0
  fi
  if [[ "$force" -eq 0 && -s "$tumor_out" ]] && has_index "$tumor_out"; then
    tumor_needed=0
  fi

  jobs_needed=$((normal_needed + tumor_needed))
  if [[ "$jobs_needed" -eq 0 ]]; then
    echo "[INFO] Reusing cached pileups: $normal_out and $tumor_out"
    return
  fi

  require_free_space_gb "$(dirname "$normal_out")" "$min_free_gb" "redesign pileup generation"

  parallel_jobs="$jobs_needed"
  if [[ "$parallel_jobs" -gt 2 ]]; then
    parallel_jobs=2
  fi
  if [[ "$threads" -lt "$parallel_jobs" ]]; then
    parallel_jobs="$threads"
  fi
  if [[ "$parallel_jobs" -lt 1 ]]; then
    parallel_jobs=1
  fi

  threads_per_job=$((threads / parallel_jobs))
  if [[ "$threads_per_job" -lt 1 ]]; then
    threads_per_job=1
  fi

  if [[ "$parallel_jobs" -ge 2 && "$normal_needed" -eq 1 && "$tumor_needed" -eq 1 ]]; then
    local fail=0
    echo "[INFO] Building pileups concurrently (parallel_jobs=${parallel_jobs}, threads_per_job=${threads_per_job}, chromosomes=${#pileup_chromosomes[@]})"
    bash "${script_dir}/compute_pileup.sh" \
      --bam "$normal_bam_in" \
      --reference "$reference" \
      --output "$normal_out" \
      --threads "$threads_per_job" \
      "${disk_args[@]}" \
      "${chromosome_args[@]}" \
      "${force_args[@]}" &
    local pid_normal=$!
    bash "${script_dir}/compute_pileup.sh" \
      --bam "$tumor_bam_in" \
      --reference "$reference" \
      --output "$tumor_out" \
      --threads "$threads_per_job" \
      "${disk_args[@]}" \
      "${chromosome_args[@]}" \
      "${force_args[@]}" &
    local pid_tumor=$!

    wait "$pid_normal" || fail=1
    wait "$pid_tumor" || fail=1
    if [[ "$fail" -ne 0 ]]; then
      echo "Error: one or more pileup builds failed" >&2
      exit 1
    fi
  else
    echo "[INFO] Building pileups serially (parallel_jobs=${parallel_jobs}, threads_per_job=${threads_per_job}, chromosomes=${#pileup_chromosomes[@]})"
    if [[ "$normal_needed" -eq 1 ]]; then
      bash "${script_dir}/compute_pileup.sh" \
        --bam "$normal_bam_in" \
        --reference "$reference" \
        --output "$normal_out" \
        --threads "$threads_per_job" \
        "${disk_args[@]}" \
        "${chromosome_args[@]}" \
        "${force_args[@]}"
    else
      echo "[INFO] Reusing cached pileup: $normal_out"
    fi
    if [[ "$tumor_needed" -eq 1 ]]; then
      bash "${script_dir}/compute_pileup.sh" \
        --bam "$tumor_bam_in" \
        --reference "$reference" \
        --output "$tumor_out" \
        --threads "$threads_per_job" \
        "${disk_args[@]}" \
        "${chromosome_args[@]}" \
        "${force_args[@]}"
    else
      echo "[INFO] Reusing cached pileup: $tumor_out"
    fi
  fi
}

report_r_lib_fingerprint() {
  local lib_dir="$1"
  local label="$2"
  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript --vanilla - "$lib_dir" "$label" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]
label <- args[[2]]
pkgs <- c("sequenza", "iotools", "readr", "seqminer", "copynumber", "pbapply", "squash")
ip <- tryCatch(installed.packages(lib.loc = lib_dir), error = function(e) NULL)
cat("[INFO] R dependency fingerprint (", label, "):", sep = "")
if (is.null(ip)) {
  cat(" <unavailable>\n")
  quit(status = 0)
}
cat("\n")
for (p in pkgs) {
  v <- if (p %in% rownames(ip)) as.character(ip[p, "Version"]) else "<missing>"
  cat("  - ", p, ": ", v, "\n", sep = "")
}
RS
}

list_seqz_canonical_chroms() {
  local seqz_file="$1"
  if [[ "$seqz_file" == *.gz ]]; then
    gzip -dc "$seqz_file" \
      | awk 'NR>1 {print $1}' \
      | awk '/^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/' \
      | sort -u
  else
    awk 'NR>1 {print $1}' "$seqz_file" \
      | awk '/^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/' \
      | sort -u
  fi
}

count_seqz_canonical_chroms() {
  local seqz_file="$1"
  list_seqz_canonical_chroms "$seqz_file" | wc -l | awk '{print $1}'
}

assert_seqz_scope_ok() {
  local seqz_file="$1"
  local label="$2"
  local min_canonical="${3:-22}"
  local count
  local present

  check_file "$seqz_file"
  count="$(count_seqz_canonical_chroms "$seqz_file")"
  present="$(list_seqz_canonical_chroms "$seqz_file" | tr '\n' ' ' | sed 's/[[:space:]]*$//')"
  echo "[INFO] ${label} canonical chromosome count: ${count} (${present})"

  if [[ "$count" -lt "$min_canonical" ]]; then
    echo "Error: suspiciously narrow seqz scope in ${label}: ${count} canonical chromosomes" >&2
    echo "Error: this usually indicates stale or partial cache artifacts." >&2
    echo "Error: rerun with cache wipe:" >&2
    echo "  bash test_redesign_equal.sh --sex '$sex' --wipe-caches" >&2
    exit 1
  fi
}

canonical_seqz_partition_chromosomes() {
  for chr in {1..22} X Y; do
    printf 'chr%s\n' "$chr"
  done
}

assert_seqz_partition_scope_ok() {
  local prefix="$1"
  local label="$2"
  local min_canonical="${3:-22}"
  local names_tmp
  local -a present=()
  local -a expected=()
  local normal_regions tumor_regions chr

  names_tmp="$(mktemp "${prefix}.partitions.tsv.names.XXXXXX")"
  if ! R_LIBS_USER="$new_r_lib" R_LIBS="$new_r_lib" R_LIBS_SITE="" \
    Rscript --vanilla - "$prefix" > "$names_tmp" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(sequenza))
manifest <- sequenza:::read.seqz.partition.manifest(
  args[[1]], strict = TRUE, validate_files = TRUE)
writeLines(manifest$chromosome[manifest$selected])
RS
  then
    rm -f "$names_tmp"
    echo "Error: invalid partition manifest for ${label}: ${prefix}.partitions.tsv" >&2
    echo "Error: rerun with cache wipe:" >&2
    echo "  bash test_redesign_equal.sh --sex '$sex' --wipe-caches" >&2
    exit 1
  fi
  mapfile -t present < "$names_tmp"
  rm -f "$names_tmp"

  normal_regions="$(tabix -l "$normal_pileup")"
  tumor_regions="$(tabix -l "$tumor_pileup")"
  for chr in $(canonical_seqz_partition_chromosomes); do
    if grep -Fxq "$chr" <<<"$normal_regions" &&
       grep -Fxq "$chr" <<<"$tumor_regions"; then
      expected+=("$chr")
    fi
  done

  echo "[INFO] ${label} partition chromosome count: ${#present[@]} (${present[*]})"
  if [[ "${present[*]}" != "${expected[*]}" ]]; then
    echo "Error: ${label} manifest selection differs from the canonical pileup-index intersection." >&2
    echo "Error: expected: ${expected[*]}" >&2
    echo "Error: actual:   ${present[*]}" >&2
    exit 1
  fi
  if [[ "${#present[@]}" -lt "$min_canonical" ]]; then
    echo "Error: suspiciously narrow partitioned seqz scope in ${label}: ${#present[@]} canonical chromosomes" >&2
    echo "Error: rerun with cache wipe:" >&2
    echo "  bash test_redesign_equal.sh --sex '$sex' --wipe-caches" >&2
    exit 1
  fi
}

list_gc_wig_canonical_chroms() {
  local gc_file="$1"
  gzip -dc "$gc_file" \
    | awk '/^variableStep /{for (i=1; i<=NF; i++) if ($i ~ /^chrom=/) {sub(/^chrom=/, "", $i); print $i; break}}' \
    | awk '/^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/' \
    | sort -u
}

count_gc_wig_canonical_chroms() {
  local gc_file="$1"
  list_gc_wig_canonical_chroms "$gc_file" | wc -l | awk '{print $1}'
}

assert_gc_wig_scope_ok() {
  local gc_file="$1"
  local label="$2"
  local min_canonical="${3:-22}"
  local count
  local present

  check_file "$gc_file"
  count="$(count_gc_wig_canonical_chroms "$gc_file")"
  present="$(list_gc_wig_canonical_chroms "$gc_file" | tr '\n' ' ' | sed 's/[[:space:]]*$//')"
  echo "[INFO] ${label} canonical chromosome count: ${count} (${present})"

  if [[ "$count" -lt "$min_canonical" ]]; then
    echo "Error: suspiciously narrow GC wig scope in ${label}: ${count} canonical chromosomes" >&2
    echo "Error: this usually indicates stale or partial cache artifacts." >&2
    echo "Error: rerun with cache wipe:" >&2
    echo "  bash test_redesign_equal.sh --sex '$sex' --wipe-caches" >&2
    exit 1
  fi
}

list_equality_pileup_chromosomes() {
  local gc_file="$1"
  local chr
  local present

  present="$(list_gc_wig_canonical_chroms "$gc_file")"
  for chr in $(canonical_seqz_partition_chromosomes); do
    if grep -Fxq "$chr" <<<"$present"; then
      printf '%s\n' "$chr"
    fi
  done
}

equality_result_names() {
  printf '%s\n' \
    "${sample_id}_segments.txt" \
    "${sample_id}_mutations.txt" \
    "${sample_id}_alternative_solutions.txt" \
    "${sample_id}_confints_CP.txt" \
    "${sample_id}_run_manifest.tsv"
}

equality_cache_key_file() {
  printf '%s/results/%s_equality-cache-key\n' "$1" "$sample_id"
}

equality_cache_hash_file() {
  printf '%s/results/%s_equality-results.sha256\n' "$1" "$sample_id"
}

equality_file_identity() {
  local file="$1"
  local absolute
  absolute="$(cd "$(dirname "$file")" && pwd -P)/$(basename "$file")"
  printf '%s|%s\n' "$absolute" "$(stat -Lc '%s|%y|%d|%i' "$file")"
}

equality_index_path() {
  local file="$1"
  if [[ -f "${file}.bai" ]]; then
    printf '%s.bai\n' "$file"
  elif [[ -f "${file}.tbi" ]]; then
    printf '%s.tbi\n' "$file"
  else
    printf '%s.csi\n' "$file"
  fi
}

r_library_cache_hash() {
  local lib_dir="$1"
  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript --vanilla -e '
      ip <- installed.packages(lib.loc = .libPaths(), noCache = TRUE)
      rows <- sort(paste(ip[, "Package"], ip[, "Version"], sep = "="))
      cat(R.version.string, rows, sep = "\n")
    ' | sha256sum | awk '{print $1}'
}

write_expected_equality_cache_key() {
  local destination="$1"
  local label="$2"
  local normal_pileup="${3:-}"
  local tumor_pileup="${4:-}"
  local source_hash runner_hash lib_hash

  if [[ "$label" == "baseline" ]]; then
    source_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$old_sequenza_src")"
    runner_hash="$(sha256sum "$old_script" | awk '{print $1}')"
    lib_hash="$(r_library_cache_hash "$old_r_lib")"
  else
    source_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$new_sequenza_test_src")"
    runner_hash="$(sha256sum "$new_script" | awk '{print $1}')"
    lib_hash="$(r_library_cache_hash "$new_r_lib")"
  fi

  {
    printf 'format=sequenza-equality-result-cache-v2\n'
    printf 'label=%s\n' "$label"
    printf 'sample_id=%s\nassembly=%s\nsex=%s\nbin_width=%s\n' \
      "$sample_id" "$assembly" "$sex" "$bin_width"
    printf 'tumor_bam=%s\n' "$(equality_file_identity "$tumor_bam")"
    printf 'tumor_bai=%s\n' "$(equality_file_identity "$(equality_index_path "$tumor_bam")")"
    printf 'normal_bam=%s\n' "$(equality_file_identity "$normal_bam")"
    printf 'normal_bai=%s\n' "$(equality_file_identity "$(equality_index_path "$normal_bam")")"
    printf 'reference=%s\n' "$(equality_file_identity "$reference")"
    printf 'reference_fai=%s\n' "$(equality_file_identity "${reference}.fai")"
    printf 'source_hash=%s\nrunner_hash=%s\nr_library_hash=%s\n' "$source_hash" "$runner_hash" "$lib_hash"
    if [[ "$label" == "baseline" ]]; then
      printf 'copynumber_source_hash=%s\n' "$("${script_dir}/scripts/hash_source_tree.sh" "$old_copynumber_src")"
    else
      printf 'normal_pileup=%s\n' "$(equality_file_identity "$normal_pileup")"
      printf 'normal_pileup_index=%s\n' "$(equality_file_identity "$(equality_index_path "$normal_pileup")")"
      printf 'tumor_pileup=%s\n' "$(equality_file_identity "$tumor_pileup")"
      printf 'tumor_pileup_index=%s\n' "$(equality_file_identity "$(equality_index_path "$tumor_pileup")")"
    fi
  } > "$destination"
}

have_any_equality_cache_artifact() {
  local outdir="$1"
  local name
  [[ -e "$(equality_cache_key_file "$outdir")" || -e "$(equality_cache_hash_file "$outdir")" ]] && return 0
  for name in $(equality_result_names); do
    [[ -e "${outdir}/results/${name}" ]] && return 0
  done
  return 1
}

equality_cache_is_reusable() {
  local outdir="$1"
  local label="$2"
  local normal_pileup="${3:-}"
  local tumor_pileup="${4:-}"
  local key_file hash_file expected_key hash_dir name
  local expected_key_hash actual_key_hash
  local -a expected_result_names=()
  key_file="$(equality_cache_key_file "$outdir")"
  hash_file="$(equality_cache_hash_file "$outdir")"
  [[ -f "$key_file" && -f "$hash_file" ]] || return 1
  for name in $(equality_result_names); do
    [[ -s "${outdir}/results/${name}" ]] || return 1
  done

  expected_key="$(mktemp "${key_file}.expected.XXXXXX")"
  write_expected_equality_cache_key "$expected_key" "$label" "$normal_pileup" "$tumor_pileup"
  expected_key_hash="$(sha256sum "$expected_key" | awk '{print $1}')"
  actual_key_hash="$(sha256sum "$key_file" | awk '{print $1}')"
  if [[ "$expected_key_hash" != "$actual_key_hash" ]]; then
    rm -f "$expected_key"
    echo "[ERROR] ${label} equality cache key does not match current inputs, code, or R environment." >&2
    echo "[ERROR]   path:            $key_file" >&2
    echo "[ERROR]   expected sha256: $expected_key_hash" >&2
    echo "[ERROR]   actual sha256:   $actual_key_hash" >&2
    return 1
  fi
  rm -f "$expected_key"

  [[ "$(wc -l < "$hash_file")" -eq 5 ]] || return 1
  hash_dir="$(dirname "$hash_file")"
  while IFS= read -r name; do
    expected_result_names+=("$name")
  done < <(equality_result_names)
  "${script_dir}/scripts/verify_sha256_manifest.sh" \
    "$hash_file" "$hash_dir" "${expected_result_names[@]}"
}

commit_equality_cache() {
  local outdir="$1"
  local label="$2"
  local normal_pileup="${3:-}"
  local tumor_pileup="${4:-}"
  local key_file hash_file key_tmp hash_tmp results_dir name
  key_file="$(equality_cache_key_file "$outdir")"
  hash_file="$(equality_cache_hash_file "$outdir")"
  results_dir="${outdir}/results"
  key_tmp="$(mktemp "${key_file}.tmp.XXXXXX")"
  hash_tmp="$(mktemp "${hash_file}.tmp.XXXXXX")"

  write_expected_equality_cache_key "$key_tmp" "$label" "$normal_pileup" "$tumor_pileup"
  (
    cd "$results_dir"
    for name in $(equality_result_names); do
      [[ -s "$name" ]] || {
        echo "Error: equality output missing or empty: ${results_dir}/${name}" >&2
        exit 1
      }
      sha256sum -- "$name"
    done
  ) > "$hash_tmp"
  mv -f "$hash_tmp" "$hash_file"
  # The key is the completion marker and is committed only after all hashes.
  mv -f "$key_tmp" "$key_file"
}

fail_invalid_equality_cache() {
  local label="$1"
  echo "[ERROR] Refusing to reuse or overwrite an incomplete, stale, or corrupted ${label} equality cache." >&2
  echo "[ERROR] Remove cached run outputs explicitly with:" >&2
  echo "  bash test_redesign_equal.sh --sex '$sex' --wipe-cache" >&2
  exit 1
}

run_baseline_if_needed() {
  if [[ "$force" -eq 0 ]] && equality_cache_is_reusable "$old_outdir" "baseline"; then
    echo "[INFO] Reusing validated cached baseline output: $old_outdir"
    return
  fi
  if [[ "$force" -eq 0 ]] && have_any_equality_cache_artifact "$old_outdir"; then
    fail_invalid_equality_cache "baseline"
  fi

  echo "[INFO] Running baseline pipeline (old script)"
  R_LIBS_USER="$old_r_lib" R_LIBS="$old_r_lib" R_LIBS_SITE="" \
    "$old_script" \
      --tumor-bam "$tumor_bam" \
      --normal-bam "$normal_bam" \
      --reference "$reference" \
      --assembly "$assembly" \
      --sex "$sex" \
      --sample-id "$sample_id" \
      --threads "$threads" \
      --bin-width "$bin_width" \
      --r-lib "$old_r_lib" \
      --outdir "$old_outdir" \
      "${memory_limit_child_args[@]}"
  commit_equality_cache "$old_outdir" "baseline"
}

run_redesign_if_needed() {
  local normal_pileup="$1"
  local tumor_pileup="$2"
  local reference_fasta="$3"
  if [[ "$force" -eq 0 ]] && equality_cache_is_reusable \
      "$new_outdir" "redesign" "$normal_pileup" "$tumor_pileup"; then
    echo "[INFO] Reusing validated cached redesign output: $new_outdir"
    return
  fi
  if [[ "$force" -eq 0 ]] && have_any_equality_cache_artifact "$new_outdir"; then
    fail_invalid_equality_cache "redesign"
  fi

  echo "[INFO] Running redesign pipeline (pileup-first script)"
  R_LIBS_USER="$new_r_lib" R_LIBS="$new_r_lib" R_LIBS_SITE="" \
    "$new_script" \
      --normal-pileup "$normal_pileup" \
      --tumor-pileup "$tumor_pileup" \
      --reference "$reference_fasta" \
      --assembly "$assembly" \
      --sex "$sex" \
      --ignore-nonchr-contigs \
      --sequenza-src "$new_sequenza_test_src" \
      --sequenza-utils-src "$new_sequenza_utils_src" \
      --sample-id "$sample_id" \
      --threads "$threads" \
      --bin-width "$bin_width" \
      --r-lib "$new_r_lib" \
      --outdir "$new_outdir" \
      "${memory_limit_child_args[@]}"
  commit_equality_cache "$new_outdir" "redesign" "$normal_pileup" "$tumor_pileup"
}

compare_file() {
  local left="$1"
  local right="$2"
  local label="$3"
  if command -v diff >/dev/null 2>&1 && diff -q "$left" "$right" >/dev/null; then
    echo "[OK] ${label} matches"
  else
    echo "[FAIL] ${label} differs" >&2
    diff -u "$left" "$right" | sed -n '1,200p' >&2 || true
    return 1
  fi
}

compare_alternative_solutions_file() {
  local left="$1"
  local right="$2"
  local label="$3"
  local abs_tol="$4"

  if command -v diff >/dev/null 2>&1 && diff -q "$left" "$right" >/dev/null; then
    echo "[OK] ${label} matches"
    return 0
  fi

  Rscript --vanilla - "$left" "$right" "$label" "$abs_tol" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
left <- args[[1]]
right <- args[[2]]
label <- args[[3]]
abs_tol <- as.numeric(args[[4]])

fail <- function(...) {
    cat("[FAIL] ", label, " differs: ", paste0(..., collapse = ""),
        "\n", sep = "", file = stderr())
    quit(status = 1)
}

read_alt <- function(path) {
    tryCatch(
        read.delim(path, check.names = FALSE, stringsAsFactors = FALSE),
        error = function(e) fail("could not read ", path, ": ",
            conditionMessage(e))
    )
}

numeric_equal <- function(a, b, tol) {
    both_na <- is.na(a) & is.na(b)
    both_na | (!is.na(a) & !is.na(b) & abs(a - b) <= tol)
}

old <- read_alt(left)
new <- read_alt(right)

if (!identical(names(old), names(new))) {
    fail("column names differ: old=", paste(names(old), collapse = ","),
        " new=", paste(names(new), collapse = ","))
}
if (!("SLPP" %in% names(old))) {
    fail("missing required SLPP column")
}
if (nrow(old) != nrow(new)) {
    fail("row count differs: old=", nrow(old), " new=", nrow(new))
}

key_cols <- setdiff(names(old), "SLPP")
if (length(key_cols) > 0 && nrow(old) > 0) {
    old <- old[do.call(order, old[key_cols]), , drop = FALSE]
    new <- new[do.call(order, new[key_cols]), , drop = FALSE]
}

for (col in key_cols) {
    old_col <- old[[col]]
    new_col <- new[[col]]
    if (is.numeric(old_col) || is.numeric(new_col)) {
        old_num <- suppressWarnings(as.numeric(old_col))
        new_num <- suppressWarnings(as.numeric(new_col))
        ok <- numeric_equal(old_num, new_num, 1e-12)
        if (any(!ok)) {
            idx <- which(!ok)[1]
            fail("key column ", col, " differs at row ", idx,
                ": old=", old_col[idx], " new=", new_col[idx])
        }
    } else if (!identical(old_col, new_col)) {
        bad <- old_col != new_col | xor(is.na(old_col), is.na(new_col))
        idx <- which(bad)[1]
        fail("key column ", col, " differs at row ", idx,
            ": old=", old_col[idx], " new=", new_col[idx])
    }
}

old_slpp <- suppressWarnings(as.numeric(old$SLPP))
new_slpp <- suppressWarnings(as.numeric(new$SLPP))
ok <- numeric_equal(old_slpp, new_slpp, abs_tol)
if (any(!ok)) {
    delta <- abs(old_slpp - new_slpp)
    idx <- which(!ok)[1]
    fail("SLPP differs beyond tolerance ", abs_tol,
        "; max_delta=", max(delta, na.rm = TRUE),
        "; first row=", idx,
        " old=", old$SLPP[idx], " new=", new$SLPP[idx])
}

max_delta <- if (length(old_slpp)) {
    max(abs(old_slpp - new_slpp), na.rm = TRUE)
} else {
    0
}
if (!is.finite(max_delta)) {
    max_delta <- 0
}
cat("[OK] ", label, " matches within SLPP tolerance ",
    format(abs_tol, scientific = FALSE), " (max_delta=",
    format(max_delta, scientific = FALSE), ")\n", sep = "")
RS
}

ensure_sequenza_in_lib "$old_r_lib" "old" "$old_sequenza_src" "$old_seq_version" "$old_copynumber_src"
ensure_sequenza_in_lib "$new_r_lib" "redesign" "$new_sequenza_test_src" "$new_seq_version" ""
report_r_lib_fingerprint "$old_r_lib" "old"
report_r_lib_fingerprint "$new_r_lib" "redesign"

if [[ "$deps_only" -eq 1 ]]; then
  echo "[OK] Dependency install complete for old/redesign libs."
  echo "[OK] old lib: $old_r_lib"
  echo "[OK] redesign lib: $new_r_lib"
  exit 0
fi

run_baseline_if_needed

gc_wig="${old_outdir}/seqz/$(basename "$reference").gc${bin_width}.wig.gz"
check_file "$gc_wig"
assert_gc_wig_scope_ok "$gc_wig" "old GC wig"
mapfile -t pileup_chromosomes < <(list_equality_pileup_chromosomes "$gc_wig")
if [[ "${#pileup_chromosomes[@]}" -eq 0 ]]; then
  echo "Error: no canonical chromosomes detected for redesign pileup generation from: $gc_wig" >&2
  exit 1
fi
echo "[INFO] Redesign pileup chromosome scope: ${#pileup_chromosomes[@]} (${pileup_chromosomes[*]})"

pileup_dir="${tmpdir}/pileup"
normal_pileup="${pileup_dir}/${sample_id}.normal.pileup.gz"
tumor_pileup="${pileup_dir}/${sample_id}.tumor.pileup.gz"

build_pair_pileups "$normal_bam" "$normal_pileup" "$tumor_bam" "$tumor_pileup"
run_redesign_if_needed "$normal_pileup" "$tumor_pileup" "$reference"

assert_seqz_scope_ok "${old_outdir}/seqz/${sample_id}.seqz.gz" "old raw seqz"
assert_seqz_scope_ok "${old_outdir}/seqz/${sample_id}.small.seqz.gz" "old binned seqz"
if [[ -s "${new_outdir}/seqz/${sample_id}.seqz.gz" ]]; then
  assert_seqz_scope_ok "${new_outdir}/seqz/${sample_id}.seqz.gz" "redesign raw seqz"
else
  echo "[INFO] Redesign raw seqz not present (merged preprocessing default); skipping raw seqz scope check"
fi
assert_seqz_partition_scope_ok "${new_outdir}/seqz/${sample_id}.small.seqz" "redesign binned seqz partitions"

old_results="${old_outdir}/results"
new_results="${new_outdir}/results"
check_file "${old_results}/${sample_id}_segments.txt"
check_file "${new_results}/${sample_id}_segments.txt"

status=0
compare_file "${old_results}/${sample_id}_segments.txt" "${new_results}/${sample_id}_segments.txt" "segments" || status=1
compare_file "${old_results}/${sample_id}_mutations.txt" "${new_results}/${sample_id}_mutations.txt" "mutations" || status=1
compare_alternative_solutions_file "${old_results}/${sample_id}_alternative_solutions.txt" "${new_results}/${sample_id}_alternative_solutions.txt" "alternative_solutions" "$alt_slpp_abs_tol" || status=1
compare_file "${old_results}/${sample_id}_confints_CP.txt" "${new_results}/${sample_id}_confints_CP.txt" "confints_CP" || status=1

if [[ "$status" -ne 0 ]]; then
  echo "[FAIL] Redesign output differs from baseline for one or more files." >&2
  exit 1
fi

cat <<DONE
[OK] Redesign equality test passed.
- Baseline output: ${old_outdir}
- Redesign output: ${new_outdir}
- Compared files:
  - ${sample_id}_segments.txt
  - ${sample_id}_mutations.txt
  - ${sample_id}_alternative_solutions.txt
  - ${sample_id}_confints_CP.txt
DONE
