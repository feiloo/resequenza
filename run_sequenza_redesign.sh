#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_redesign.sh [options]

Run the redesigned pileup-first Sequenza pipeline:
1) consume indexed tumor/normal pileups
2) build chromosome-partitioned binned seqz via sequenza_core
   (outputs <prefix>_chrXX)
3) run sequenza (R)

Required:
  --normal-pileup FILE   Indexed normal pileup (.gz + .tbi/.csi)
  --tumor-pileup FILE    Indexed tumor pileup (.gz + .tbi/.csi)
  --reference FILE       Reference FASTA (used by merged preprocessing)

Optional:
  --outdir DIR           Output directory (default: ./ephemeral_build_testdata/sequenza_redesign_run)
  --sample-id ID         Sample prefix (default: tumor_vs_normal)
  --assembly NAME        Genome assembly / cytoband set for segmentation
                         (default: hg38)
  --threads N            Parallel workers for preprocessing (default: all CPUs)
  --chromosome-selection MODE
                         Chromosome selection for auto-selected regions:
                         intersection|canonical24 (default: intersection)
  --ignore-nonchr-contigs
                         In auto chromosome selection, ignore and warn on
                         contigs that do not follow chr... naming. Default off.
  --bin-width N          seqz binning window (default: 50)
  --sequenza-src DIR     Redesign sequenza R source (default: ./sequenza_redesign)
  --sequenza-utils-src DIR
                         sequenza_core provider source for non-bundled installs
                         (default: ./sequenza-utils_redesign)
  --r-lib DIR            R library dir (default: ./ephemeral_build_testdata/r_libs/run_sequenza_redesign)
  --memory-max SIZE      Process-tree memory budget where supported
                         (default: 64G)
  --memory-swap-max N    Swap budget where supported (default: 0)
  --no-memory-limit      Disable memory limiting
  --no-systemd-limit     Legacy alias for --no-memory-limit
  -h, --help             Show this help

Example:
  ./run_sequenza_redesign.sh \
    --normal-pileup input/normal.pileup.gz \
    --tumor-pileup input/tumor.pileup.gz \
    --reference primary_testdata/reference/Homo_sapiens_assembly38.fasta \
    --sample-id WES_EA_T1_vs_N1 \
    --outdir ephemeral_build_testdata/out_wes_redesign \
    --threads 20
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
script_path="${script_dir}/$(basename "${BASH_SOURCE[0]}")"
original_args=("$@")

# Defaults
data_root="${script_dir}/ephemeral_build_testdata"
outdir="${data_root}/sequenza_redesign_run"
sample_id="tumor_vs_normal"
assembly="hg38"
detect_default_threads() {
  if command -v nproc >/dev/null 2>&1; then
    nproc
    return
  fi
  if command -v getconf >/dev/null 2>&1; then
    getconf _NPROCESSORS_ONLN 2>/dev/null && return
  fi
  echo 1
}
threads="$(detect_default_threads)"
chromosome_selection="intersection"
ignore_nonchr_contigs=0
bin_width=50
normal_pileup=""
tumor_pileup=""
reference=""
sequenza_src="${script_dir}/sequenza_redesign"
sequenza_utils_src="${script_dir}/sequenza-utils_redesign"
r_lib="${data_root}/r_libs/run_sequenza_redesign"
memory_max="64G"
memory_swap_max="0"
enable_systemd_limit=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --normal-pileup)
      normal_pileup="$2"; shift 2 ;;
    --tumor-pileup)
      tumor_pileup="$2"; shift 2 ;;
    --reference)
      reference="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
    --sample-id)
      sample_id="$2"; shift 2 ;;
    --assembly)
      assembly="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --chromosome-selection)
      chromosome_selection="$2"; shift 2 ;;
    --ignore-nonchr-contigs)
      ignore_nonchr_contigs=1; shift ;;
    --bin-width)
      bin_width="$2"; shift 2 ;;
    --sequenza-src)
      sequenza_src="$2"; shift 2 ;;
    --sequenza-utils-src)
      sequenza_utils_src="$2"; shift 2 ;;
    --r-lib)
      r_lib="$2"; shift 2 ;;
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --no-memory-limit)
      enable_systemd_limit=0; shift ;;
    --no-systemd-limit)
      enable_systemd_limit=0; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
  exit 1
fi

if [[ "$chromosome_selection" != "intersection" && "$chromosome_selection" != "canonical24" ]]; then
  echo "Error: --chromosome-selection must be 'intersection' or 'canonical24' (got: $chromosome_selection)" >&2
  exit 1
fi

check_file() {
  local f="$1"
  if [[ ! -s "$f" ]]; then
    echo "Error: file not found or empty: $f" >&2
    exit 1
  fi
}

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
    exit 1
  fi
}

check_nonempty_value() {
  local name="$1"
  local value="$2"
  if [[ -z "$value" ]]; then
    echo "Error: ${name} must be non-empty" >&2
    exit 1
  fi
}

ensure_sequenza_core_static_lib() {
  local sequtils_root="$1"
  echo "[INFO] Building redesign sequenza_core static library"
  (
    cd "$sequtils_root"
    cmake --preset sequenza-core
    cmake --build --preset sequenza-core
  )
}

is_bundled_sequenza_source() {
  local src_dir="$1"
  [[ -f "${src_dir}/src/Makevars" && -d "${src_dir}/src/sequenza_core/include/sequenza_core" ]]
}

has_index() {
  local f="$1"
  [[ -f "${f}.tbi" || -f "${f}.csi" ]]
}

canonical_seqz_partition_chromosomes() {
  for chr in {1..22} X Y; do
    printf 'chr%s\n' "$chr"
  done
}

seqz_partition_file() {
  local prefix="$1"
  local chromosome="$2"
  printf '%s_%s\n' "$prefix" "$chromosome"
}

list_missing_seqz_partitions() {
  local prefix="$1"
  local chr
  local part
  for chr in $(canonical_seqz_partition_chromosomes); do
    part="$(seqz_partition_file "$prefix" "$chr")"
    if [[ ! -s "$part" ]]; then
      printf '%s\n' "$chr"
    fi
  done
}

have_all_seqz_partitions() {
  local prefix="$1"
  local missing
  missing="$(list_missing_seqz_partitions "$prefix" | wc -l | awk '{print $1}')"
  [[ "$missing" -eq 0 ]]
}

assert_all_seqz_partitions() {
  local prefix="$1"
  local label="$2"
  local missing_list
  if have_all_seqz_partitions "$prefix"; then
    return 0
  fi
  missing_list="$(list_missing_seqz_partitions "$prefix" | tr '\n' ' ' | sed 's/[[:space:]]*$//')"
  echo "Error: missing ${label} partition files for prefix: $prefix" >&2
  echo "Error: missing chromosomes: ${missing_list}" >&2
  echo "Error: expected files with pattern: <prefix>_chrXX (chr1..chr22,chrX,chrY)" >&2
  exit 1
}

remove_stale_monolithic_seqz_outputs() {
  local prefix="$1"

  # The redesign runtime consumes partition files named <prefix>_chrXX. Remove
  # exact monolithic files at the same prefix so stale outputs cannot be used or
  # reported as current artifacts.
  rm -f \
    "$prefix" "$prefix.tbi" "$prefix.csi" \
    "$prefix.tmp" "$prefix.tmp.tbi" "$prefix.tmp.csi" \
    "${prefix}.gz" "${prefix}.gz.tbi" "${prefix}.gz.csi" \
    "${prefix}.gz.tmp" "${prefix}.gz.tmp.tbi" "${prefix}.gz.tmp.csi"
}

# Re-run the full script under the shared memory limiter.
# Prefer systemd-run, then cgroup v2, then per-process ulimit fallback.
if [[ "$enable_systemd_limit" -eq 1 && "${SEQUENZA_MEMORY_LIMITED:-0}" != "1" ]]; then
  check_file "${script_dir}/scripts/run_with_memory_limit.sh"
  exec "${script_dir}/scripts/run_with_memory_limit.sh" \
    --memory-max "$memory_max" \
    --memory-swap-max "$memory_swap_max" \
    --label "sequenza-redesign-${sample_id}" \
    -- "$script_path" "${original_args[@]}"
fi

if [[ -z "$normal_pileup" || -z "$tumor_pileup" ]]; then
  echo "Error: --normal-pileup and --tumor-pileup are required" >&2
  usage >&2
  exit 1
fi
if [[ -z "$reference" ]]; then
  echo "Error: --reference is required" >&2
  usage >&2
  exit 1
fi

check_file "$normal_pileup"
check_file "$tumor_pileup"
if [[ -n "$reference" ]]; then
  check_file "$reference"
fi
check_nonempty_value "--assembly" "$assembly"
if ! has_index "$normal_pileup"; then
  echo "Error: missing index for normal pileup ($normal_pileup). Expected .tbi or .csi" >&2
  exit 1
fi
if ! has_index "$tumor_pileup"; then
  echo "Error: missing index for tumor pileup ($tumor_pileup). Expected .tbi or .csi" >&2
  exit 1
fi

mkdir -p "$r_lib"
export R_LIBS_USER="$r_lib"
if [[ -n "${R_LIBS:-}" ]]; then
  export R_LIBS="${r_lib}:${R_LIBS}"
else
  export R_LIBS="${r_lib}"
fi

mkdir -p "$outdir" "$outdir/seqz" "$outdir/results"

# redesign sources
check_file "${sequenza_src}/DESCRIPTION"
check_cmd cmake

# Ensure R + sequenza package
check_cmd Rscript

ensure_redesign_r_deps() {
  local lib_dir="$1"

  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir${R_LIBS:+:${R_LIBS}}" R_LIBS_SITE="" \
    Rscript --vanilla - "$lib_dir" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]

repos <- getOption("repos")
repos_cran <- if (!is.null(repos) && ("CRAN" %in% names(repos))) unname(repos["CRAN"]) else ""
if (is.null(repos) || !("CRAN" %in% names(repos)) ||
    identical(repos_cran, "@CRAN@") || !nzchar(repos_cran)) {
  repos["CRAN"] <- "https://cloud.r-project.org"
}
options(repos = repos)

hard_dep_types <- c("Depends", "Imports", "LinkingTo")
required <- c("squash")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("[INFO] Installing redesign R deps:", paste(missing, collapse = ", "), "\n")
  install.packages(
    missing,
    lib = lib_dir,
    dependencies = hard_dep_types,
    Ncpus = 1L
  )
} else {
  cat("[INFO] Redesign R deps already available:", paste(required, collapse = ", "), "\n")
}
RS
}

ensure_redesign_r_deps "$r_lib"

bundled_sequenza_core=0
if is_bundled_sequenza_source "$sequenza_src"; then
  bundled_sequenza_core=1
else
  if [[ ! -f "${sequenza_utils_src}/sequenza_core/src/core.cpp" ]] || \
     [[ ! -f "${sequenza_utils_src}/sequenza_core/include/sequenza_core/core.hpp" ]]; then
    echo "Error: sequenza_core source not found at ${sequenza_utils_src}" >&2
    exit 1
  fi
  sequenza_utils_src_abs="$(cd "$sequenza_utils_src" && pwd)"
  sequenza_core_build_dir="$(dirname "$sequenza_utils_src_abs")/ephemeral_build_testdata/sequenza_utils_redesign_core_build"
  sequenza_core_static_lib="${sequenza_core_build_dir}/libsequenza_core.a"
  ensure_sequenza_core_static_lib "$sequenza_utils_src"
  check_file "$sequenza_core_static_lib"
fi

sequenza_src_abs="$(cd "$sequenza_src" && pwd)"
sequenza_marker="${r_lib}/.sequenza_source_path"
sequenza_core_marker="${r_lib}/.sequenza_core_static_lib"
need_install=0
if ! Rscript -e "quit(status = ifelse(requireNamespace('sequenza', quietly = TRUE), 0, 1))"; then
  need_install=1
elif [[ ! -f "$sequenza_marker" ]] || [[ "$(cat "$sequenza_marker")" != "$sequenza_src_abs" ]]; then
  need_install=1
elif find "$sequenza_src" -type f \( -name '*.R' -o -name 'DESCRIPTION' -o -name 'NAMESPACE' \) -newer "$sequenza_marker" | grep -q .; then
  need_install=1
elif [[ "$bundled_sequenza_core" -eq 0 ]] && { [[ ! -f "$sequenza_core_marker" ]] || [[ "$(cat "$sequenza_core_marker")" != "$sequenza_core_static_lib" ]] || [[ "$sequenza_core_static_lib" -nt "$sequenza_marker" ]]; }; then
  need_install=1
fi

if [[ "$need_install" -eq 1 ]]; then
  echo "[INFO] Installing sequenza from redesign source: ${sequenza_src_abs}"
  if [[ "$bundled_sequenza_core" -eq 1 ]]; then
    R CMD INSTALL --library="$r_lib" "$sequenza_src"
    rm -f "$sequenza_core_marker"
  else
    SEQUENZA_CORE_ROOT="$sequenza_utils_src_abs" \
    SEQUENZA_CORE_BUILD_DIR="$sequenza_core_build_dir" \
    R CMD INSTALL --library="$r_lib" "$sequenza_src"
    printf '%s\n' "$sequenza_core_static_lib" > "$sequenza_core_marker"
  fi
  printf '%s\n' "$sequenza_src_abs" > "$sequenza_marker"
else
  echo "[INFO] Reusing cached sequenza install from redesign source: ${sequenza_src_abs}"
fi

check_cmd tabix

# sequenza_core preprocessing (merged-only redesign workflow)
raw_seqz_prefix="$outdir/seqz/${sample_id}.seqz"
binned_seqz_prefix="$outdir/seqz/${sample_id}.small.seqz"
r_seqz_input="$binned_seqz_prefix"

remove_stale_monolithic_seqz_outputs "$raw_seqz_prefix"
remove_stale_monolithic_seqz_outputs "$binned_seqz_prefix"

if ! have_all_seqz_partitions "$binned_seqz_prefix"; then
  echo "[INFO] Running sequenza_core preprocessing"
  Rscript - "$normal_pileup" "$tumor_pileup" "$binned_seqz_prefix" "$reference" \
    "$threads" "$bin_width" "$ignore_nonchr_contigs" "$chromosome_selection" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
normal_pileup <- args[[1]]
tumor_pileup <- args[[2]]
out_prefix <- args[[3]]
reference_fasta <- args[[4]]
nproc <- as.integer(args[[5]])
window <- as.integer(args[[6]])
ignore_nonchr <- identical(args[[7]], "1")
chromosome_selection <- args[[8]]

options(lifecycle_verbosity = "quiet")

suppressPackageStartupMessages(library(sequenza))

result <- sequenza:::sequenza_core_run_mpile2seqz_binning(
  normal = normal_pileup,
  tumor = tumor_pileup,
  out_prefix = out_prefix,
  reference = reference_fasta,
  verbose = TRUE,
  ignore_nonchr_contigs = ignore_nonchr,
  chromosome_selection = chromosome_selection,
  nproc = nproc,
  window = window,
  gc_window = window
)

if (length(result$info) > 0) {
  writeLines(paste("[INFO]", result$info))
}
if (length(result$warnings) > 0) {
  writeLines(paste("[WARN]", result$warnings), con = stderr())
}
RS
  assert_all_seqz_partitions "$binned_seqz_prefix" "binned seqz"
else
  echo "[INFO] Reusing cached binned seqz partitions: ${binned_seqz_prefix}_chrXX"
fi

# sequenza analysis in R
results_dir="$outdir/results"
mkdir -p "$results_dir"

echo "[INFO] Running sequenza in R"
Rscript - "$r_seqz_input" "$sample_id" "$results_dir" "$assembly" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
seqz_file <- args[[1]]
sample_id <- args[[2]]
out_dir <- args[[3]]
assembly <- args[[4]]
options(lifecycle_verbosity = "quiet")

suppressPackageStartupMessages(library(sequenza))

seqz_data <- sequenza.extract(seqz_file, verbose = TRUE, assembly = assembly)
cp_table <- sequenza.fit(seqz_data)
sequenza.results(
  sequenza.extract = seqz_data,
  cp.table = cp_table,
  sample.id = sample_id,
  out.dir = out_dir
)
RS

segments_file="$results_dir/${sample_id}_segments.txt"
mutations_file="$results_dir/${sample_id}_mutations.txt"

cat <<DONE
[OK] Redesign pipeline complete.
- Segments/CNV calls: ${segments_file}
- Mutation table:     ${mutations_file}
- Full result folder: ${results_dir}
DONE
