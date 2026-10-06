#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_redesign.sh [options]

Run the redesigned pileup-first Sequenza pipeline:
1) consume indexed tumor/normal pileups
2) build chromosome-partitioned binned seqz via sequenza_core
   (outputs <prefix>_chrXX plus <prefix>.partitions.tsv)
3) run sequenza (R)
4) optionally score HRD from the final allele-specific segments (--hrd)

Required:
  --normal-pileup FILE   Indexed normal pileup (.gz + .tbi/.csi)
  --tumor-pileup FILE    Indexed tumor pileup (.gz + .tbi/.csi)
  --reference FILE       Reference FASTA (used by merged preprocessing)
  --sex female|male      Normal sex-chromosome copy-number model

Optional:
  --hrd                  Score HRD-LOH, TAI, LST after CNV calling (requires
                         all 22 autosomes; writes <sample>_hrd.tsv).
                         Install scarHRDcore first; SCARHRD_R_LIB selects its library.
                         Standalone/non-sequenza scoring: ./run_hrd.sh --help
  --outdir DIR           Output directory (default: ./ephemeral_build_testdata/sequenza_redesign_run)
  --sample-id ID         Sample prefix (default: tumor_vs_normal)
  --assembly NAME        Genome assembly / cytoband set for segmentation
                         (default: hg38)
  --threads N            Parallel workers for preprocessing (default: all CPUs)
  --chromosome-selection MODE
                         Chromosome selection for auto-selected regions:
                         intersection|canonical24 (default: intersection)
                         canonical24 requires chr1..chr22 in both inputs;
                         chrX/chrY are optional and use the input intersection.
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
    --sex female \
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
sex=""
run_hrd=0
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
    --sex)
      sex="$2"; shift 2 ;;
    --hrd)
      run_hrd=1; shift ;;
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

if [[ -z "$sex" ]]; then
  echo "Error: --sex is required and must be 'female' or 'male'" >&2
  exit 1
fi
if [[ "$sex" != "female" && "$sex" != "male" ]]; then
  echo "Error: --sex must be 'female' or 'male' (got: $sex)" >&2
  exit 1
fi
if [[ "$assembly" != "hg38" ]]; then
  echo "Error: --assembly must be 'hg38' for the validated GRCh38 reference profile (got: $assembly)" >&2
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
  "${script_dir}/scripts/build_sequenza_core.sh" "$sequtils_root"
}

is_bundled_sequenza_source() {
  local src_dir="$1"
  [[ -f "${src_dir}/src/Makevars" && -d "${src_dir}/src/sequenza_core/include/sequenza_core" ]]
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

seqz_cache_key_file() {
  printf '%s.cache-key\n' "$1"
}

seqz_cache_hash_file() {
  printf '%s.partitions.sha256\n' "$1"
}

seqz_partition_manifest_file() {
  printf '%s.partitions.tsv\n' "$1"
}

list_manifest_seqz_partition_names() {
  local prefix="$1"
  local validate_files="${2:-1}"
  Rscript --vanilla - "$prefix" "$chromosome_selection" "$validate_files" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
prefix <- args[[1]]
expected_mode <- args[[2]]
validate_files <- identical(args[[3]], "1")
suppressPackageStartupMessages(library(sequenza))
manifest <- sequenza:::read.seqz.partition.manifest(
  prefix,
  strict = TRUE,
  validate_files = validate_files
)
actual_mode <- attr(manifest, "selection_mode")
if (!identical(actual_mode, expected_mode)) {
  stop(
    "partition manifest selection mode is ", actual_mode,
    ", expected ", expected_mode,
    call. = FALSE
  )
}
writeLines(manifest$file[manifest$selected])
RS
}

indexed_file_index() {
  local file="$1"
  if [[ -f "${file}.tbi" && -f "${file}.csi" ]]; then
    return 1
  elif [[ -f "${file}.tbi" ]]; then
    printf '%s.tbi\n' "$file"
  elif [[ -f "${file}.csi" ]]; then
    printf '%s.csi\n' "$file"
  else
    return 1
  fi
}

file_cache_identity() {
  local file="$1"
  local absolute
  absolute="$(cd "$(dirname "$file")" && pwd -P)/$(basename "$file")"
  printf '%s|%s\n' "$absolute" "$(stat -Lc '%s|%y|%d|%i' "$file")"
}

write_expected_seqz_cache_key() {
  local destination="$1"
  local normal_index tumor_index tabix_path
  normal_index="$(indexed_file_index "$normal_pileup")"
  tumor_index="$(indexed_file_index "$tumor_pileup")"
  tabix_path="$(command -v tabix)"

  {
    printf 'format=sequenza-redesign-seqz-cache-v3\n'
    printf 'normal=%s\n' "$(file_cache_identity "$normal_pileup")"
    printf 'normal_index=%s\n' "$(file_cache_identity "$normal_index")"
    printf 'tumor=%s\n' "$(file_cache_identity "$tumor_pileup")"
    printf 'tumor_index=%s\n' "$(file_cache_identity "$tumor_index")"
    printf 'reference=%s\n' "$(file_cache_identity "$reference")"
    printf 'reference_fai=%s\n' "$(file_cache_identity "${reference}.fai")"
    printf 'tabix=%s\n' "$(file_cache_identity "$tabix_path")"
    printf 'runner_source_hash=%s\n' "$(sha256sum "$script_path" | awk '{print $1}')"
    printf 'sequenza_install_hash=%s\n' "$sequenza_install_hash"
    printf 'assembly=%s\n' "$assembly"
    printf 'reference_profile=grch38\n'
    printf 'chromosome_selection=%s\n' "$chromosome_selection"
    printf 'ignore_nonchr_contigs=%s\n' "$ignore_nonchr_contigs"
    printf 'bin_width=%s\n' "$bin_width"
    printf 'depth_sum=20\nqlimit=53\nhom_t=0.9\nhet_t=0.25\nhet_f=-0.2\n'
  } > "$destination"
}

have_any_seqz_cache_artifact() {
  local prefix="$1"
  local chr part
  [[ -e "$(seqz_cache_key_file "$prefix")" || \
     -e "$(seqz_cache_hash_file "$prefix")" || \
     -e "$(seqz_partition_manifest_file "$prefix")" ]] && return 0
  for chr in $(canonical_seqz_partition_chromosomes); do
    part="$(seqz_partition_file "$prefix" "$chr")"
    [[ -e "$part" ]] && return 0
  done
  return 1
}

print_seqz_cache_cleanup_command() {
  local prefix="$1"
  local chr
  printf '  rm -f --'
  printf ' %q' \
    "$(seqz_cache_key_file "$prefix")" \
    "$(seqz_cache_hash_file "$prefix")" \
    "$(seqz_partition_manifest_file "$prefix")"
  for chr in $(canonical_seqz_partition_chromosomes); do
    printf ' %q' "$(seqz_partition_file "$prefix" "$chr")"
  done
  printf '\n'
}

seqz_cache_is_reusable() {
  local prefix="$1"
  local key_file hash_file manifest_file expected_key hash_dir names_tmp
  local expected_key_hash actual_key_hash
  local -a expected_partition_names=()
  local -a expected_hash_names=()
  key_file="$(seqz_cache_key_file "$prefix")"
  hash_file="$(seqz_cache_hash_file "$prefix")"
  manifest_file="$(seqz_partition_manifest_file "$prefix")"
  [[ -f "$key_file" && -f "$hash_file" && -f "$manifest_file" ]] || return 1

  expected_key="$(mktemp "${key_file}.expected.XXXXXX")"
  write_expected_seqz_cache_key "$expected_key"
  expected_key_hash="$(sha256sum "$expected_key" | awk '{print $1}')"
  actual_key_hash="$(sha256sum "$key_file" | awk '{print $1}')"
  if [[ "$expected_key_hash" != "$actual_key_hash" ]]; then
    rm -f "$expected_key"
    echo "[ERROR] Cached seqz key does not match current inputs, options, or native source." >&2
    echo "[ERROR]   path:            $key_file" >&2
    echo "[ERROR]   expected sha256: $expected_key_hash" >&2
    echo "[ERROR]   actual sha256:   $actual_key_hash" >&2
    return 1
  fi
  rm -f "$expected_key"

  names_tmp="$(mktemp "${manifest_file}.names.XXXXXX")"
  if ! list_manifest_seqz_partition_names "$prefix" 0 > "$names_tmp"; then
    rm -f "$names_tmp"
    echo "[ERROR] Cached seqz partition manifest is malformed or has the wrong selection mode: $manifest_file" >&2
    return 1
  fi
  mapfile -t expected_partition_names < "$names_tmp"
  rm -f "$names_tmp"
  if [[ "${#expected_partition_names[@]}" -eq 0 ]]; then
    echo "[ERROR] Cached seqz partition manifest selects no partitions: $manifest_file" >&2
    return 1
  fi

  hash_dir="$(dirname "$hash_file")"
  expected_hash_names+=("$(basename "$manifest_file")")
  expected_hash_names+=("${expected_partition_names[@]}")
  if ! "${script_dir}/scripts/verify_sha256_manifest.sh" \
      "$hash_file" "$hash_dir" "${expected_hash_names[@]}"; then
    echo "[ERROR] Cached seqz partition hash validation failed: $hash_file" >&2
    return 1
  fi
  if ! list_manifest_seqz_partition_names "$prefix" 1 >/dev/null; then
    echo "[ERROR] Cached seqz partition files violate their manifest contract: $manifest_file" >&2
    return 1
  fi
  return 0
}

commit_seqz_cache() {
  local prefix="$1"
  local key_file hash_file manifest_file key_tmp hash_tmp hash_dir names_tmp part
  local -a partition_names=()
  key_file="$(seqz_cache_key_file "$prefix")"
  hash_file="$(seqz_cache_hash_file "$prefix")"
  manifest_file="$(seqz_partition_manifest_file "$prefix")"
  hash_dir="$(dirname "$hash_file")"
  names_tmp="$(mktemp "${manifest_file}.names.XXXXXX")"
  if ! list_manifest_seqz_partition_names "$prefix" 1 > "$names_tmp"; then
    rm -f "$names_tmp"
    echo "[ERROR] Refusing to commit an invalid seqz partition manifest: $manifest_file" >&2
    return 1
  fi
  mapfile -t partition_names < "$names_tmp"
  rm -f "$names_tmp"
  if [[ "${#partition_names[@]}" -eq 0 ]]; then
    echo "[ERROR] Refusing to commit a seqz cache with no selected partitions." >&2
    return 1
  fi

  key_tmp="$(mktemp "${key_file}.tmp.XXXXXX")"
  hash_tmp="$(mktemp "${hash_file}.tmp.XXXXXX")"

  write_expected_seqz_cache_key "$key_tmp"
  if ! (
    cd "$hash_dir"
    sha256sum -- "$(basename "$manifest_file")"
    for part in "${partition_names[@]}"; do
      sha256sum -- "$part"
    done
  ) > "$hash_tmp"; then
    rm -f "$key_tmp" "$hash_tmp"
    echo "[ERROR] Failed to hash seqz cache artifacts." >&2
    return 1
  fi

  mv -f "$hash_tmp" "$hash_file"
  # The key is the completion marker and must be committed last.
  mv -f "$key_tmp" "$key_file"
}

assert_manifest_seqz_partitions() {
  local prefix="$1"
  local label="$2"
  local manifest_file names_tmp
  local -a partition_names=()
  manifest_file="$(seqz_partition_manifest_file "$prefix")"
  names_tmp="$(mktemp "${manifest_file}.names.XXXXXX")"
  if ! list_manifest_seqz_partition_names "$prefix" 1 > "$names_tmp"; then
    rm -f "$names_tmp"
    echo "Error: invalid ${label} partition manifest: $manifest_file" >&2
    exit 1
  fi
  mapfile -t partition_names < "$names_tmp"
  rm -f "$names_tmp"
  if [[ "${#partition_names[@]}" -eq 0 ]]; then
    echo "Error: ${label} partition manifest selects no chromosomes: $manifest_file" >&2
    exit 1
  fi
  echo "[INFO] ${label} manifest selects ${#partition_names[@]} partition(s): ${partition_names[*]}"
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
  check_file "${reference}.fai"
fi
check_nonempty_value "--assembly" "$assembly"
if ! normal_pileup_index="$(indexed_file_index "$normal_pileup")"; then
  echo "Error: expected exactly one index for normal pileup ($normal_pileup): .tbi or .csi" >&2
  exit 1
fi
if ! tumor_pileup_index="$(indexed_file_index "$tumor_pileup")"; then
  echo "Error: expected exactly one index for tumor pileup ($tumor_pileup): .tbi or .csi" >&2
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
check_cmd sha256sum
check_cmd stat
check_file "${script_dir}/scripts/hash_source_tree.sh"
check_file "${script_dir}/scripts/sequenza_core_build_hash.sh"
check_file "${script_dir}/scripts/build_sequenza_core.sh"
check_file "${script_dir}/scripts/verify_sha256_manifest.sh"

# Ensure R + sequenza package
check_cmd Rscript
if [[ "$run_hrd" -eq 1 ]]; then
  check_file "${script_dir}/run_hrd.sh"
  check_file "${script_dir}/scripts/run_hrd.R"
  # Resolve the installed HRD package now, before preprocessing/fitting.
  "${script_dir}/run_hrd.sh" --version >/dev/null
fi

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
required <- character()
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
  cat("[INFO] Redesign R core has no extra CRAN runtime deps.\n")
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
sequenza_hash_marker="${r_lib}/.sequenza_source_hash"
sequenza_core_marker="${r_lib}/.sequenza_core_static_lib"
sequenza_source_hash="$("${script_dir}/scripts/hash_source_tree.sh" "$sequenza_src_abs")"
if [[ "$bundled_sequenza_core" -eq 1 ]]; then
  sequenza_install_hash="$sequenza_source_hash"
else
  sequenza_core_source_hash="$("${script_dir}/scripts/sequenza_core_build_hash.sh" "$sequenza_utils_src_abs")"
  sequenza_install_hash="$(printf 'package=%s\ncore=%s\n' "$sequenza_source_hash" "$sequenza_core_source_hash" | sha256sum | awk '{print $1}')"
fi
need_install=0
if ! Rscript -e "quit(status = ifelse(requireNamespace('sequenza', quietly = TRUE), 0, 1))"; then
  need_install=1
elif [[ ! -f "$sequenza_marker" ]] || [[ "$(cat "$sequenza_marker")" != "$sequenza_src_abs" ]]; then
  need_install=1
elif [[ ! -f "$sequenza_hash_marker" ]] || [[ "$(cat "$sequenza_hash_marker")" != "$sequenza_install_hash" ]]; then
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
  printf '%s\n' "$sequenza_src_abs" > "${sequenza_marker}.tmp"
  mv -f "${sequenza_marker}.tmp" "$sequenza_marker"
  printf '%s\n' "$sequenza_install_hash" > "${sequenza_hash_marker}.tmp"
  mv -f "${sequenza_hash_marker}.tmp" "$sequenza_hash_marker"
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

if seqz_cache_is_reusable "$binned_seqz_prefix"; then
  echo "[INFO] Reusing validated manifest-backed binned seqz partitions: $binned_seqz_prefix"
elif have_any_seqz_cache_artifact "$binned_seqz_prefix"; then
  echo "[ERROR] Refusing to reuse or overwrite an incomplete, stale, or corrupted seqz cache." >&2
  echo "[ERROR] Remove it explicitly before rebuilding:" >&2
  print_seqz_cache_cleanup_command "$binned_seqz_prefix" >&2
  exit 1
else
  echo "[INFO] Running sequenza_core preprocessing"
  Rscript - "$normal_pileup" "$tumor_pileup" "$binned_seqz_prefix" "$reference" \
    "$threads" "$bin_width" "$ignore_nonchr_contigs" "$chromosome_selection" \
    "$assembly" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
normal_pileup <- args[[1]]
tumor_pileup <- args[[2]]
out_prefix <- args[[3]]
reference_fasta <- args[[4]]
nproc <- as.integer(args[[5]])
window <- as.integer(args[[6]])
ignore_nonchr <- identical(args[[7]], "1")
chromosome_selection <- args[[8]]
assembly <- args[[9]]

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
  reference_profile = if (identical(assembly, "hg38")) "grch38" else "none",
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
  assert_manifest_seqz_partitions "$binned_seqz_prefix" "binned seqz"
  commit_seqz_cache "$binned_seqz_prefix"
  echo "[INFO] Committed validated binned seqz cache metadata"
fi

# sequenza analysis in R
if [[ "$run_hrd" -eq 1 ]]; then
  # Refuse chromosome-restricted runs before expensive CNV fitting. This is a
  # presence gate only; final allele-specific segments are validated separately.
  Rscript --vanilla - "$(seqz_partition_manifest_file "$binned_seqz_prefix")" <<'RS'
manifest <- read.delim(commandArgs(trailingOnly = TRUE)[[1]], check.names = FALSE)
present <- manifest$chromosome[manifest$selected & manifest$analyzable & manifest$data_rows > 0]
missing <- setdiff(paste0("chr", 1:22), present)
if (length(missing)) stop("--hrd requires all 22 analyzable autosomes; missing: ",
    paste(missing, collapse = ", "), call. = FALSE)
RS
fi
results_dir="$outdir/results"
mkdir -p "$results_dir"

echo "[INFO] Running sequenza in R"
Rscript - "$r_seqz_input" "$sample_id" "$results_dir" "$assembly" "$sex" \
  "$normal_pileup" "$tumor_pileup" "$reference" \
  "$(seqz_cache_key_file "$binned_seqz_prefix")" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
seqz_file <- args[[1]]
sample_id <- args[[2]]
out_dir <- args[[3]]
assembly <- args[[4]]
sex <- args[[5]]
normal_pileup <- args[[6]]
tumor_pileup <- args[[7]]
reference_fasta <- args[[8]]
seqz_cache_key <- args[[9]]
options(lifecycle_verbosity = "quiet")

suppressPackageStartupMessages(library(sequenza))

seqz_data <- sequenza.extract(seqz_file, verbose = TRUE, assembly = assembly)
cp_table <- sequenza.fit(seqz_data, sex = sex)
sequenza.results(
  sequenza.extract = seqz_data,
  cp.table = cp_table,
  sample.id = sample_id,
  out.dir = out_dir,
  sex = sex
)
file_identity <- function(path) {
  normalized <- normalizePath(path, mustWork = TRUE)
  info <- file.info(normalized)
  paste(
    normalized,
    as.character(info$size),
    format(info$mtime, "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC"),
    sep = "|"
  )
}
index_path <- function(path) {
  candidates <- paste0(path, c(".tbi", ".csi"))
  present <- candidates[file.exists(candidates)]
  if (length(present) != 1L) {
    stop("Expected exactly one pileup index for ", path, call. = FALSE)
  }
  present[[1L]]
}
write.table(
  data.frame(
    key = c(
      "sample_id", "sex", "assembly", "reference_profile", "seqz_input",
      "normal_pileup", "normal_pileup_index", "tumor_pileup",
      "tumor_pileup_index", "reference_fasta", "reference_fai",
      "seqz_cache_key"
    ),
    value = c(
      sample_id, sex, assembly, "grch38",
      normalizePath(seqz_file, mustWork = FALSE),
      file_identity(normal_pileup), file_identity(index_path(normal_pileup)),
      file_identity(tumor_pileup), file_identity(index_path(tumor_pileup)),
      file_identity(reference_fasta),
      file_identity(paste0(reference_fasta, ".fai")),
      file_identity(seqz_cache_key)
    ),
    stringsAsFactors = FALSE
  ),
  file = file.path(out_dir, paste0(sample_id, "_run_manifest.tsv")),
  sep = "\t", quote = FALSE, row.names = FALSE
)
RS

segments_file="$results_dir/${sample_id}_segments.txt"
mutations_file="$results_dir/${sample_id}_mutations.txt"
run_manifest_file="$results_dir/${sample_id}_run_manifest.tsv"

if [[ "$run_hrd" -eq 1 ]]; then
  echo "[INFO] Scoring HRD from final allele-specific segments"
  "${script_dir}/run_hrd.sh" --input "$segments_file" --format sequenza \
    --sample-id "$sample_id" --assembly "$assembly" \
    --output "$results_dir/${sample_id}_hrd.tsv" --force
fi

cat <<DONE
[OK] Redesign pipeline complete.
- Segments/CNV calls: ${segments_file}
- Mutation table:     ${mutations_file}
- Run manifest:       ${run_manifest_file}
- Full result folder: ${results_dir}
DONE
if [[ "$run_hrd" -eq 1 ]]; then
  echo "- HRD scores:         ${results_dir}/${sample_id}_hrd.tsv"
fi
