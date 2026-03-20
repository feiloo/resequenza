#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_redesign.sh [options]

Run the redesigned pileup-first Sequenza pipeline:
1) consume indexed tumor/normal pileups
2) build chromosome-partitioned binned seqz via sequenza-utils
   mpile2seqz_binning (outputs <prefix>_chrXX)
3) run sequenza (R)

Required:
  --normal-pileup FILE   Indexed normal pileup (.gz + .tbi/.csi)
  --tumor-pileup FILE    Indexed tumor pileup (.gz + .tbi/.csi)
  --reference FILE       Reference FASTA (used by merged preprocessing)

Optional:
  --outdir DIR           Output directory (default: ./ephemeral_build_testdata/sequenza_redesign_run)
  --sample-id ID         Sample prefix (default: tumor_vs_normal)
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
                         Redesign sequenza-utils source (default: ./sequenza-utils_redesign)
  --r-lib DIR            R library dir (default: ./ephemeral_build_testdata/r_libs/run_sequenza_redesign)
  --memory-max SIZE      systemd MemoryMax (default: 100G)
  --memory-swap-max N    systemd MemorySwapMax (default: 0)
  --no-systemd-limit     Disable systemd-run resource limiting
  -h, --help             Show this help

Example:
  ./run_sequenza_redesign.sh \
    --normal-pileup input/normal.pileup.gz \
    --tumor-pileup input/tumor.pileup.gz \
    --reference ephemeral_build_testdata/reference/Homo_sapiens_assembly38.fasta \
    --sample-id WES_EA_T1_vs_N1 \
    --outdir ephemeral_build_testdata/out_wes_redesign \
    --threads 20
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
original_args=("$@")

# Defaults
data_root="${script_dir}/ephemeral_build_testdata"
outdir="${data_root}/sequenza_redesign_run"
sample_id="tumor_vs_normal"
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
memory_max="100G"
memory_swap_max="0"
enable_systemd_limit=1
vroom_connection_size="${VROOM_CONNECTION_SIZE:-67108864}"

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

# Re-run the full script under systemd with memory limits.
# Use an env flag to prevent recursive systemd-run calls.
if [[ "$enable_systemd_limit" -eq 1 && "${SEQUENZA_IN_SYSTEMD:-0}" != "1" ]]; then
  check_cmd systemd-run
  unit_safe="$(echo "${sample_id}" | tr -cs 'A-Za-z0-9_.-' '_')"
  unit_name="sequenza-redesign-${unit_safe}-$(date +%s)"
  echo "[INFO] Launching under systemd-run (${unit_name}) with MemoryMax=${memory_max}, MemorySwapMax=${memory_swap_max}"
  exec systemd-run \
    --quiet \
    --wait \
    --collect \
    --pipe \
    --same-dir \
    --unit "${unit_name}" \
    --property "MemoryMax=${memory_max}" \
    --property "MemorySwapMax=${memory_swap_max}" \
    --setenv=SEQUENZA_IN_SYSTEMD=1 \
    --setenv=VROOM_CONNECTION_SIZE="${vroom_connection_size}" \
    "$0" "${original_args[@]}"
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
export VROOM_CONNECTION_SIZE="${vroom_connection_size}"

mkdir -p "$outdir" "$outdir/seqz" "$outdir/results"

# redesign sources
check_file "${sequenza_src}/DESCRIPTION"
if [[ ! -f "${sequenza_utils_src}/sequenza/main.py" ]]; then
  echo "Error: redesign sequenza-utils source not found at ${sequenza_utils_src}" >&2
  exit 1
fi
check_cmd python3
check_cmd cmake

sequenza_utils_src_abs="$(cd "$sequenza_utils_src" && pwd)"
sequenza_core_build_dir="$(dirname "$sequenza_utils_src_abs")/ephemeral_build_testdata/sequenza_utils_redesign_core_build"
sequenza_core_static_lib="${sequenza_core_build_dir}/libsequenza_core.a"

run_sequtils() {
  PYTHONPATH="${sequenza_utils_src}${PYTHONPATH:+:${PYTHONPATH}}" \
    python3 -m sequenza.main "$@"
}

ensure_sequtils_c_extension() {
  local sequtils_root="$1"
  local label="$2"
  local setup_py="${sequtils_root}/setup.py"
  local src_parsers="${sequtils_root}/sequenza_core/src/parsers.cpp"
  local src_core="${sequtils_root}/sequenza_core/src/core.cpp"
  local src_pileup="${sequtils_root}/bindings/python/c_pileup.cpp"
  local src_seqz="${sequtils_root}/bindings/python/c_seqz.cpp"

  if [[ ! -f "$setup_py" || ! -f "$src_parsers" || ! -f "$src_core" || ! -f "$src_pileup" || ! -f "$src_seqz" ]]; then
    echo "Error: ${label}: native extension sources not found." >&2
    return 1
  fi

  if PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY' >/dev/null 2>&1
import importlib.util
required = ("sequenza.c_pileup", "sequenza.c_seqz")
missing = [name for name in required if importlib.util.find_spec(name) is None]
raise SystemExit(0 if not missing else 1)
PY
  then
    echo "[INFO] ${label}: native extensions already available."
    return 0
  fi

  echo "[INFO] Building ${label} native extensions in-place"
  if ! python3 - "$sequtils_root" <<'PY'
import pathlib
import subprocess
import sys

root = pathlib.Path(sys.argv[1]).resolve()
cmd = [sys.executable, "setup.py", "build_ext", "--inplace"]
subprocess.check_call(cmd, cwd=str(root))
PY
  then
    echo "Error: ${label}: failed to build native extensions." >&2
    return 1
  fi

  if PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY' >/dev/null 2>&1
import importlib.util
required = ("sequenza.c_pileup", "sequenza.c_seqz")
missing = [name for name in required if importlib.util.find_spec(name) is None]
raise SystemExit(0 if not missing else 1)
PY
  then
    echo "[INFO] ${label}: native extension build complete."
  else
    echo "Error: ${label}: native extensions did not pass import check." >&2
    return 1
  fi
}

ensure_sequenza_iotools_latest() {
  local lib_dir="$1"

  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript --vanilla - "$lib_dir" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]

iotools_version_in_lib <- function() {
  ip <- tryCatch(installed.packages(lib.loc = lib_dir), error = function(e) NULL)
  if (is.null(ip) || !("iotools" %in% rownames(ip))) {
    return("")
  }
  as.character(ip["iotools", "Version"])
}

is_iotools_available_anywhere <- function() {
  suppressWarnings(requireNamespace("iotools", quietly = TRUE))
}

iotools_version_anywhere <- function() {
  if (!is_iotools_available_anywhere()) {
    return("")
  }
  as.character(utils::packageVersion("iotools"))
}

current <- iotools_version_in_lib()
if (nzchar(current)) {
  cat("[INFO] redesign iotools currently installed:", current, "\n")
} else {
  cat("[INFO] redesign iotools not installed in lib; installing latest from CRAN.\n")
}

repos <- getOption("repos")
if (is.null(repos) || !("CRAN" %in% names(repos)) ||
    identical(repos["CRAN"], "@CRAN@") || !nzchar(repos["CRAN"])) {
  repos["CRAN"] <- "https://cloud.r-project.org"
}
options(repos = repos)

ok <- TRUE
tryCatch(
  install.packages("iotools", lib = lib_dir, dependencies = TRUE),
  error = function(e) {
    cat("[WARN] Failed to install/update iotools from CRAN:", conditionMessage(e), "\n")
    ok <<- FALSE
  }
)

updated <- iotools_version_in_lib()
updated_any <- iotools_version_anywhere()

if (!nzchar(updated_any)) {
  cat("[ERROR] iotools is not available after update attempt.\n")
  quit(status = 1)
}

if (!nzchar(updated)) {
  cat("[WARN] iotools not installed in redesign lib; using available iotools from .libPaths().\n")
}

if (ok && nzchar(current) && nzchar(updated) && !identical(current, updated)) {
  cat("[INFO] Updated redesign iotools in lib:", current, "->", updated, "\n")
} else if (ok && !nzchar(current)) {
  if (nzchar(updated)) {
    cat("[INFO] Installed redesign iotools in lib:", updated, "\n")
  } else {
    cat("[INFO] Using available redesign iotools version:", updated_any, "\n")
  }
} else if (ok && nzchar(updated)) {
  cat("[INFO] Using redesign iotools version in lib:", updated, "\n")
} else {
  cat("[INFO] Using available redesign iotools version:", updated_any, "\n")
}

RS
}

# Ensure R + sequenza package
check_cmd Rscript
ensure_sequtils_c_extension "$sequenza_utils_src" "redesign sequenza-utils"
ensure_sequenza_iotools_latest "$r_lib"

bundled_sequenza_core=0
if is_bundled_sequenza_source "$sequenza_src"; then
  bundled_sequenza_core=1
else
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

# sequenza-utils preprocessing (merged-only redesign workflow)
binned_seqz_prefix="$outdir/seqz/${sample_id}.small.seqz"
r_seqz_input="$binned_seqz_prefix"
sequtils_extra_args=()
if [[ "$ignore_nonchr_contigs" -eq 1 ]]; then
  sequtils_extra_args+=(--ignore-nonchr-contigs)
fi

if ! have_all_seqz_partitions "$binned_seqz_prefix"; then
  echo "[INFO] Running sequenza-utils mpile2seqz_binning"
  merged_log="${binned_seqz_prefix}.mpile2seqz_binning.log"
  run_rc=0

  set +e
  run_sequtils \
    -n "$normal_pileup" \
    -t "$tumor_pileup" \
    --reference "$reference" \
    --parallel "$threads" \
    --chromosome-selection "$chromosome_selection" \
    "${sequtils_extra_args[@]}" \
    -w "$bin_width" \
    --gc-window "$bin_width" \
    -o "$binned_seqz_prefix" >"$merged_log" 2>&1
  run_rc=$?
  set -e

  if [[ "$run_rc" -ne 0 && "$threads" -gt 1 ]] && \
    grep -Eq "PermissionError: \[Errno 13\] Permission denied|_multiprocessing\\.SemLock" "$merged_log"; then
    echo "[WARN] mpile2seqz_binning --parallel=${threads} unavailable; retrying with --parallel 1"
    set +e
    run_sequtils \
      -n "$normal_pileup" \
      -t "$tumor_pileup" \
      --reference "$reference" \
      --parallel 1 \
      --chromosome-selection "$chromosome_selection" \
      "${sequtils_extra_args[@]}" \
      -w "$bin_width" \
      --gc-window "$bin_width" \
      -o "$binned_seqz_prefix" >>"$merged_log" 2>&1
    run_rc=$?
    set -e
  fi

  if [[ "$run_rc" -ne 0 ]]; then
    echo "Error: mpile2seqz_binning failed (see log: $merged_log)" >&2
    tail -n 40 "$merged_log" >&2 || true
    exit "$run_rc"
  fi
  assert_all_seqz_partitions "$binned_seqz_prefix" "binned seqz"
  rm -f "$merged_log"
else
  echo "[INFO] Reusing cached binned seqz partitions: ${binned_seqz_prefix}_chrXX"
fi

# sequenza analysis in R
results_dir="$outdir/results"
mkdir -p "$results_dir"

echo "[INFO] Running sequenza in R"
Rscript - "$r_seqz_input" "$sample_id" "$results_dir" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
seqz_file <- args[[1]]
sample_id <- args[[2]]
out_dir <- args[[3]]
options(lifecycle_verbosity = "quiet")
if (!nzchar(Sys.getenv("VROOM_CONNECTION_SIZE"))) {
  Sys.setenv(VROOM_CONNECTION_SIZE = "67108864")
}

suppressPackageStartupMessages(library(sequenza))

seqz_data <- sequenza.extract(seqz_file, verbose = TRUE)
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
