#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_redesign.sh [options]

Run the redesigned pileup-first Sequenza pipeline:
1) consume indexed tumor/normal pileups
2) build chromosome-partitioned binned seqz via sequenza-utils
   mpile2seqz_binning (default; outputs <prefix>_chrXX)
3) run sequenza (R)

Required:
  --normal-pileup FILE   Indexed normal pileup (.gz + .tbi/.csi)
  --tumor-pileup FILE    Indexed tumor pileup (.gz + .tbi/.csi)
  --reference FILE       Reference FASTA (used by merged preprocessing)

Optional:
  --preprocess-mode M    merged|two-step (default: merged)
                         merged: use mpile2seqz_binning
                         two-step: mpile2seqz + seqz_binning (requires --gc-wig)
  --gc-wig FILE          GC wiggle file (only for --preprocess-mode two-step)
  --outdir DIR           Output directory (default: ./sequenza_redesign_run)
  --sample-id ID         Sample prefix (default: tumor_vs_normal)
  --threads N            Parallel workers for preprocessing (default: all CPUs)
  --chromosome-selection MODE
                         Chromosome selection in merged mode when auto-selecting
                         regions: intersection|canonical24 (default: intersection)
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
    --reference reference/Homo_sapiens_assembly38.fasta \
    --sample-id WES_EA_T1_vs_N1 \
    --outdir out_wes_redesign \
    --threads 20
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
original_args=("$@")

# Defaults
outdir="${script_dir}/sequenza_redesign_run"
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
bin_width=50
normal_pileup=""
tumor_pileup=""
reference=""
preprocess_mode="merged"
gc_wig=""
sequenza_src="${script_dir}/sequenza_redesign"
sequenza_utils_src="${script_dir}/sequenza-utils_redesign"
r_lib="${script_dir}/ephemeral_build_testdata/r_libs/run_sequenza_redesign"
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
    --preprocess-mode)
      preprocess_mode="$2"; shift 2 ;;
    --gc-wig)
      gc_wig="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
    --sample-id)
      sample_id="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --chromosome-selection)
      chromosome_selection="$2"; shift 2 ;;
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

if [[ "$preprocess_mode" != "merged" && "$preprocess_mode" != "two-step" ]]; then
  echo "Error: --preprocess-mode must be 'merged' or 'two-step' (got: $preprocess_mode)" >&2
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

detect_pileup_chromosomes() {
  local pileup="$1"
  local -a all=()
  local -a selected=()
  local prefix=""
  local chr
  local entry

  mapfile -t all < <(tabix -l "$pileup" 2>/dev/null || true)
  if [[ "${#all[@]}" -eq 0 ]]; then
    return 1
  fi

  for entry in "${all[@]}"; do
    if [[ "$entry" == "chr1" ]]; then
      prefix="chr"
      break
    fi
  done

  for chr in {1..22} X Y; do
    local name="${prefix}${chr}"
    for entry in "${all[@]}"; do
      if [[ "$entry" == "$name" ]]; then
        selected+=("$name")
        break
      fi
    done
  done

  if [[ "${#selected[@]}" -ge 2 ]]; then
    printf '%s\n' "${selected[@]}"
    return 0
  fi

  # Fallback for non-canonical references.
  printf '%s\n' "${all[@]:0:25}"
}

merge_seqz_parts() {
  local out_seqz="$1"
  shift
  local -a parts=("$@")
  local part

  if [[ "${#parts[@]}" -eq 0 ]]; then
    echo "Error: merge_seqz_parts called without input parts" >&2
    exit 1
  fi

  for part in "${parts[@]}"; do
    check_file "$part"
  done

  {
    gzip -dc "${parts[0]}"
    for part in "${parts[@]:1}"; do
      gzip -dc "$part" | tail -n +2
    done
  } | bgzip -c > "$out_seqz"

  tabix -f -s 1 -b 2 -e 2 -S 1 "$out_seqz"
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
  check_cmd gzip
  count="$(count_gc_wig_canonical_chroms "$gc_file")"
  present="$(list_gc_wig_canonical_chroms "$gc_file" | tr '\n' ' ' | sed 's/[[:space:]]*$//')"
  echo "[INFO] ${label} canonical chromosome count: ${count} (${present})"
  if [[ "$count" -lt "$min_canonical" ]]; then
    echo "Error: suspicious GC wig scope in ${label}: ${count} canonical chromosomes" >&2
    echo "Error: this usually indicates a stale/partial GC wig cache." >&2
    echo "Error: provide a complete GC wig (or rebuild baseline GC wig):" >&2
    echo "  ./run_sequenza_cnv.sh ... --outdir <out>  # rebuilds gc_wig" >&2
    echo "  bash test_redesign_equal.sh --wipe-caches" >&2
    exit 1
  fi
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
if [[ "$preprocess_mode" == "merged" && -z "$reference" ]]; then
  echo "Error: --reference is required for --preprocess-mode merged" >&2
  usage >&2
  exit 1
fi
if [[ "$preprocess_mode" == "two-step" && -z "$gc_wig" ]]; then
  echo "Error: --gc-wig is required for --preprocess-mode two-step" >&2
  usage >&2
  exit 1
fi

check_file "$normal_pileup"
check_file "$tumor_pileup"
if [[ -n "$reference" ]]; then
  check_file "$reference"
fi
if [[ -n "$gc_wig" ]]; then
  check_file "$gc_wig"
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
if [[ ! -f "${sequenza_utils_src}/sequenza/commands.py" ]]; then
  echo "Error: redesign sequenza-utils source not found at ${sequenza_utils_src}" >&2
  exit 1
fi
check_cmd python3

run_sequtils() {
  PYTHONPATH="${sequenza_utils_src}${PYTHONPATH:+:${PYTHONPATH}}" \
    python3 -m sequenza.commands "$@"
}

ensure_sequtils_c_extension() {
  local sequtils_root="$1"
  local label="$2"
  local src_parsers="${sequtils_root}/sequenza/src/parsers.c"
  local src_pileup="${sequtils_root}/sequenza/src/pileup.c"

  if [[ ! -f "$src_parsers" || ! -f "$src_pileup" ]]; then
    echo "[WARN] ${label}: c_pileup sources not found; using Python parser fallback."
    return 0
  fi

  if PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY' >/dev/null 2>&1
import importlib.util
raise SystemExit(0 if importlib.util.find_spec("sequenza.c_pileup") else 1)
PY
  then
    echo "[INFO] ${label}: c_pileup extension already available."
    return 0
  fi

  echo "[INFO] Building ${label} c_pileup extension in-place"
  if ! python3 - "$sequtils_root" <<'PY'
import os
import pathlib
import shlex
import subprocess
import sys
import sysconfig

root = pathlib.Path(sys.argv[1]).resolve()
src_parsers = root / "sequenza" / "src" / "parsers.c"
src_pileup = root / "sequenza" / "src" / "pileup.c"
ext_suffix = sysconfig.get_config_var("EXT_SUFFIX") or ".so"
out_file = root / "sequenza" / ("c_pileup" + ext_suffix)

cc = os.environ.get("CC")
if not cc:
  cc_cfg = (sysconfig.get_config_var("CC") or "cc").strip()
  cc = shlex.split(cc_cfg)[0]

ldshared = sysconfig.get_config_var("LDSHARED")
if ldshared:
  cmd = shlex.split(ldshared)
else:
  cmd = [cc, "-shared"]

include = sysconfig.get_paths().get("include")
platinclude = sysconfig.get_paths().get("platinclude")
if include:
  cmd.append(f"-I{include}")
if platinclude and platinclude != include:
  cmd.append(f"-I{platinclude}")

cflags = (sysconfig.get_config_var("CFLAGS") or "").strip()
if cflags:
  cmd.extend(shlex.split(cflags))

cmd.extend([str(src_parsers), str(src_pileup), "-o", str(out_file)])

libs = " ".join(
  (sysconfig.get_config_var(k) or "").strip()
  for k in ("LDFLAGS", "LIBS", "SYSLIBS")
).strip()
if libs:
  cmd.extend(shlex.split(libs))

subprocess.check_call(cmd)
print(out_file)
PY
  then
    echo "[WARN] ${label}: failed to build c_pileup; using Python parser fallback."
    return 0
  fi

  if PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY' >/dev/null 2>&1
import importlib.util
raise SystemExit(0 if importlib.util.find_spec("sequenza.c_pileup") else 1)
PY
  then
    echo "[INFO] ${label}: c_pileup extension build complete."
  else
    echo "[WARN] ${label}: c_pileup build did not pass import check; using Python parser fallback."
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

sequenza_src_abs="$(cd "$sequenza_src" && pwd)"
sequenza_marker="${r_lib}/.sequenza_source_path"
need_install=0
if ! Rscript -e "quit(status = ifelse(requireNamespace('sequenza', quietly = TRUE), 0, 1))"; then
  need_install=1
elif [[ ! -f "$sequenza_marker" ]] || [[ "$(cat "$sequenza_marker")" != "$sequenza_src_abs" ]]; then
  need_install=1
elif find "$sequenza_src" -type f \( -name '*.R' -o -name 'DESCRIPTION' -o -name 'NAMESPACE' \) -newer "$sequenza_marker" | grep -q .; then
  need_install=1
fi

if [[ "$need_install" -eq 1 ]]; then
  echo "[INFO] Installing sequenza from redesign source: ${sequenza_src_abs}"
  R CMD INSTALL --library="$r_lib" "$sequenza_src"
  printf '%s\n' "$sequenza_src_abs" > "$sequenza_marker"
else
  echo "[INFO] Reusing cached sequenza install from redesign source: ${sequenza_src_abs}"
fi

check_cmd tabix
check_cmd bgzip
check_cmd gzip
if [[ "$preprocess_mode" == "two-step" ]]; then
  assert_gc_wig_scope_ok "$gc_wig" "GC wiggle"
elif [[ -n "$gc_wig" ]]; then
  echo "[INFO] Ignoring --gc-wig in merged mode; GC is generated from --reference."
fi

# sequenza-utils preprocessing
raw_seqz="$outdir/seqz/${sample_id}.seqz.gz"
binned_seqz_gz="$outdir/seqz/${sample_id}.small.seqz.gz"
binned_seqz_prefix="$outdir/seqz/${sample_id}.small.seqz"
binned_created=0
r_seqz_input=""

if [[ "$preprocess_mode" == "merged" ]]; then
  if ! have_all_seqz_partitions "$binned_seqz_prefix"; then
    echo "[INFO] Running sequenza-utils mpile2seqz_binning (merged mode)"
    merged_log="${binned_seqz_prefix}.mpile2seqz_binning.log"
    run_rc=0

    set +e
    run_sequtils mpile2seqz_binning \
      -n "$normal_pileup" \
      -t "$tumor_pileup" \
      --reference "$reference" \
      --parallel "$threads" \
      --chromosome-selection "$chromosome_selection" \
      -w "$bin_width" \
      --gc-window "$bin_width" \
      -o "$binned_seqz_prefix" >"$merged_log" 2>&1
    run_rc=$?
    set -e

    if [[ "$run_rc" -ne 0 && "$threads" -gt 1 ]] && \
      grep -Eq "PermissionError: \[Errno 13\] Permission denied|_multiprocessing\\.SemLock" "$merged_log"; then
      echo "[WARN] mpile2seqz_binning --parallel=${threads} unavailable; retrying with --parallel 1"
      set +e
      run_sequtils mpile2seqz_binning \
        -n "$normal_pileup" \
        -t "$tumor_pileup" \
        --reference "$reference" \
        --parallel 1 \
        --chromosome-selection "$chromosome_selection" \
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
    binned_created=1
  else
    echo "[INFO] Reusing cached binned seqz partitions: ${binned_seqz_prefix}_chrXX"
  fi
  r_seqz_input="$binned_seqz_prefix"
else
  if [[ ! -s "$raw_seqz" ]]; then
    if [[ "$threads" -gt 1 ]]; then
      mapfile -t mpile2seqz_chromosomes < <(detect_pileup_chromosomes "$normal_pileup")
      if [[ "${#mpile2seqz_chromosomes[@]}" -ge 2 ]]; then
        parallel_prefix="$outdir/seqz/${sample_id}.parallel.seqz.gz"
        part_prefix="${parallel_prefix%.seqz.gz}"
        part_files=()
        parts_missing=0

        for chr in "${mpile2seqz_chromosomes[@]}"; do
          safe_chr="${chr//:/_}"
          safe_chr="${safe_chr//-/_}"
          part_files+=("${part_prefix}_${safe_chr}.seqz.gz")
        done

        for part in "${part_files[@]}"; do
          if [[ ! -s "$part" ]]; then
            parts_missing=1
            break
          fi
        done

        if [[ "$parts_missing" -eq 1 ]]; then
          echo "[INFO] Running sequenza-utils mpile2seqz in parallel (${threads} workers)"
          if run_sequtils mpile2seqz \
            -n "$normal_pileup" \
            -t "$tumor_pileup" \
            -gc "$gc_wig" \
            --parallel "$threads" \
            -C "${mpile2seqz_chromosomes[@]}" \
            -o "$parallel_prefix"; then
            echo "[INFO] Merging chromosome-level seqz outputs -> $raw_seqz"
            merge_seqz_parts "$raw_seqz" "${part_files[@]}"
          else
            echo "[WARN] Parallel mpile2seqz failed; falling back to serial mode"
            echo "[INFO] Running sequenza-utils mpile2seqz"
            run_sequtils mpile2seqz \
              -n "$normal_pileup" \
              -t "$tumor_pileup" \
              -gc "$gc_wig" \
              -o "$raw_seqz"
          fi
        else
          echo "[INFO] Reusing cached chromosome-level mpile2seqz outputs"
          echo "[INFO] Merging chromosome-level seqz outputs -> $raw_seqz"
          merge_seqz_parts "$raw_seqz" "${part_files[@]}"
        fi
      else
        echo "[WARN] Could not detect >=2 chromosomes for parallel mpile2seqz; falling back to serial mode"
        echo "[INFO] Running sequenza-utils mpile2seqz"
        run_sequtils mpile2seqz \
          -n "$normal_pileup" \
          -t "$tumor_pileup" \
          -gc "$gc_wig" \
          -o "$raw_seqz"
      fi
    else
      echo "[INFO] Running sequenza-utils mpile2seqz"
      run_sequtils mpile2seqz \
        -n "$normal_pileup" \
        -t "$tumor_pileup" \
        -gc "$gc_wig" \
        -o "$raw_seqz"
    fi
  else
    echo "[INFO] Reusing cached raw seqz: $raw_seqz"
  fi

  if [[ ! -s "$binned_seqz_gz" ]]; then
    echo "[INFO] Running sequenza-utils seqz_binning"
    run_sequtils seqz_binning --seqz "$raw_seqz" -w "$bin_width" -o "$binned_seqz_gz"
    binned_created=1
  else
    echo "[INFO] Reusing cached binned seqz: $binned_seqz_gz"
  fi

  # seqz_binning creates tabix index for .gz outputs, but sequenza 3.0.0 can
  # crash via seqminer when binned seqz has an index. Remove only if generated
  # in this run; otherwise fail fast on stale cached indexes.
  if [[ "$binned_created" -eq 1 ]]; then
    rm -f "${binned_seqz_gz}.tbi" "${binned_seqz_gz}.csi"
  elif [[ -f "${binned_seqz_gz}.tbi" || -f "${binned_seqz_gz}.csi" ]]; then
    echo "Error: found cached binned seqz index: ${binned_seqz_gz}.tbi/.csi" >&2
    echo "Error: remove binned seqz indexes or wipe caches before running:" >&2
    echo "  rm -f '${binned_seqz_gz}.tbi' '${binned_seqz_gz}.csi'" >&2
    echo "  bash test_redesign_equal.sh --wipe-caches" >&2
    exit 1
  fi

  # sequenza 3.0.0 can fail on readr/vroom when reading gzipped binned seqz
  # with large skip offsets. Use a plain-text binned seqz for the R stage.
  r_seqz_input="$binned_seqz_gz"
  if [[ "$binned_seqz_gz" == *.gz ]]; then
    plain_binned_seqz="${binned_seqz_gz%.gz}"
    if [[ ! -s "$plain_binned_seqz" || "$binned_seqz_gz" -nt "$plain_binned_seqz" ]]; then
      echo "[INFO] Preparing plain-text binned seqz for R: $plain_binned_seqz"
      gzip -dc "$binned_seqz_gz" > "$plain_binned_seqz"
    else
      echo "[INFO] Reusing plain-text binned seqz for R: $plain_binned_seqz"
    fi
    r_seqz_input="$plain_binned_seqz"
  else
    r_seqz_input="$binned_seqz_gz"
  fi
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
