#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_cnv.sh [options]

Run a tumor-normal WES CNV pipeline:
1) (optional) align FASTQs to BAM with bwa+samtools
2) build GC wiggle + seqz with sequenza-utils
3) run sequenza (R) to call copy-number segments

Inputs (choose one mode):
  FASTQ mode (default):
    --tumor-r1 FILE --tumor-r2 FILE
    --normal-r1 FILE --normal-r2 FILE
  BAM mode:
    --tumor-bam FILE --normal-bam FILE

Required:
  --reference FILE     Reference FASTA

Optional:
  --outdir DIR         Output directory (default: ./ephemeral_build_testdata/sequenza_run)
  --sample-id ID       Sample prefix (default: tumor_vs_normal)
  --threads N          Threads for alignment and bam2seqz parallelism (default: 8)
  --bin-width N        seqz binning window (default: 50)
  --r-lib DIR          R library dir (default: ./ephemeral_build_testdata/r_libs/run_sequenza_cnv)
  --memory-max SIZE    systemd MemoryMax (default: 100G)
  --memory-swap-max N  systemd MemorySwapMax (default: 0)
  --no-systemd-limit   Disable systemd-run resource limiting
  -h, --help           Show this help

Example (FASTQ mode):
  ./run_sequenza_cnv.sh \
    --tumor-r1 ephemeral_build_testdata/seqc_wes_data/WES_EA_T_1_R1.fastq.gz \
    --tumor-r2 ephemeral_build_testdata/seqc_wes_data/WES_EA_T_1_R2.fastq.gz \
    --normal-r1 ephemeral_build_testdata/seqc_wes_data/WES_EA_N_1_R1.fastq.gz \
    --normal-r2 ephemeral_build_testdata/seqc_wes_data/WES_EA_N_1_R2.fastq.gz \
    --reference ephemeral_build_testdata/reference/Homo_sapiens_assembly38.fasta \
    --sample-id WES_EA_T1_vs_N1 --outdir ephemeral_build_testdata/out_wes --threads 8

Example (BAM mode):
  ./run_sequenza_cnv.sh \
    --tumor-bam ephemeral_build_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam \
    --normal-bam ephemeral_build_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam \
    --reference ephemeral_build_testdata/reference/Homo_sapiens_assembly38.fasta \
    --sample-id WES_EA_T1_vs_N1 --outdir ephemeral_build_testdata/out_wes
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
original_args=("$@")

# Defaults
data_root="${script_dir}/ephemeral_build_testdata"
outdir="${data_root}/sequenza_run"
sample_id="tumor_vs_normal"
threads=8
bin_width=50
reference=""
r_lib="${data_root}/r_libs/run_sequenza_cnv"
old_iotools_pin="0.3-2"
memory_max="100G"
memory_swap_max="0"
enable_systemd_limit=1
vroom_connection_size="${VROOM_CONNECTION_SIZE:-67108864}"

tumor_r1=""
tumor_r2=""
normal_r1=""
normal_r2=""
tumor_bam=""
normal_bam=""

# Parse args
while [[ $# -gt 0 ]]; do
  case "$1" in
    --tumor-r1)
      tumor_r1="$2"; shift 2 ;;
    --tumor-r2)
      tumor_r2="$2"; shift 2 ;;
    --normal-r1)
      normal_r1="$2"; shift 2 ;;
    --normal-r2)
      normal_r2="$2"; shift 2 ;;
    --tumor-bam)
      tumor_bam="$2"; shift 2 ;;
    --normal-bam)
      normal_bam="$2"; shift 2 ;;
    --reference)
      reference="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
    --sample-id)
      sample_id="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --bin-width)
      bin_width="$2"; shift 2 ;;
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

detect_bam2seqz_chromosomes() {
  local fai="$1"
  local prefix=""
  local -a selected=()
  local chr

  if awk '$1=="chr1"{found=1} END{exit(found ? 0 : 1)}' "$fai"; then
    prefix="chr"
  fi

  for chr in {1..22} X Y; do
    if awk -v name="${prefix}${chr}" '$1==name{found=1} END{exit(found ? 0 : 1)}' "$fai"; then
      selected+=("${prefix}${chr}")
    fi
  done

  if [[ "${#selected[@]}" -ge 2 ]]; then
    printf '%s\n' "${selected[@]}"
    return
  fi

  # Fallback for non-canonical references: use up to 25 contigs from FASTA index.
  awk 'NR<=25 {print $1}' "$fai"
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
    echo "Error: remove GC wig and rerun (or wipe caches in test script):" >&2
    echo "  rm -f '$gc_file'" >&2
    echo "  bash test_redesign_equal.sh --wipe-caches" >&2
    exit 1
  fi
}

# Re-run the full script under systemd with memory limits.
# Use an env flag to prevent recursive systemd-run calls.
if [[ "$enable_systemd_limit" -eq 1 && "${SEQUENZA_IN_SYSTEMD:-0}" != "1" ]]; then
  check_cmd systemd-run
  unit_safe="$(echo "${sample_id}" | tr -cs 'A-Za-z0-9_.-' '_')"
  unit_name="sequenza-cnv-${unit_safe}-$(date +%s)"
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

if [[ -z "$reference" ]]; then
  echo "Error: --reference is required" >&2
  usage >&2
  exit 1
fi
check_file "$reference"

mkdir -p "$r_lib"
export R_LIBS_USER="$r_lib"
if [[ -n "${R_LIBS:-}" ]]; then
  export R_LIBS="${r_lib}:${R_LIBS}"
else
  export R_LIBS="${r_lib}"
fi
export VROOM_CONNECTION_SIZE="${vroom_connection_size}"

# Validate mode
fastq_mode=0
bam_mode=0
if [[ -n "$tumor_bam" || -n "$normal_bam" ]]; then
  if [[ -z "$tumor_bam" || -z "$normal_bam" ]]; then
    echo "Error: provide both --tumor-bam and --normal-bam" >&2
    exit 1
  fi
  bam_mode=1
fi

if [[ -n "$tumor_r1" || -n "$tumor_r2" || -n "$normal_r1" || -n "$normal_r2" ]]; then
  if [[ -z "$tumor_r1" || -z "$tumor_r2" || -z "$normal_r1" || -z "$normal_r2" ]]; then
    echo "Error: provide all four FASTQ inputs in FASTQ mode" >&2
    exit 1
  fi
  fastq_mode=1
fi

if [[ "$bam_mode" -eq 0 && "$fastq_mode" -eq 0 ]]; then
  echo "Error: provide either FASTQ inputs or BAM inputs" >&2
  usage >&2
  exit 1
fi

if [[ "$bam_mode" -eq 1 && "$fastq_mode" -eq 1 ]]; then
  echo "Error: provide either FASTQ mode or BAM mode, not both" >&2
  exit 1
fi

mkdir -p "$outdir" "$outdir/align" "$outdir/seqz" "$outdir/results"

# sequenza-utils wrapper
sequtils_mode=""
if command -v sequenza-utils >/dev/null 2>&1; then
  sequtils_mode="cli"
elif [[ -f "${script_dir}/sequenza-utils/sequenza/commands.py" ]]; then
  check_cmd python3
  sequtils_mode="module"
else
  echo "Error: sequenza-utils not found in PATH and local repo not found at ${script_dir}/sequenza-utils" >&2
  exit 1
fi

run_sequtils() {
  if [[ "$sequtils_mode" == "cli" ]]; then
    sequenza-utils "$@"
  else
    PYTHONPATH="${script_dir}/sequenza-utils${PYTHONPATH:+:${PYTHONPATH}}" \
      python3 -m sequenza.commands "$@"
  fi
}

ensure_sequtils_c_extension() {
  local sequtils_root="$1"
  local label="$2"
  local src_parsers="${sequtils_root}/sequenza/src/parsers.c"
  local src_pileup="${sequtils_root}/sequenza/src/pileup.c"
  local disable_marker="${sequtils_root}/sequenza/.c_pileup_disabled"
  local ext_path=""

  if [[ -f "$disable_marker" ]]; then
    echo "[WARN] ${label}: c_pileup previously marked unstable; using Python parser fallback."
    return 0
  fi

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
  else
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
      return 0
    fi
  fi

  # Runtime smoke check to catch ABI/runtime crashes (e.g. segfault in acgt).
  if PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY' >/dev/null 2>&1
from sequenza import c_pileup

normal = ('T\t29\t,C.C,c,C,c,,,c,cCccC,c,,c,c,,\tBB/'
          '<FFFBFFFFFFBFFFF/7/7FBFFFF')
tumor = ('T\t46\tc$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg'
         '\t/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
n = normal.split('\t')
t = tumor.split('\t')
c_pileup.acgt(pileup=n[2], quality=n[3], depth=int(n[1]), reference=n[0])
c_pileup.acgt(pileup=t[2], quality=t[3], depth=int(t[1]), reference=t[0])
PY
  then
    echo "[INFO] ${label}: c_pileup runtime smoke check passed."
    return 0
  fi

  ext_path="$(PYTHONPATH="${sequtils_root}${PYTHONPATH:+:${PYTHONPATH}}" python3 - <<'PY'
import importlib.util
spec = importlib.util.find_spec("sequenza.c_pileup")
print(spec.origin if spec and spec.origin else "")
PY
)"
  if [[ -n "$ext_path" && -f "$ext_path" ]]; then
    mv -f "$ext_path" "${ext_path}.disabled"
    echo "[WARN] ${label}: disabled unstable c_pileup extension: ${ext_path}"
  fi
  touch "$disable_marker"
  echo "[WARN] ${label}: using Python parser fallback (remove ${disable_marker} to retry c_pileup)."
  return 0
}

ensure_old_iotools_pin() {
  local lib_dir="$1"
  local pinned_version="$2"

  R_LIBS_USER="$lib_dir" R_LIBS="$lib_dir" R_LIBS_SITE="" \
    Rscript --vanilla - "$lib_dir" "$pinned_version" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
lib_dir <- args[[1]]
pinned_version <- ifelse(length(args) >= 2, args[[2]], "0.3-2")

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
  identical(normalize_version(cur), normalize_version(pinned_version))
}

if (iotools_is_pinned_ok()) {
  cat("[INFO] old-sequenza iotools pin already satisfied:", as.character(utils::packageVersion("iotools")), "\n")
  quit(status = 0)
}

cat("[INFO] Pinning old-sequenza dependency iotools to", pinned_version, "\n")
urls <- c(
  sprintf("https://cran.r-project.org/src/contrib/Archive/iotools/iotools_%s.tar.gz", pinned_version),
  sprintf("https://cloud.r-project.org/src/contrib/Archive/iotools/iotools_%s.tar.gz", pinned_version)
)

ok <- FALSE
for (u in urls) {
  attempt_ok <- TRUE
  tryCatch(
    install.packages(u, repos = NULL, type = "source", lib = lib_dir),
    error = function(e) attempt_ok <<- FALSE
  )
  if (attempt_ok && iotools_is_pinned_ok()) {
    ok <- TRUE
    break
  }
}

if (!ok) {
  cat("[ERROR] Failed to install pinned iotools", pinned_version, "for old sequenza.\n")
  quit(status = 1)
}

cat("[INFO] Installed pinned iotools:", as.character(utils::packageVersion("iotools")), "\n")
RS
}

# Ensure R + sequenza package
check_cmd Rscript
if [[ "$sequtils_mode" == "module" ]]; then
  ensure_sequtils_c_extension "${script_dir}/sequenza-utils" "local sequenza-utils"
else
  echo "[INFO] sequenza-utils CLI detected; skipping local c_pileup build."
fi
ensure_old_iotools_pin "$r_lib" "$old_iotools_pin"
if ! Rscript -e "quit(status = ifelse(requireNamespace('sequenza', quietly = TRUE), 0, 1))"; then
  if [[ -d "${script_dir}/sequenza" ]]; then
    echo "sequenza R package is not installed. Attempting local install from ${script_dir}/sequenza ..."
    R CMD INSTALL --library="$r_lib" "${script_dir}/sequenza"
  else
    echo "Error: R package 'sequenza' not installed and local source not found." >&2
    exit 1
  fi
fi

# Build reference indexes if needed
check_cmd samtools
if [[ "$fastq_mode" -eq 1 ]]; then
  check_cmd bwa
fi

if [[ "$fastq_mode" -eq 1 ]]; then
  if [[ ! -f "${reference}.bwt" || ! -f "${reference}.sa" ]]; then
    echo "[INFO] Building bwa index for reference"
    bwa index "$reference"
  fi
fi

if [[ ! -f "${reference}.fai" ]]; then
  echo "[INFO] Building samtools FASTA index"
  samtools faidx "$reference"
fi

# Resolve BAMs
if [[ "$fastq_mode" -eq 1 ]]; then
  check_file "$tumor_r1"
  check_file "$tumor_r2"
  check_file "$normal_r1"
  check_file "$normal_r2"

  tumor_bam="$outdir/align/${sample_id}.tumor.sorted.bam"
  normal_bam="$outdir/align/${sample_id}.normal.sorted.bam"

  echo "[INFO] Aligning tumor FASTQs -> $tumor_bam"
  bwa mem -t "$threads" \
    -R "@RG\\tID:${sample_id}_tumor\\tSM:${sample_id}_tumor\\tPL:ILLUMINA" \
    "$reference" "$tumor_r1" "$tumor_r2" \
    | samtools sort -@ "$threads" -o "$tumor_bam" -
  samtools index -@ "$threads" "$tumor_bam"

  echo "[INFO] Aligning normal FASTQs -> $normal_bam"
  bwa mem -t "$threads" \
    -R "@RG\\tID:${sample_id}_normal\\tSM:${sample_id}_normal\\tPL:ILLUMINA" \
    "$reference" "$normal_r1" "$normal_r2" \
    | samtools sort -@ "$threads" -o "$normal_bam" -
  samtools index -@ "$threads" "$normal_bam"
else
  check_file "$tumor_bam"
  check_file "$normal_bam"
  if [[ ! -f "${tumor_bam}.bai" ]]; then
    samtools index -@ "$threads" "$tumor_bam"
  fi
  if [[ ! -f "${normal_bam}.bai" ]]; then
    samtools index -@ "$threads" "$normal_bam"
  fi
fi

# sequenza-utils preprocessing
gc_wig="$outdir/seqz/$(basename "$reference").gc${bin_width}.wig.gz"
raw_seqz="$outdir/seqz/${sample_id}.seqz.gz"
binned_seqz="$outdir/seqz/${sample_id}.small.seqz.gz"

if [[ ! -s "$gc_wig" ]]; then
  echo "[INFO] Building GC wiggle: $gc_wig"
  run_sequtils gc_wiggle -w "$bin_width" --fasta "$reference" -o "$gc_wig"
else
  echo "[INFO] Reusing cached GC wiggle: $gc_wig"
fi
assert_gc_wig_scope_ok "$gc_wig" "GC wiggle"

if [[ ! -s "$raw_seqz" ]]; then
  if [[ "$threads" -gt 1 ]]; then
    mapfile -t bam2seqz_chromosomes < <(detect_bam2seqz_chromosomes "${reference}.fai")
    if [[ "${#bam2seqz_chromosomes[@]}" -ge 2 ]]; then
      check_cmd bgzip
      check_cmd tabix
      parallel_prefix="$outdir/seqz/${sample_id}.parallel.seqz.gz"
      part_prefix="${parallel_prefix%.seqz.gz}"
      part_files=()
      parts_missing=0

      for chr in "${bam2seqz_chromosomes[@]}"; do
        part_files+=("${part_prefix}_${chr}.seqz.gz")
      done

      for part in "${part_files[@]}"; do
        if [[ ! -s "$part" ]]; then
          parts_missing=1
          break
        fi
      done

      if [[ "$parts_missing" -eq 1 ]]; then
        echo "[INFO] Running sequenza-utils bam2seqz in parallel (${threads} workers)"
        if run_sequtils bam2seqz \
          -n "$normal_bam" \
          -t "$tumor_bam" \
          --fasta "$reference" \
          -gc "$gc_wig" \
          --parallel "$threads" \
          -C "${bam2seqz_chromosomes[@]}" \
          -o "$parallel_prefix"; then
          echo "[INFO] Merging chromosome-level seqz outputs -> $raw_seqz"
          merge_seqz_parts "$raw_seqz" "${part_files[@]}"
        else
          echo "[WARN] Parallel bam2seqz failed; falling back to serial mode"
          echo "[INFO] Running sequenza-utils bam2seqz"
          run_sequtils bam2seqz \
            -n "$normal_bam" \
            -t "$tumor_bam" \
            --fasta "$reference" \
            -gc "$gc_wig" \
            -o "$raw_seqz"
        fi
      else
        echo "[INFO] Reusing cached chromosome-level bam2seqz outputs"
        echo "[INFO] Merging chromosome-level seqz outputs -> $raw_seqz"
        merge_seqz_parts "$raw_seqz" "${part_files[@]}"
      fi
    else
      echo "[WARN] Could not detect >=2 chromosomes for parallel bam2seqz; falling back to serial mode"
      echo "[INFO] Running sequenza-utils bam2seqz"
      run_sequtils bam2seqz \
        -n "$normal_bam" \
        -t "$tumor_bam" \
        --fasta "$reference" \
        -gc "$gc_wig" \
        -o "$raw_seqz"
    fi
  else
    echo "[INFO] Running sequenza-utils bam2seqz"
    run_sequtils bam2seqz \
      -n "$normal_bam" \
      -t "$tumor_bam" \
      --fasta "$reference" \
      -gc "$gc_wig" \
      -o "$raw_seqz"
  fi
else
  echo "[INFO] Reusing cached raw seqz: $raw_seqz"
fi

binned_created=0
if [[ ! -s "$binned_seqz" ]]; then
  echo "[INFO] Running sequenza-utils seqz_binning"
  run_sequtils seqz_binning --seqz "$raw_seqz" -w "$bin_width" -o "$binned_seqz"
  binned_created=1
else
  echo "[INFO] Reusing cached binned seqz: $binned_seqz"
fi

# seqz_binning creates tabix index for .gz outputs, but sequenza 3.0.0 can
# crash via seqminer when binned seqz has an index. Remove only if generated
# in this run; otherwise fail fast on stale cached indexes.
if [[ "$binned_created" -eq 1 ]]; then
  rm -f "${binned_seqz}.tbi" "${binned_seqz}.csi"
elif [[ -f "${binned_seqz}.tbi" || -f "${binned_seqz}.csi" ]]; then
  echo "Error: found cached binned seqz index: ${binned_seqz}.tbi/.csi" >&2
  echo "Error: remove binned seqz indexes or wipe caches before running:" >&2
  echo "  rm -f '${binned_seqz}.tbi' '${binned_seqz}.csi'" >&2
  echo "  bash test_redesign_equal.sh --wipe-caches" >&2
  exit 1
fi

# sequenza 3.0.0 can fail on readr/vroom when reading gzipped binned seqz
# with large skip offsets. Use a plain-text binned seqz for the R stage.
r_seqz_input="$binned_seqz"
if [[ "$binned_seqz" == *.gz ]]; then
  check_cmd gzip
  plain_binned_seqz="${binned_seqz%.gz}"
  if [[ ! -s "$plain_binned_seqz" || "$binned_seqz" -nt "$plain_binned_seqz" ]]; then
    echo "[INFO] Preparing plain-text binned seqz for R: $plain_binned_seqz"
    gzip -dc "$binned_seqz" > "$plain_binned_seqz"
  else
    echo "[INFO] Reusing plain-text binned seqz for R: $plain_binned_seqz"
  fi
  r_seqz_input="$plain_binned_seqz"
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
[OK] Pipeline complete.
- Segments/CNV calls: ${segments_file}
- Mutation table:     ${mutations_file}
- Full result folder: ${results_dir}
DONE
