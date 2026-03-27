#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  compute_pileup.sh [options]

Build an indexed bgzipped mpileup from a BAM by running per-chromosome
`samtools mpileup` jobs in parallel and merging the results in chromosome order.

Required:
  --bam FILE           Input BAM (requires FILE.bai)
  --reference FILE     Reference FASTA (requires FILE.fai)
  --output FILE        Output pileup (.gz)

Optional:
  --threads N          Chromosome jobs to run in parallel (default: all CPUs)
  --chromosome NAME    Restrict to one chromosome/contig; repeatable
  --force              Rebuild even if output and index already exist
  --samtools BIN       samtools binary (default: samtools)
  --bgzip BIN          bgzip binary (default: bgzip)
  --tabix BIN          tabix binary (default: tabix)
  -h, --help           Show this help

Notes:
  - The output is bgzip-compressed and tabix-indexed.
  - This script reads BAM/index/reference only; it does not create BAM indexes.
USAGE
}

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

sanitize_name() {
  local s="$1"
  s="${s//\//_}"
  s="${s//:/_}"
  s="${s// /_}"
  printf '%s\n' "$s"
}

bam=""
reference=""
output=""
threads="$(detect_default_threads)"
force=0
samtools_bin="samtools"
bgzip_bin="bgzip"
tabix_bin="tabix"
declare -a chromosomes=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bam)
      bam="$2"; shift 2 ;;
    --reference)
      reference="$2"; shift 2 ;;
    --output)
      output="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --chromosome)
      chromosomes+=("$2"); shift 2 ;;
    --force)
      force=1; shift ;;
    --samtools)
      samtools_bin="$2"; shift 2 ;;
    --bgzip)
      bgzip_bin="$2"; shift 2 ;;
    --tabix)
      tabix_bin="$2"; shift 2 ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

if [[ -z "$bam" || -z "$reference" || -z "$output" ]]; then
  echo "Error: --bam, --reference, and --output are required" >&2
  usage >&2
  exit 1
fi

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
  exit 1
fi

if [[ "$output" != *.gz ]]; then
  echo "Error: --output must end in .gz for bgzip/tabix indexing (got: $output)" >&2
  exit 1
fi

check_cmd "$samtools_bin"
check_cmd "$bgzip_bin"
check_cmd "$tabix_bin"

check_file "$bam"
check_file "${bam}.bai"
check_file "$reference"
check_file "${reference}.fai"

if [[ "$force" -eq 0 && -s "$output" ]] && has_index "$output"; then
  echo "[INFO] Reusing cached pileup: $output"
  exit 0
fi

if [[ "${#chromosomes[@]}" -eq 0 ]]; then
  mapfile -t chromosomes < <(
    "$samtools_bin" view -H "$bam" \
      | awk -F '\t' '
          $1 == "@SQ" {
            for (i = 1; i <= NF; i++) {
              if ($i ~ /^SN:/) {
                sub(/^SN:/, "", $i)
                print $i
              }
            }
          }
        '
  )
fi

if [[ "${#chromosomes[@]}" -eq 0 ]]; then
  echo "Error: no chromosomes/contigs resolved from BAM header: $bam" >&2
  exit 1
fi

mkdir -p "$(dirname "$output")"
tmp_parent="$(dirname "$output")"
tmp_dir="$(mktemp -d "${tmp_parent}/.$(basename "$output").parts.XXXXXX")"
cleanup() {
  rm -rf "$tmp_dir"
}
trap cleanup EXIT

declare -a part_files=()
declare -a batch_pids=()

run_one_chromosome() {
  local chrom="$1"
  local part="$2"
  "$samtools_bin" mpileup \
    --input-fmt-option "nthreads=1" \
    -r "$chrom" \
    -f "$reference" \
    -q 20 \
    -Q 20 \
    "$bam" \
    | "$bgzip_bin" -@ 1 -l 0 -c > "$part"
}

wait_batch() {
  local pid
  local fail=0
  for pid in "${batch_pids[@]}"; do
    if ! wait "$pid"; then
      fail=1
    fi
  done
  batch_pids=()
  return "$fail"
}

echo "[INFO] Building pileup by chromosome: $output (chromosomes=${#chromosomes[@]}, threads=${threads})"
for i in "${!chromosomes[@]}"; do
  chrom="${chromosomes[$i]}"
  safe_name="$(sanitize_name "$chrom")"
  printf -v part "%s/%04d_%s.pileup.gz" "$tmp_dir" "$i" "$safe_name"
  part_files+=("$part")
  echo "[INFO] Pileup chunk: ${chrom} -> ${part}"
  run_one_chromosome "$chrom" "$part" &
  batch_pids+=("$!")
  if [[ "${#batch_pids[@]}" -ge "$threads" ]]; then
    if ! wait_batch; then
      echo "Error: one or more chromosome pileup jobs failed" >&2
      exit 1
    fi
  fi
done

if [[ "${#batch_pids[@]}" -gt 0 ]]; then
  if ! wait_batch; then
    echo "Error: one or more chromosome pileup jobs failed" >&2
    exit 1
  fi
fi

tmp_output="${output}.tmp"
tmp_index_tbi="${tmp_output}.tbi"
tmp_index_csi="${tmp_output}.csi"
rm -f "$tmp_output" "$tmp_index_tbi" "$tmp_index_csi"

echo "[INFO] Merging chromosome pileups -> $output"
cat "${part_files[@]}" > "$tmp_output"
"$tabix_bin" -f -s 1 -b 2 -e 2 "$tmp_output"

mv -f "$tmp_output" "$output"
if [[ -f "${tmp_output}.tbi" ]]; then
  mv -f "${tmp_output}.tbi" "${output}.tbi"
fi
if [[ -f "${tmp_output}.csi" ]]; then
  mv -f "${tmp_output}.csi" "${output}.csi"
fi

echo "[INFO] Pileup complete: $output"
