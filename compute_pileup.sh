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
  --min-free-gb N      Required free disk reserve on the output filesystem.
                       Checked before writing and before merge (default: 20)
  --memory-max SIZE    Process-tree memory budget where supported
                       (default: 64G)
  --memory-swap-max N  Swap budget where supported (default: 0)
  --no-memory-limit    Disable memory limiting
  -h, --help           Show this help

Notes:
  - The output is bgzip-compressed and tabix-indexed.
  - This script reads BAM/index/reference only; it does not create BAM indexes.
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
script_path="${script_dir}/$(basename "${BASH_SOURCE[0]}")"
original_args=("$@")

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

  available_kb="$(available_kb_for_path "$path")"
  required_kb=$((min_gb * 1024 * 1024))
  if [[ "$available_kb" -lt "$required_kb" ]]; then
    echo "Error: insufficient free disk before ${label}" >&2
    echo "Error: available=$((available_kb / 1024 / 1024))G required_reserve=${min_gb}G path=$path" >&2
    exit 1
  fi
}

require_free_space_for_merge() {
  local path="$1"
  local parts_dir="$2"
  local min_gb="$3"
  local available_kb
  local parts_kb
  local required_kb

  if [[ "$min_gb" -eq 0 ]]; then
    return
  fi

  available_kb="$(available_kb_for_path "$path")"
  parts_kb="$(du -sk "$parts_dir" | awk '{print $1}')"
  required_kb=$((parts_kb + min_gb * 1024 * 1024))
  if [[ "$available_kb" -lt "$required_kb" ]]; then
    echo "Error: insufficient free disk to merge pileup parts" >&2
    echo "Error: available=$((available_kb / 1024 / 1024))G parts=$((parts_kb / 1024 / 1024))G required_reserve=${min_gb}G path=$path" >&2
    echo "Error: stopping before creating a duplicate merged pileup that could fill the filesystem" >&2
    exit 1
  fi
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
min_free_gb=20
memory_max="64G"
memory_swap_max="0"
enable_memory_limit=1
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
    --min-free-gb)
      min_free_gb="$2"; shift 2 ;;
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

if [[ -z "$bam" || -z "$reference" || -z "$output" ]]; then
  echo "Error: --bam, --reference, and --output are required" >&2
  usage >&2
  exit 1
fi

if [[ "$enable_memory_limit" -eq 1 && "${SEQUENZA_MEMORY_LIMITED:-0}" != "1" ]]; then
  check_file "${script_dir}/scripts/run_with_memory_limit.sh"
  exec "${script_dir}/scripts/run_with_memory_limit.sh" \
    --memory-max "$memory_max" \
    --memory-swap-max "$memory_swap_max" \
    --label "sequenza-compute-pileup" \
    -- "$script_path" "${original_args[@]}"
fi

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
  exit 1
fi

if [[ "$output" != *.gz ]]; then
  echo "Error: --output must end in .gz for bgzip/tabix indexing (got: $output)" >&2
  exit 1
fi

if ! [[ "$min_free_gb" =~ ^[0-9]+$ ]]; then
  echo "Error: --min-free-gb must be an integer >= 0 (got: $min_free_gb)" >&2
  exit 1
fi

check_cmd "$samtools_bin"
check_cmd "$bgzip_bin"
check_cmd "$tabix_bin"

check_file "$bam"
check_file "${bam}.bai"
check_file "$reference"
check_file "${reference}.fai"

mkdir -p "$(dirname "$output")"
tmp_parent="$(dirname "$output")"
output_base="$(basename "$output")"

echo "[INFO] Removing stale temporary pileup parts for: $output"
find "$tmp_parent" -maxdepth 1 -type d -name ".${output_base}.parts.*" -prune -exec rm -rf {} +

if [[ "$force" -eq 0 && -s "$output" ]] && has_index "$output"; then
  echo "[INFO] Reusing cached pileup: $output"
  exit 0
fi

if [[ "$force" -eq 1 ]]; then
  echo "[INFO] Removing stale pileup output for forced rebuild: $output"
  rm -f "$output" "${output}.tbi" "${output}.csi" "${output}.tmp" "${output}.tmp.tbi" "${output}.tmp.csi"
fi

require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"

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

tmp_dir="$(mktemp -d "${tmp_parent}/.$(basename "$output").parts.XXXXXX")"
cleanup() {
  if [[ -n "${tmp_dir:-}" && -d "$tmp_dir" ]]; then
    rm -rf "$tmp_dir"
  fi
}
trap cleanup EXIT
trap 'cleanup; exit 130' INT
trap 'cleanup; exit 143' TERM

declare -a part_files=()

run_one_chromosome() {
  local chrom="$1"
  local part="$2"
  echo "[INFO] Pileup chunk start: ${chrom}"
  "$samtools_bin" mpileup \
    --input-fmt-option "nthreads=1" \
    -r "$chrom" \
    -f "$reference" \
    -q 20 \
    -Q 20 \
    "$bam" \
    | "$bgzip_bin" -@ 1 -l 0 -c > "$part"
  echo "[INFO] Pileup chunk complete: ${chrom}"
}

echo "[INFO] Building pileup by chromosome: $output (chromosomes=${#chromosomes[@]}, threads=${threads})"
running_jobs=0
wait_fail=0
for i in "${!chromosomes[@]}"; do
  chrom="${chromosomes[$i]}"
  safe_name="$(sanitize_name "$chrom")"
  printf -v part "%s/%04d_%s.pileup.gz" "$tmp_dir" "$i" "$safe_name"
  part_files+=("$part")
  run_one_chromosome "$chrom" "$part" &
  running_jobs=$((running_jobs + 1))
  if [[ "$running_jobs" -ge "$threads" ]]; then
    if ! wait -n; then
      wait_fail=1
    fi
    require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"
    running_jobs=$((running_jobs - 1))
  fi
done

while [[ "$running_jobs" -gt 0 ]]; do
  if ! wait -n; then
    wait_fail=1
  fi
  require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"
  running_jobs=$((running_jobs - 1))
done

if [[ "$wait_fail" -ne 0 ]]; then
  echo "Error: one or more chromosome pileup jobs failed" >&2
  exit 1
fi

tmp_output="${output}.tmp"
tmp_index_tbi="${tmp_output}.tbi"
tmp_index_csi="${tmp_output}.csi"
rm -f "$tmp_output" "$tmp_index_tbi" "$tmp_index_csi"

require_free_space_for_merge "$tmp_parent" "$tmp_dir" "$min_free_gb"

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
