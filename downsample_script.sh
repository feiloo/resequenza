#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  downsample_script.sh [options]

Downsample paired WES BAMs (tumor + normal) and create BAM indexes.

Options:
  --tumor-bam FILE     Tumor BAM input
                       (default: ./primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam)
  --normal-bam FILE    Normal BAM input
                       (default: ./primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam)
  --fraction FLOAT     Fraction of reads to keep in (0,1] (default: 0.30)
  --threads N          samtools threads (default: 20)
  --seed N             Subsampling seed (default: 42)
  --outdir DIR         Output directory (default: ./ephemeral_build_testdata/downsampled)
  --force              Overwrite existing downsampled BAMs
  -h, --help           Show this help

Example:
  ./downsample_script.sh --fraction 0.30 --threads 20 \
    --outdir ./ephemeral_build_testdata/downsampled
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data_root="${script_dir}/primary_testdata"
tumor_bam="${data_root}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
normal_bam="${data_root}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
fraction="0.10"
threads=20
seed=42
outdir="${script_dir}/ephemeral_build_testdata/downsampled"
force=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tumor-bam)
      tumor_bam="$2"; shift 2 ;;
    --normal-bam)
      normal_bam="$2"; shift 2 ;;
    --fraction)
      fraction="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --seed)
      seed="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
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

check_file() {
  local f="$1"
  if [[ ! -s "$f" ]]; then
    echo "Error: file not found or empty: $f" >&2
    exit 1
  fi
}

validate_fraction() {
  local f="$1"
  awk -v x="$f" 'BEGIN { exit !(x > 0 && x <= 1) }'
}

check_cmd samtools
check_file "$tumor_bam"
check_file "$normal_bam"

if ! validate_fraction "$fraction"; then
  echo "Error: --fraction must be in (0,1], got '$fraction'" >&2
  exit 1
fi

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be a positive integer, got '$threads'" >&2
  exit 1
fi

if ! [[ "$seed" =~ ^[0-9]+$ ]]; then
  echo "Error: --seed must be a non-negative integer, got '$seed'" >&2
  exit 1
fi

mkdir -p "$outdir"

pct_label="$(awk -v f="$fraction" 'BEGIN { printf "%d", f * 100 }')"
tumor_base="$(basename "${tumor_bam%.bam}")"
normal_base="$(basename "${normal_bam%.bam}")"
tumor_out="${outdir}/${tumor_base}.ds${pct_label}.bam"
normal_out="${outdir}/${normal_base}.ds${pct_label}.bam"

downsample_one() {
  local input_bam="$1"
  local output_bam="$2"

  if [[ -s "$output_bam" && -s "${output_bam}.bai" && "$force" -eq 0 ]]; then
    echo "[INFO] Reusing existing output: $output_bam"
    return
  fi

  echo "[INFO] Downsampling $(basename "$input_bam") -> $(basename "$output_bam")"
  samtools view -@ "$threads" -b \
    --subsample-seed "$seed" \
    --subsample "$fraction" \
    -o "$output_bam" \
    "$input_bam"

  echo "[INFO] Indexing $output_bam"
  samtools index -@ "$threads" "$output_bam"
}

downsample_one "$tumor_bam" "$tumor_out"
downsample_one "$normal_bam" "$normal_out"

cat <<DONE
[OK] Downsampling complete.
- Tumor BAM:  $tumor_out
- Normal BAM: $normal_out
DONE
