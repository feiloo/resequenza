#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  download_seqc2_wgs_benchmark.sh [options]

Download matched SEQC2 HCC1395/HCC1395BL WGS BAM benchmarks from the NCBI
ReferenceSamples mirror.

Options:
  --pair ID            Pair identifier to download. Repeatable.
                       Format: <platform>_<replicate>
                       Examples: IL_1, IL_2, EA_1, FD_1, LL_1, NC_1, NS_1
                       Default: IL_1
  --output-dir DIR     Output directory
                       (default: ./primary_testdata/seqc2_wgs_data)
  -h, --help           Show this help

Notes:
  - Files are downloaded as BAM plus BAM index.
  - BAM index files are stored locally as .bam.bai to match the rest of the
    repo tooling.
  - The default primary benchmark pair is WGS_IL_T_1 / WGS_IL_N_1.
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
output_dir="${script_dir}/primary_testdata/seqc2_wgs_data"
base_url="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WGS"
declare -a pairs=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pair)
      pairs+=("$2"); shift 2 ;;
    --output-dir)
      output_dir="$2"; shift 2 ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

if [[ "${#pairs[@]}" -eq 0 ]]; then
  pairs=("IL_1")
fi

download_file() {
  local url="$1"
  local dest="$2"

  if [[ -s "$dest" ]]; then
    echo "[INFO] Reusing existing file: $dest"
    return 0
  fi

  mkdir -p "$(dirname "$dest")"
  curl -fL --retry 3 --retry-delay 2 -o "$dest" "$url"
}

validate_pair() {
  local pair="$1"
  if [[ ! "$pair" =~ ^(EA|FD|IL|LL|NC|NS)_[0-9]+$ ]]; then
    echo "Error: invalid --pair '${pair}'" >&2
    echo "Expected format <platform>_<replicate>, e.g. IL_1 or EA_1" >&2
    exit 1
  fi
}

mkdir -p "$output_dir"

for pair in "${pairs[@]}"; do
  validate_pair "$pair"
  platform="${pair%_*}"
  replicate="${pair##*_}"

  tumor_stem="WGS_${platform}_T_${replicate}.bwa.dedup"
  normal_stem="WGS_${platform}_N_${replicate}.bwa.dedup"

  echo "[INFO] Downloading SEQC2 WGS pair ${pair}"

  download_file \
    "${base_url}/${tumor_stem}.bam" \
    "${output_dir}/${tumor_stem}.bam"
  download_file \
    "${base_url}/${tumor_stem}.bai" \
    "${output_dir}/${tumor_stem}.bam.bai"

  download_file \
    "${base_url}/${normal_stem}.bam" \
    "${output_dir}/${normal_stem}.bam"
  download_file \
    "${base_url}/${normal_stem}.bai" \
    "${output_dir}/${normal_stem}.bam.bai"
done

echo "[OK] SEQC2 WGS benchmark data is in: ${output_dir}"
