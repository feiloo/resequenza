#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: download_refgenome.sh [-o OUTPUT_DIR] [-f]

Download GATK GRCh38 reference genome files:
  - Homo_sapiens_assembly38.fasta
  - Homo_sapiens_assembly38.fasta.fai
  - Homo_sapiens_assembly38.dict

Options:
  -o OUTPUT_DIR  Directory to store downloaded files
                 (default: ./ephemeral_build_testdata/reference)
  -f             Force re-download even if files already exist
  -h             Show this help message
USAGE
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
output_dir="${script_dir}/ephemeral_build_testdata/reference"
force=0

while getopts ":o:fh" opt; do
  case "${opt}" in
    o) output_dir="${OPTARG}" ;;
    f) force=1 ;;
    h)
      usage
      exit 0
      ;;
    :)
      echo "Error: option -${OPTARG} requires an argument." >&2
      usage >&2
      exit 1
      ;;
    \?)
      echo "Error: invalid option -${OPTARG}" >&2
      usage >&2
      exit 1
      ;;
  esac
done

mkdir -p "${output_dir}"

base_url="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"
files=(
  "Homo_sapiens_assembly38.fasta"
  "Homo_sapiens_assembly38.fasta.fai"
  "Homo_sapiens_assembly38.dict"
)

download_file() {
  local url="$1"
  local dest="$2"

  if command -v curl >/dev/null 2>&1; then
    curl -fL --retry 3 --retry-delay 2 -o "${dest}" "${url}"
  elif command -v wget >/dev/null 2>&1; then
    wget -O "${dest}" "${url}"
  else
    echo "Error: neither curl nor wget is installed." >&2
    exit 1
  fi
}

for file in "${files[@]}"; do
  destination="${output_dir}/${file}"
  url="${base_url}/${file}"

  if [[ ${force} -eq 0 && -s "${destination}" ]]; then
    echo "Skipping existing file: ${destination}"
    continue
  fi

  echo "Downloading ${url}"
  download_file "${url}" "${destination}"
done

echo "Done. GRCh38 reference files are in: ${output_dir}"
