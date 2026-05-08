#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: download_data.sh [-o OUTPUT_DIR] [-t THREADS]

Download matched WES tumor/normal SEQC BAMs plus derived paired FASTQs.
The BAM indexes are generated locally with `samtools index`; `.bai` files are
not downloaded.

Options:
  -o OUTPUT_DIR  Directory to store downloaded and derived files
                 (default: ./primary_testdata/seqc_wes_data)
  -t THREADS     Threads for samtools fastq (default: 8)
  -h             Show this help message
USAGE
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
output_dir="${script_dir}/primary_testdata/seqc_wes_data"
threads=8

while getopts ":o:t:h" opt; do
  case "${opt}" in
    o) output_dir="${OPTARG}" ;;
    t) threads="${OPTARG}" ;;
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

check_cmd() {
  local cmd="$1"
  if ! command -v "${cmd}" >/dev/null 2>&1; then
    echo "Error: required command not found: ${cmd}" >&2
    exit 1
  fi
}

download_file() {
  local url="$1"
  local dest="$2"

  if [[ -s "${dest}" ]]; then
    echo "Skipping existing file: ${dest}"
    return
  fi

  if command -v curl >/dev/null 2>&1; then
    curl -fL --retry 3 --retry-delay 2 -o "${dest}" "${url}"
  elif command -v wget >/dev/null 2>&1; then
    wget -O "${dest}" "${url}"
  else
    echo "Error: neither curl nor wget is installed." >&2
    exit 1
  fi
}

convert_bam_to_fastq_gz() {
  local bam_path="$1"
  local r1_path="$2"
  local r2_path="$3"
  local r1_gz="${r1_path}.gz"
  local r2_gz="${r2_path}.gz"

  if [[ -s "${r1_gz}" && -s "${r2_gz}" ]]; then
    echo "Skipping existing FASTQs: ${r1_gz}, ${r2_gz}"
    return
  fi

  samtools fastq -@ "${threads}" -n \
    -1 "${r1_path}" -2 "${r2_path}" \
    -0 /dev/null -s /dev/null "${bam_path}"
  gzip -f "${r1_path}" "${r2_path}"
}

index_bam() {
  local bam_path="$1"
  local bai_path="${bam_path}.bai"
  local tmp_path="${bai_path}.tmp.$$"

  rm -f "${tmp_path}"
  echo "Generating BAM index locally: ${bai_path}"
  samtools index -@ "${threads}" -b "${bam_path}" "${tmp_path}"
  mv -f "${tmp_path}" "${bai_path}"
}

tumor_bam="${output_dir}/WES_EA_T_1.bwa.dedup.bam"
normal_bam="${output_dir}/WES_EA_N_1.bwa.dedup.bam"

check_cmd samtools

download_file \
  "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_T_1.bwa.dedup.bam" \
  "${tumor_bam}"
download_file \
  "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_N_1.bwa.dedup.bam" \
  "${normal_bam}"

index_bam "${tumor_bam}"
index_bam "${normal_bam}"

# These FASTQs are reconstructed from deduplicated alignments, not raw instrument FASTQs.
convert_bam_to_fastq_gz \
  "${tumor_bam}" \
  "${output_dir}/WES_EA_T_1_R1.fastq" \
  "${output_dir}/WES_EA_T_1_R2.fastq"
convert_bam_to_fastq_gz \
  "${normal_bam}" \
  "${output_dir}/WES_EA_N_1_R1.fastq" \
  "${output_dir}/WES_EA_N_1_R2.fastq"

echo "Done. WES test data is in: ${output_dir}"
