#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: download_seqc_truth_target.sh [options]

Download SEQC2 benchmark truth/target artifacts from NCBI ftp-trace.

Default behavior downloads:
  1) Small-variant truth set files (release/latest)
  2) CNV benchmark package zip (analysis/CNVs/SEQC_CNV_raw_data.zip)

Options:
  -o DIR                    Output directory
                            (default: ./ephemeral_build_testdata/benchmark_target/seqc2)
  --small-variant-only      Download only small-variant truth files
  --cnv-only                Download only CNV target package
  --extract-cnv             Unzip CNV package after download
  -f, --force               Force re-download even if file exists
  -h, --help                Show this help

Examples:
  bash download_seqc_truth_target.sh
  bash download_seqc_truth_target.sh --cnv-only --extract-cnv
  bash download_seqc_truth_target.sh -o ./ephemeral_build_testdata/benchmark_target/seqc2 -f
USAGE
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
outdir="${script_dir}/ephemeral_build_testdata/benchmark_target/seqc2"
force=0
download_small_variant=1
download_cnv=1
extract_cnv=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -o)
      outdir="${2:-}"
      shift 2
      ;;
    --small-variant-only)
      download_small_variant=1
      download_cnv=0
      shift
      ;;
    --cnv-only)
      download_small_variant=0
      download_cnv=1
      shift
      ;;
    --extract-cnv)
      extract_cnv=1
      shift
      ;;
    -f|--force)
      force=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "$outdir" ]]; then
  echo "Error: output directory is empty" >&2
  exit 1
fi

if ! command -v curl >/dev/null 2>&1; then
  echo "Error: curl is required" >&2
  exit 1
fi

download_file() {
  local url="$1"
  local dest="$2"
  local tmp="${dest}.part"

  mkdir -p "$(dirname "$dest")"

  if [[ "$force" -eq 0 && -s "$dest" ]]; then
    echo "[INFO] Reusing existing file: $dest"
    return 0
  fi

  echo "[INFO] Downloading: $url"
  curl -fL \
    --retry 8 \
    --retry-delay 2 \
    --retry-connrefused \
    --continue-at - \
    --output "$tmp" \
    "$url"
  mv -f "$tmp" "$dest"
}

base_release="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/latest"
base_analysis_cnv="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/CNVs"

if [[ "$download_small_variant" -eq 1 ]]; then
  small_dir="${outdir}/small_variant_truth"
  mkdir -p "$small_dir"

  small_files=(
    "README.md"
    "High-Confidence_Regions_v1.2.bed"
    "high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"
    "high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"
  )

  for f in "${small_files[@]}"; do
    download_file "${base_release}/${f}" "${small_dir}/${f}"
  done
fi

if [[ "$download_cnv" -eq 1 ]]; then
  cnv_dir="${outdir}/cnv_target"
  mkdir -p "$cnv_dir"

  cnv_zip="SEQC_CNV_raw_data.zip"
  cnv_zip_path="${cnv_dir}/${cnv_zip}"
  download_file "${base_analysis_cnv}/${cnv_zip}" "$cnv_zip_path"

  if [[ "$extract_cnv" -eq 1 ]]; then
    if command -v unzip >/dev/null 2>&1; then
      echo "[INFO] Extracting: $cnv_zip_path"
      unzip -o "$cnv_zip_path" -d "${cnv_dir}/SEQC_CNV_raw_data"
    else
      echo "[WARN] unzip not found; skipped extraction of $cnv_zip_path" >&2
    fi
  fi
fi

cat <<DONE
[OK] Download complete.
- Output directory: ${outdir}
- Small-variant truth: $([[ "$download_small_variant" -eq 1 ]] && echo "downloaded" || echo "skipped")
- CNV target package: $([[ "$download_cnv" -eq 1 ]] && echo "downloaded" || echo "skipped")
DONE
