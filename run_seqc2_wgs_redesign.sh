#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_seqc2_wgs_redesign.sh [options]

Run `sequenza_redesign` on a matched SEQC2 WGS BAM pair by:
1) computing indexed tumor and normal pileups from BAMs
2) running `run_sequenza_redesign.sh` on those pileups

Options:
  --pair ID               Pair identifier (default: IL_1)
                          Examples: IL_1, IL_2, EA_1, FD_1, LL_1, NC_1, NS_1
  --input-dir DIR         Directory containing downloaded WGS BAMs
                          (default: ./primary_testdata/seqc2_wgs_data)
  --reference FILE        Reference FASTA
                          (default: ./primary_testdata/reference/Homo_sapiens_assembly38.fasta)
  --outdir DIR            Output directory
                          (default: ./ephemeral_build_testdata/seqc2_wgs_redesign/<pair>)
  --sample-id ID          Output sample id
                          (default: seqc2_wgs_<pair>)
  --threads N             Parallelism for both pileup generation and redesign
                          preprocessing (default: all CPUs)
  --assembly NAME         Genome assembly / cytoband set (default: hg38)
  --sex female|male       Required normal sex-chromosome copy-number model
  --force-pileup          Rebuild pileups even if cached
  --strict-contigs        Do not pass --ignore-nonchr-contigs to redesign
  --sequenza-src DIR      Redesign sequenza R source (default: ./sequenza_redesign)
  --sequenza-utils-src D  sequenza_core provider source (default: ./sequenza-utils_redesign)
  --r-lib DIR             R library dir
                          (default: ./ephemeral_build_testdata/r_libs/run_seqc2_wgs_redesign)
  --memory-max SIZE       Process-tree memory budget for each heavy stage
                          where supported (default: 64G)
  --memory-swap-max N     Swap budget where supported (default: 0)
  --no-memory-limit       Disable memory limiting
  --no-systemd-limit      Legacy alias for --no-memory-limit
  -h, --help              Show this help

Example:
  bash run_seqc2_wgs_redesign.sh --pair IL_1 --sex female --threads 32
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

check_file() {
  local f="$1"
  if [[ ! -s "$f" ]]; then
    echo "Error: file not found or empty: $f" >&2
    exit 1
  fi
}

validate_pair() {
  local pair="$1"
  if [[ ! "$pair" =~ ^(EA|FD|IL|LL|NC|NS)_[0-9]+$ ]]; then
    echo "Error: invalid --pair '${pair}'" >&2
    echo "Expected format <platform>_<replicate>, e.g. IL_1 or EA_1" >&2
    exit 1
  fi
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
pair="IL_1"
input_dir="${script_dir}/primary_testdata/seqc2_wgs_data"
reference="${script_dir}/primary_testdata/reference/Homo_sapiens_assembly38.fasta"
threads="$(detect_default_threads)"
assembly="hg38"
sex=""
force_pileup=0
ignore_nonchr_contigs=1
sequenza_src="${script_dir}/sequenza_redesign"
sequenza_utils_src="${script_dir}/sequenza-utils_redesign"
r_lib="${script_dir}/ephemeral_build_testdata/r_libs/run_seqc2_wgs_redesign"
memory_max="64G"
memory_swap_max="0"
enable_systemd_limit=1
outdir=""
sample_id=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pair)
      pair="$2"; shift 2 ;;
    --input-dir)
      input_dir="$2"; shift 2 ;;
    --reference)
      reference="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
    --sample-id)
      sample_id="$2"; shift 2 ;;
    --threads)
      threads="$2"; shift 2 ;;
    --assembly)
      assembly="$2"; shift 2 ;;
    --sex)
      sex="$2"; shift 2 ;;
    --force-pileup)
      force_pileup=1; shift ;;
    --strict-contigs)
      ignore_nonchr_contigs=0; shift ;;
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
    --no-memory-limit)
      enable_systemd_limit=0; shift ;;
    --no-systemd-limit)
      enable_systemd_limit=0; shift ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

validate_pair "$pair"

if [[ -z "$sex" ]]; then
  echo "Error: --sex is required and must be 'female' or 'male'" >&2
  exit 1
fi
if [[ "$sex" != "female" && "$sex" != "male" ]]; then
  echo "Error: --sex must be 'female' or 'male' (got: $sex)" >&2
  exit 1
fi

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
  exit 1
fi

platform="${pair%_*}"
replicate="${pair##*_}"
tumor_bam="${input_dir}/WGS_${platform}_T_${replicate}.bwa.dedup.bam"
normal_bam="${input_dir}/WGS_${platform}_N_${replicate}.bwa.dedup.bam"

if [[ -z "$sample_id" ]]; then
  sample_id="seqc2_wgs_${platform}_${replicate}"
fi
if [[ -z "$outdir" ]]; then
  outdir="${script_dir}/ephemeral_build_testdata/seqc2_wgs_redesign/${pair}"
fi

check_file "$tumor_bam"
check_file "${tumor_bam}.bai"
check_file "$normal_bam"
check_file "${normal_bam}.bai"
check_file "$reference"
check_file "${reference}.fai"

mkdir -p "$outdir/pileup"
tumor_pileup="${outdir}/pileup/${sample_id}.tumor.pileup.gz"
normal_pileup="${outdir}/pileup/${sample_id}.normal.pileup.gz"

pileup_force_args=()
if [[ "$force_pileup" -eq 1 ]]; then
  pileup_force_args+=(--force)
fi

run_maybe_limited() {
  local label="$1"
  shift
  if [[ "$enable_systemd_limit" -eq 1 ]]; then
    bash "${script_dir}/scripts/run_with_memory_limit.sh" \
      --memory-max "$memory_max" \
      --memory-swap-max "$memory_swap_max" \
      --label "$label" \
      -- "$@"
  else
    "$@"
  fi
}

echo "[INFO] Computing WGS pileups for pair ${pair}"
run_maybe_limited "seqc2-wgs-${sample_id}-normal-pileup" \
  bash "${script_dir}/compute_pileup.sh" \
  --bam "$normal_bam" \
  --reference "$reference" \
  --output "$normal_pileup" \
  --threads "$threads" \
  "${pileup_force_args[@]}" &
normal_pid=$!

run_maybe_limited "seqc2-wgs-${sample_id}-tumor-pileup" \
  bash "${script_dir}/compute_pileup.sh" \
  --bam "$tumor_bam" \
  --reference "$reference" \
  --output "$tumor_pileup" \
  --threads "$threads" \
  "${pileup_force_args[@]}" &
tumor_pid=$!

wait "$normal_pid"
wait "$tumor_pid"

redesign_args=(
  --normal-pileup "$normal_pileup"
  --tumor-pileup "$tumor_pileup"
  --reference "$reference"
  --outdir "$outdir"
  --sample-id "$sample_id"
  --assembly "$assembly"
  --sex "$sex"
  --threads "$threads"
  --sequenza-src "$sequenza_src"
  --sequenza-utils-src "$sequenza_utils_src"
  --r-lib "$r_lib"
  --memory-max "$memory_max"
  --memory-swap-max "$memory_swap_max"
)

if [[ "$ignore_nonchr_contigs" -eq 1 ]]; then
  redesign_args+=(--ignore-nonchr-contigs)
fi
if [[ "$enable_systemd_limit" -eq 0 ]]; then
  redesign_args+=(--no-systemd-limit)
fi

echo "[INFO] Running sequenza_redesign for SEQC2 WGS pair ${pair}"
bash "${script_dir}/run_sequenza_redesign.sh" "${redesign_args[@]}"

echo "[OK] SEQC2 WGS redesign run complete: ${outdir}"
