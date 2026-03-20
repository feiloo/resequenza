#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  benchmark_merged_vs_nonmerged.sh [options]

Benchmark sequenza-utils_redesign preprocessing speed:
  1) non-merged: mpile2seqz -> seqz_binning
  2) merged:     mpile2seqz_binning

Defaults are set for full-sample, all-indexed-chromosome benchmarking with
3 runs and max worker parallelism.

Options:
  --normal-pileup FILE    Normal/indexed pileup.gz
                          (default: ephemeral_build_testdata/tmp/redesign_equal/pileup/tumor_vs_normal.normal.pileup.gz)
  --tumor-pileup FILE     Tumor/indexed pileup.gz
                          (default: ephemeral_build_testdata/tmp/redesign_equal/pileup/tumor_vs_normal.tumor.pileup.gz)
  --reference FILE        Reference FASTA for merged mpile2seqz_binning
                          (default: ephemeral_build_testdata/reference/Homo_sapiens_assembly38.fasta)
  --gc-wig FILE           GC wiggle gz file
                          (used by non-merged mpile2seqz only)
                          (default: ephemeral_build_testdata/out_wes_old300/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz)
  --sequtils-dir DIR      sequenza-utils redesign repo (default: sequenza-utils_redesign)
  --outdir DIR            Benchmark workspace/output dir
                          (default: ephemeral_build_testdata/bench_merge_vs_nonmerged)
  --runs N                Number of measured runs (default: 3)
  --window N              seqz binning window size (default: 50)
  --depth-sum N           -N threshold for mpile2seqz steps (default: 20)
  --qlimit N              -q threshold for mpile2seqz steps (default: 20)
  --qformat FMT           Quality format: sanger|illumina (default: sanger)
  --tabix PATH            tabix binary path (default: tabix)
  --workers N|max         Internal command workers (default: max CPU cores)
  --chromosome REGION     Restrict benchmark to region/chromosome (repeatable)
  --merged-only           Benchmark only merged command (default: off)
  --check-equal           Verify merged vs non-merged binned outputs match
  --keep-artifacts        Keep per-run seqz outputs (default: remove)
  --disable-c-ext         Temporarily disable sequenza.c_pileup during benchmark
  -h, --help              Show this help

Examples:
  bash benchmark_merged_vs_nonmerged.sh
  bash benchmark_merged_vs_nonmerged.sh --workers max --runs 3
  bash benchmark_merged_vs_nonmerged.sh --chromosome chr1 --chromosome chr2 --workers 8
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data_root="${script_dir}/ephemeral_build_testdata"
default_normal_pileup="${script_dir}/ephemeral_build_testdata/tmp/redesign_equal/pileup/tumor_vs_normal.normal.pileup.gz"
default_tumor_pileup="${script_dir}/ephemeral_build_testdata/tmp/redesign_equal/pileup/tumor_vs_normal.tumor.pileup.gz"
default_reference_fasta="${data_root}/reference/Homo_sapiens_assembly38.fasta"
default_gc_wig="${script_dir}/ephemeral_build_testdata/out_wes_old300/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz"
default_normal_bam="${data_root}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
default_tumor_bam="${data_root}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
normal_pileup="$default_normal_pileup"
tumor_pileup="$default_tumor_pileup"
reference_fasta="$default_reference_fasta"
gc_wig="$default_gc_wig"
sequtils_dir="${script_dir}/sequenza-utils_redesign"
outdir="${data_root}/bench_merge_vs_nonmerged"
runs=3
window=50
depth_sum=20
qlimit=20
qformat="sanger"
tabix_bin="tabix"
check_equal=0
keep_artifacts=0
disable_c_ext=0
merged_only=0
chromosomes=()

workers_default="$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)"
if ! [[ "${workers_default}" =~ ^[0-9]+$ ]] || [[ "${workers_default}" -lt 1 ]]; then
  workers_default="$(python3 - <<'PY'
import os
print(os.cpu_count() or 1)
PY
)"
fi
workers="$workers_default"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --normal-pileup)
      normal_pileup="$2"; shift 2 ;;
    --tumor-pileup)
      tumor_pileup="$2"; shift 2 ;;
    --reference)
      reference_fasta="$2"; shift 2 ;;
    --gc-wig)
      gc_wig="$2"; shift 2 ;;
    --sequtils-dir)
      sequtils_dir="$2"; shift 2 ;;
    --outdir)
      outdir="$2"; shift 2 ;;
    --runs)
      runs="$2"; shift 2 ;;
    --window)
      window="$2"; shift 2 ;;
    --depth-sum)
      depth_sum="$2"; shift 2 ;;
    --qlimit)
      qlimit="$2"; shift 2 ;;
    --qformat)
      qformat="$2"; shift 2 ;;
    --tabix)
      tabix_bin="$2"; shift 2 ;;
    --workers)
      workers="$2"; shift 2 ;;
    --chromosome)
      chromosomes+=("$2"); shift 2 ;;
    --merged-only)
      merged_only=1; shift ;;
    --check-equal)
      check_equal=1; shift ;;
    --keep-artifacts)
      keep_artifacts=1; shift ;;
    --disable-c-ext)
      disable_c_ext=1; shift ;;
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

abspath() {
  local p="$1"
  if [[ "$p" == /* ]]; then
    printf '%s\n' "$p"
  else
    printf '%s\n' "$PWD/$p"
  fi
}

sanitize_region() {
  local s="$1"
  s="${s//:/_}"
  s="${s//-/_}"
  s="${s//\//_}"
  s="${s// /_}"
  printf '%s\n' "$s"
}

ns_to_s() {
  awk -v n="$1" 'BEGIN { printf "%.3f", n / 1000000000 }'
}

ratio_fmt() {
  local num="$1"
  local den="$2"
  awk -v n="$num" -v d="$den" 'BEGIN { if (d <= 0) { printf "nan" } else { printf "%.3f", n / d } }'
}

run_timed_ns() {
  local label="$1"
  shift

  local start_ns end_ns elapsed_ns rc
  start_ns="$(date +%s%N)"
  set +e
  "$@"
  rc=$?
  set -e
  end_ns="$(date +%s%N)"
  elapsed_ns=$((end_ns - start_ns))

  if [[ $rc -ne 0 ]]; then
    if [[ $rc -gt 128 ]]; then
      local sig=$((rc - 128))
      local sig_name
      sig_name="$(kill -l "$sig" 2>/dev/null || true)"
      echo "Error: command failed for $label (exit $rc, signal ${sig}${sig_name:+/$sig_name})" >&2
    else
      echo "Error: command failed for $label (exit $rc)" >&2
    fi
    return "$rc"
  fi

  echo "$elapsed_ns"
}

report_stage_failures() {
  local stage="$1"
  local -n rc_files_ref=$2
  local -n regions_ref=$3
  local -n logs_ref=$4

  local fail=0
  local i rc sig sig_name
  for i in "${!rc_files_ref[@]}"; do
    if [[ ! -s "${rc_files_ref[$i]}" ]]; then
      echo "Error: ${stage} produced no status file for region ${regions_ref[$i]}" >&2
      echo "  expected status file: ${rc_files_ref[$i]}" >&2
      fail=1
      continue
    fi
    rc="$(<"${rc_files_ref[$i]}")"
    if ! [[ "$rc" =~ ^-?[0-9]+$ ]]; then
      echo "Error: ${stage} produced invalid status for region ${regions_ref[$i]}: $rc" >&2
      echo "  status file: ${rc_files_ref[$i]}" >&2
      fail=1
      continue
    fi
    if [[ "$rc" -ne 0 ]]; then
      if [[ "$rc" -gt 128 ]]; then
        sig=$((rc - 128))
        sig_name="$(kill -l "$sig" 2>/dev/null || true)"
        echo "Error: ${stage} failed for region ${regions_ref[$i]} (exit $rc, signal ${sig}${sig_name:+/$sig_name})" >&2
      else
        echo "Error: ${stage} failed for region ${regions_ref[$i]} (exit $rc)" >&2
      fi
      echo "  log: ${logs_ref[$i]}" >&2
      if [[ -s "${logs_ref[$i]}" ]]; then
        tail -n 25 "${logs_ref[$i]}" >&2 || true
      fi
      fail=1
    fi
  done
  return "$fail"
}

wait_for_slot() {
  local -n pids_ref=$1
  local max_jobs="$2"

  while (( ${#pids_ref[@]} >= max_jobs )); do
    if ! wait -n; then
      return 1
    fi
    local -a live=()
    local pid
    for pid in "${pids_ref[@]}"; do
      if kill -0 "$pid" 2>/dev/null; then
        live+=("$pid")
      fi
    done
    pids_ref=("${live[@]}")
  done
  return 0
}

wait_all_jobs() {
  local -n pids_ref=$1
  local fail=0
  local pid
  for pid in "${pids_ref[@]}"; do
    if ! wait "$pid"; then
      fail=1
    fi
  done
  pids_ref=()
  return "$fail"
}

merge_seqz_parts() {
  local out_file="$1"
  shift
  local parts=("$@")
  if [[ ${#parts[@]} -lt 1 ]]; then
    echo "Error: merge_seqz_parts called with no parts" >&2
    return 1
  fi

  local first=1
  {
    local part
    for part in "${parts[@]}"; do
      if [[ ! -s "$part" ]]; then
        echo "Error: missing part for merge: $part" >&2
        return 1
      fi
      if [[ "$first" -eq 1 ]]; then
        gzip -cd "$part"
        first=0
      else
        gzip -cd "$part" | awk 'NR > 1'
      fi
    done
  } | bgzip -c > "$out_file"

  "$tabix_bin" -f -s 1 -b 2 -e 2 -S 1 "$out_file"
}

regions=()
regions_gc_filtered=0
get_gc_regions() {
  local gc_file="$1"
  python3 - "$gc_file" <<'PY'
import gzip
import re
import sys

gc_file = sys.argv[1]
open_fn = gzip.open if gc_file.endswith(".gz") else open
chrom_re = re.compile(r"chrom=([^\s]+)")
seen = set()
try:
    with open_fn(gc_file, "rt", errors="replace") as handle:
        for line in handle:
            if not line.startswith("variableStep"):
                continue
            m = chrom_re.search(line)
            if not m:
                continue
            chrom = m.group(1)
            if chrom not in seen:
                seen.add(chrom)
                print(chrom)
except Exception:
    pass
PY
}

resolve_regions() {
  regions=()
  regions_gc_filtered=0
  if [[ ${#chromosomes[@]} -gt 0 ]]; then
    regions=("${chromosomes[@]}")
    return
  fi

  local -a normal_regions=()
  local -a tumor_regions=()
  local -a gc_regions=()
  mapfile -t normal_regions < <("$tabix_bin" -l "$normal_pileup")
  mapfile -t tumor_regions < <("$tabix_bin" -l "$tumor_pileup")
  mapfile -t gc_regions < <(get_gc_regions "$gc_wig")

  declare -A tumor_set=()
  declare -A gc_set=()
  local r
  for r in "${tumor_regions[@]}"; do
    tumor_set["$r"]=1
  done
  for r in "${gc_regions[@]}"; do
    gc_set["$r"]=1
  done
  for r in "${normal_regions[@]}"; do
    if [[ -z "$r" || -z "${tumor_set[$r]:-}" ]]; then
      continue
    fi
    if [[ ${#gc_regions[@]} -gt 0 ]]; then
      if [[ -n "${gc_set[$r]:-}" ]]; then
        regions+=("$r")
        regions_gc_filtered=1
      fi
    else
      regions+=("$r")
    fi
  done

  if [[ ${#regions[@]} -lt 1 ]]; then
    echo "Error: no overlapping chromosomes/regions across normal/tumor pileups and GC wiggle" >&2
    exit 1
  fi
}

c_ext_file=""
c_ext_backup=""
ensure_c_ext_enabled() {
  shopt -s nullglob
  local enabled=("$sequtils_dir"/sequenza/c_pileup*.so)
  local disabled=("$sequtils_dir"/sequenza/c_pileup*.so.benchoff "$sequtils_dir"/sequenza/c_pileup*.so.bench_disabled)
  shopt -u nullglob

  if [[ ${#enabled[@]} -gt 0 ]]; then
    echo "[INFO] c extension enabled: ${enabled[0]}"
    return
  fi

  if [[ ${#disabled[@]} -gt 0 ]]; then
    local src="${disabled[0]}"
    local dst="$src"
    dst="${dst%.benchoff}"
    dst="${dst%.bench_disabled}"
    mv "$src" "$dst"
    echo "[INFO] Re-enabled c extension: $dst"
    return
  fi

  echo "[WARN] No c_pileup shared object found; benchmark will use Python parser."
}

disable_c_ext_temporarily() {
  shopt -s nullglob
  local enabled=("$sequtils_dir"/sequenza/c_pileup*.so)
  shopt -u nullglob

  if [[ ${#enabled[@]} -gt 0 ]]; then
    c_ext_file="${enabled[0]}"
    c_ext_backup="${c_ext_file}.bench_disabled"
    rm -f "$c_ext_backup"
    mv "$c_ext_file" "$c_ext_backup"
    echo "[INFO] Disabled c extension for benchmark: $c_ext_file"
  else
    echo "[INFO] --disable-c-ext set, but no c_pileup .so found; using current parser path."
  fi
}

probe_c_ext() {
  local rc sig sig_name
  set +e
  (
    cd "$sequtils_dir"
    python3 - <<'PY'
from sequenza.c_pileup import acgt
acgt(".,", "AA", 2, "A", 53, 0, 0)
PY
  ) >/dev/null 2>&1
  rc=$?
  set -e
  if [[ "$rc" -ne 0 ]]; then
    if [[ "$rc" -gt 128 ]]; then
      sig=$((rc - 128))
      sig_name="$(kill -l "$sig" 2>/dev/null || true)"
      echo "Error: sequenza.c_pileup probe failed (exit $rc, signal ${sig}${sig_name:+/$sig_name})." >&2
    else
      echo "Error: sequenza.c_pileup probe failed (exit $rc)." >&2
    fi
    echo "Error: run with --disable-c-ext or rebuild the extension in $sequtils_dir" >&2
    return 1
  fi
}

restore_c_ext() {
  if [[ -n "$c_ext_backup" && -f "$c_ext_backup" ]]; then
    mv "$c_ext_backup" "$c_ext_file"
    echo "[INFO] Restored c extension: $c_ext_file"
  fi
}
trap restore_c_ext EXIT

run_nonmerged_raw_parallel() {
  local run_dir="$1"
  local -a pids=()
  local -a rc_files=()
  local -a rc_regions=()
  local -a rc_logs=()
  local log_dir="${run_dir}/logs/nonmerged_raw"
  local region san out_part
  local rc_file log_file

  mkdir -p "$log_dir"

  for region in "${regions[@]}"; do
    san="$(sanitize_region "$region")"
    out_part="${run_dir}/nonmerged.raw.${san}.seqz.gz"
    rc_file="${log_dir}/${san}.rc"
    log_file="${log_dir}/${san}.log"
    rm -f "$out_part" "$out_part.tbi" "$out_part.csi"
    rm -f "$rc_file" "$log_file"

    (
      set +e
      (
        set -euo pipefail
        cd "$sequtils_dir"
        python3 -m sequenza.main mpile2seqz \
          -n "$normal_pileup" \
          -t "$tumor_pileup" \
          -gc "$gc_wig" \
          -N "$depth_sum" \
          -q "$qlimit" \
          -f "$qformat" \
          --parallel 1 \
          -T "$tabix_bin" \
          -C "$region" \
          -o "$out_part"
      ) >"$log_file" 2>&1
      echo "$?" >"$rc_file"
      exit 0
    ) &
    pids+=("$!")
    rc_files+=("$rc_file")
    rc_regions+=("$region")
    rc_logs+=("$log_file")

    if ! wait_for_slot pids "$workers"; then
      wait_all_jobs pids || true
      return 1
    fi
  done

  if ! wait_all_jobs pids; then
    echo "Error: worker wrapper failed during non-merged mpile2seqz stage" >&2
    return 1
  fi
  report_stage_failures "non-merged mpile2seqz" rc_files rc_regions rc_logs
}

run_nonmerged_raw_serial() {
  local out_raw="$1"
  local run_rc=0
  local nonmerged_log="${out_raw}.mpile2seqz.log"
  local -a cmd=(
    python3 -m sequenza.main mpile2seqz
    -n "$normal_pileup"
    -t "$tumor_pileup"
    -gc "$gc_wig"
    -N "$depth_sum"
    -q "$qlimit"
    -f "$qformat"
    --parallel "$workers"
    -T "$tabix_bin"
    -o "$out_raw"
  )
  local -a cmd_fallback=(
    python3 -m sequenza.main mpile2seqz
    -n "$normal_pileup"
    -t "$tumor_pileup"
    -gc "$gc_wig"
    -N "$depth_sum"
    -q "$qlimit"
    -f "$qformat"
    --parallel 1
    -T "$tabix_bin"
    -o "$out_raw"
  )
  if [[ ${#regions[@]} -gt 0 ]]; then
    cmd+=( -C "${regions[@]}" )
    cmd_fallback+=( -C "${regions[@]}" )
  fi

  set +e
  (
    cd "$sequtils_dir"
    "${cmd[@]}"
  ) >"$nonmerged_log" 2>&1
  run_rc=$?
  set -e
  if [[ "$run_rc" -eq 0 ]]; then
    rm -f "$nonmerged_log"
    return 0
  fi

  if [[ "$workers" -gt 1 ]] && rg -q "PermissionError: \[Errno 13\] Permission denied|_multiprocessing\\.SemLock" "$nonmerged_log"; then
    echo "[WARN] mpile2seqz internal --parallel=${workers} unavailable in this environment; retrying with --parallel 1" >&2
    set +e
    (
      cd "$sequtils_dir"
      "${cmd_fallback[@]}"
    ) >>"$nonmerged_log" 2>&1
    run_rc=$?
    set -e
    if [[ "$run_rc" -eq 0 ]]; then
      rm -f "$nonmerged_log"
      return 0
    fi
  fi

  echo "Error: mpile2seqz failed (see log: $nonmerged_log)" >&2
  tail -n 40 "$nonmerged_log" >&2 || true
  return "$run_rc"
}

run_nonmerged_binning_stage_parallel() {
  local run_dir="$1"
  local out_small="$2"
  local -a pids=()
  local -a bin_parts=()
  local -a rc_files=()
  local -a rc_regions=()
  local -a rc_logs=()
  local log_dir="${run_dir}/logs/nonmerged_binning"
  local region san raw_part bin_part
  local rc_file log_file

  mkdir -p "$log_dir"

  for region in "${regions[@]}"; do
    san="$(sanitize_region "$region")"
    raw_part="${run_dir}/nonmerged.raw.${san}.seqz.gz"
    bin_part="${run_dir}/nonmerged.small.${san}.seqz.gz"
    rc_file="${log_dir}/${san}.rc"
    log_file="${log_dir}/${san}.log"
    bin_parts+=("$bin_part")
    rm -f "$bin_part" "$bin_part.tbi" "$bin_part.csi"
    rm -f "$rc_file" "$log_file"

    (
      set +e
      (
        set -euo pipefail
        cd "$sequtils_dir"
        python3 -m sequenza.main seqz_binning \
          -s "$raw_part" \
          -w "$window" \
          -T "$tabix_bin" \
          -o "$bin_part"
      ) >"$log_file" 2>&1
      echo "$?" >"$rc_file"
      exit 0
    ) &
    pids+=("$!")
    rc_files+=("$rc_file")
    rc_regions+=("$region")
    rc_logs+=("$log_file")

    if ! wait_for_slot pids "$workers"; then
      wait_all_jobs pids || true
      return 1
    fi
  done

  if ! wait_all_jobs pids; then
    echo "Error: worker wrapper failed during non-merged seqz_binning stage" >&2
    return 1
  fi
  if ! report_stage_failures "non-merged seqz_binning" rc_files rc_regions rc_logs; then
    return 1
  fi

  merge_seqz_parts "$out_small" "${bin_parts[@]}"
}

run_nonmerged_binning_stage_serial() {
  local in_raw="$1"
  local out_small="$2"
  (
    cd "$sequtils_dir"
    python3 -m sequenza.main seqz_binning \
      -s "$in_raw" \
      -w "$window" \
      -T "$tabix_bin" \
      -o "$out_small"
  )
}

run_merged_stage_parallel() {
  local run_dir="$1"
  local out_small="$2"
  local -a pids=()
  local -a merged_parts=()
  local -a rc_files=()
  local -a rc_regions=()
  local -a rc_logs=()
  local log_dir="${run_dir}/logs/merged_mpile2seqz_binning"
  local region san part
  local rc_file log_file

  mkdir -p "$log_dir"

  for region in "${regions[@]}"; do
    san="$(sanitize_region "$region")"
    part="${run_dir}/merged.small.${san}.seqz.gz"
    rc_file="${log_dir}/${san}.rc"
    log_file="${log_dir}/${san}.log"
    merged_parts+=("$part")
    rm -f "$part" "$part.tbi" "$part.csi"
    rm -f "$rc_file" "$log_file"

    (
      set +e
      (
        set -euo pipefail
        cd "$sequtils_dir"
        python3 -m sequenza.main mpile2seqz_binning \
          -n "$normal_pileup" \
          -t "$tumor_pileup" \
          --reference "$reference_fasta" \
          -N "$depth_sum" \
          -q "$qlimit" \
          -f "$qformat" \
          -w "$window" \
          -T "$tabix_bin" \
          -C "$region" \
          -o "$part"
      ) >"$log_file" 2>&1
      echo "$?" >"$rc_file"
      exit 0
    ) &
    pids+=("$!")
    rc_files+=("$rc_file")
    rc_regions+=("$region")
    rc_logs+=("$log_file")

    if ! wait_for_slot pids "$workers"; then
      wait_all_jobs pids || true
      return 1
    fi
  done

  if ! wait_all_jobs pids; then
    echo "Error: worker wrapper failed during merged mpile2seqz_binning stage" >&2
    return 1
  fi
  if ! report_stage_failures "merged mpile2seqz_binning" rc_files rc_regions rc_logs; then
    return 1
  fi

  merge_seqz_parts "$out_small" "${merged_parts[@]}"
}

run_merged_stage_serial() {
  local out_small="$1"
  local run_rc=0
  local merged_log="${out_small}.mpile2seqz_binning.log"
  local -a cmd=(
    python3 -m sequenza.main mpile2seqz_binning
    -n "$normal_pileup"
    -t "$tumor_pileup"
    --reference "$reference_fasta"
    -N "$depth_sum"
    -q "$qlimit"
    -f "$qformat"
    --parallel "$workers"
    -w "$window"
    -T "$tabix_bin"
    -o "$out_small"
  )
  local -a cmd_fallback=(
    python3 -m sequenza.main mpile2seqz_binning
    -n "$normal_pileup"
    -t "$tumor_pileup"
    --reference "$reference_fasta"
    -N "$depth_sum"
    -q "$qlimit"
    -f "$qformat"
    --parallel 1
    -w "$window"
    -T "$tabix_bin"
    -o "$out_small"
  )
  if [[ ${#regions[@]} -gt 0 ]]; then
    cmd+=( -C "${regions[@]}" )
    cmd_fallback+=( -C "${regions[@]}" )
  fi

  set +e
  (
    cd "$sequtils_dir"
    "${cmd[@]}"
  ) >"$merged_log" 2>&1
  run_rc=$?
  set -e
  if [[ "$run_rc" -eq 0 ]]; then
    rm -f "$merged_log"
    return 0
  fi

  if [[ "$workers" -gt 1 ]] && grep -Eq "PermissionError: \[Errno 13\] Permission denied|_multiprocessing\\.SemLock" "$merged_log"; then
    echo "[WARN] mpile2seqz_binning internal --parallel=${workers} unavailable in this environment; retrying with --parallel 1" >&2
    set +e
    (
      cd "$sequtils_dir"
      "${cmd_fallback[@]}"
    ) >>"$merged_log" 2>&1
    run_rc=$?
    set -e
    if [[ "$run_rc" -eq 0 ]]; then
      rm -f "$merged_log"
      return 0
    fi
  fi

  echo "Error: mpile2seqz_binning failed (see log: $merged_log)" >&2
  tail -n 40 "$merged_log" >&2 || true
  return "$run_rc"
}

check_cmd python3
check_cmd "$tabix_bin"
check_cmd bgzip
check_cmd gzip
check_cmd awk

normal_pileup="$(abspath "$normal_pileup")"
tumor_pileup="$(abspath "$tumor_pileup")"
reference_fasta="$(abspath "$reference_fasta")"
gc_wig="$(abspath "$gc_wig")"
sequtils_dir="$(abspath "$sequtils_dir")"
outdir="$(abspath "$outdir")"

check_file "$reference_fasta"
check_file "$sequtils_dir/sequenza/main.py"

normal_default_abs="$(abspath "$default_normal_pileup")"
tumor_default_abs="$(abspath "$default_tumor_pileup")"
gc_default_abs="$(abspath "$default_gc_wig")"
normal_bam_default_abs="$(abspath "$default_normal_bam")"
tumor_bam_default_abs="$(abspath "$default_tumor_bam")"

maybe_generate_default_pileup() {
  local pileup_path="$1"
  local bam_path="$2"
  local label="$3"
  if [[ -s "$pileup_path" ]]; then
    if [[ ! -f "${pileup_path}.tbi" && ! -f "${pileup_path}.csi" ]]; then
      echo "[INFO] Reindexing cached ${label} pileup: $pileup_path"
      "$tabix_bin" -f -s 1 -b 2 -e 2 "$pileup_path"
    fi
    return 0
  fi
  if [[ ! -s "$bam_path" ]]; then
    return 1
  fi
  echo "[INFO] Generating missing cached ${label} pileup: $pileup_path"
  mkdir -p "$(dirname "$pileup_path")"
  samtools mpileup -f "$reference_fasta" -q "$qlimit" -Q "$qlimit" "$bam_path" \
    | bgzip -c > "$pileup_path"
  "$tabix_bin" -f -s 1 -b 2 -e 2 "$pileup_path"
}

if [[ "$normal_pileup" == "$normal_default_abs" ]]; then
  if [[ ! -s "$normal_pileup" ]]; then
    check_cmd samtools
  fi
  maybe_generate_default_pileup "$normal_pileup" "$normal_bam_default_abs" "normal" || true
fi
if [[ "$tumor_pileup" == "$tumor_default_abs" ]]; then
  if [[ ! -s "$tumor_pileup" ]]; then
    check_cmd samtools
  fi
  maybe_generate_default_pileup "$tumor_pileup" "$tumor_bam_default_abs" "tumor" || true
fi

if [[ "$merged_only" -eq 0 && "$gc_wig" == "$gc_default_abs" && ! -s "$gc_wig" ]]; then
  echo "[INFO] Generating missing cached GC wiggle: $gc_wig"
  mkdir -p "$(dirname "$gc_wig")"
  (
    cd "$sequtils_dir"
    python3 -m sequenza.main gc_wiggle -w "$window" --fasta "$reference_fasta" -o "$gc_wig"
  )
fi

check_file "$normal_pileup"
check_file "$tumor_pileup"
if [[ "$merged_only" -eq 0 ]]; then
  check_file "$gc_wig"
fi

if ! [[ "$runs" =~ ^[0-9]+$ ]] || [[ "$runs" -lt 1 ]]; then
  echo "Error: --runs must be an integer >= 1" >&2
  exit 1
fi

if [[ "$workers" == "max" ]]; then
  workers="$workers_default"
fi
if ! [[ "$workers" =~ ^[0-9]+$ ]] || [[ "$workers" -lt 1 ]]; then
  echo "Error: --workers must be an integer >= 1 or 'max'" >&2
  exit 1
fi

if [[ "$qformat" != "sanger" && "$qformat" != "illumina" ]]; then
  echo "Error: --qformat must be sanger or illumina" >&2
  exit 1
fi

if [[ "$merged_only" -eq 1 && "$check_equal" -eq 1 ]]; then
  echo "Error: --check-equal requires running both pipelines; remove --merged-only." >&2
  exit 1
fi

mkdir -p "$outdir"

if [[ "$disable_c_ext" -eq 1 ]]; then
  disable_c_ext_temporarily
else
  ensure_c_ext_enabled
  probe_c_ext
fi

resolve_regions

if [[ ${#regions[@]} -lt 1 ]]; then
  echo "Error: no regions to process" >&2
  exit 1
fi

internal_parallel_enabled=0
if [[ "$workers" -gt 1 && ${#regions[@]} -gt 1 ]]; then
  internal_parallel_enabled=1
fi

declare -a nonmerged_total_ns=()
declare -a nonmerged_mpile2seqz_ns=()
declare -a nonmerged_binning_ns=()
declare -a merged_total_ns=()

echo "[INFO] Benchmark setup"
echo "  sequtils-dir: $sequtils_dir"
echo "  normal-pileup: $normal_pileup"
echo "  tumor-pileup:  $tumor_pileup"
echo "  reference:     $reference_fasta"
echo "  gc-wig:        $gc_wig"
echo "  outdir:        $outdir"
echo "  runs:          $runs"
echo "  workers:       $workers"
echo "  mode:          $([[ "$internal_parallel_enabled" -eq 1 ]] && echo internal-parallel || echo serial)"
echo "  benchmark:     $([[ "$merged_only" -eq 1 ]] && echo merged-only || echo merged-vs-nonmerged)"
echo "  region-count:  ${#regions[@]}"
if [[ "$regions_gc_filtered" -eq 1 ]]; then
  echo "  region-source: normal/tumor intersection filtered by GC wig chromosomes"
else
  echo "  region-source: user-specified or normal/tumor intersection"
fi
echo "  window:        $window"
echo "  depth-sum:     $depth_sum"
echo "  qlimit/qformat:$qlimit/$qformat"

for ((i=1; i<=runs; i++)); do
  run_dir="$outdir/run_${i}"
  mkdir -p "$run_dir"

  nonmerged_raw="$run_dir/nonmerged.raw.seqz.gz"
  nonmerged_small="$run_dir/nonmerged.small.seqz.gz"
  merged_small="$run_dir/merged.small.seqz.gz"

  rm -f "$nonmerged_raw" "$nonmerged_raw.tbi" "$nonmerged_raw.csi"
  rm -f "$nonmerged_small" "$nonmerged_small.tbi" "$nonmerged_small.csi"
  rm -f "$merged_small" "$merged_small.tbi" "$merged_small.csi"
  rm -f "$run_dir"/nonmerged.raw.*.seqz.gz "$run_dir"/nonmerged.raw.*.seqz.gz.tbi "$run_dir"/nonmerged.raw.*.seqz.gz.csi
  rm -f "$run_dir"/nonmerged.small.*.seqz.gz "$run_dir"/nonmerged.small.*.seqz.gz.tbi "$run_dir"/nonmerged.small.*.seqz.gz.csi
  rm -f "$run_dir"/merged.small.*.seqz.gz "$run_dir"/merged.small.*.seqz.gz.tbi "$run_dir"/merged.small.*.seqz.gz.csi

  if [[ "$merged_only" -eq 1 ]]; then
    echo "[INFO] Run $i/$runs: merged"
    total_merged_ns="$(run_timed_ns "run${i}:mpile2seqz_binning" run_merged_stage_serial "$merged_small")"
    merged_total_ns+=("$total_merged_ns")
    nonmerged_mpile2seqz_ns+=("-1")
    nonmerged_binning_ns+=("-1")
    nonmerged_total_ns+=("-1")
    echo "[RUN $i] merged total=$(ns_to_s "$total_merged_ns")s"
  else
    echo "[INFO] Run $i/$runs: non-merged"
    if [[ "$internal_parallel_enabled" -eq 1 ]]; then
      mpile2seqz_ns="$(run_timed_ns "run${i}:mpile2seqz_parallel" run_nonmerged_raw_parallel "$run_dir")"
      binning_ns="$(run_timed_ns "run${i}:seqz_binning_parallel" run_nonmerged_binning_stage_parallel "$run_dir" "$nonmerged_small")"
    else
      mpile2seqz_ns="$(run_timed_ns "run${i}:mpile2seqz" run_nonmerged_raw_serial "$nonmerged_raw")"
      binning_ns="$(run_timed_ns "run${i}:seqz_binning" run_nonmerged_binning_stage_serial "$nonmerged_raw" "$nonmerged_small")"
    fi
    total_nonmerged_ns=$((mpile2seqz_ns + binning_ns))

    echo "[INFO] Run $i/$runs: merged"
    total_merged_ns="$(run_timed_ns "run${i}:mpile2seqz_binning" run_merged_stage_serial "$merged_small")"

    if [[ "$check_equal" -eq 1 ]]; then
      if ! cmp -s <(gzip -cd "$nonmerged_small") <(gzip -cd "$merged_small"); then
        echo "Error: run $i merged/non-merged binned outputs differ" >&2
        exit 1
      fi
    fi

    nonmerged_mpile2seqz_ns+=("$mpile2seqz_ns")
    nonmerged_binning_ns+=("$binning_ns")
    nonmerged_total_ns+=("$total_nonmerged_ns")
    merged_total_ns+=("$total_merged_ns")

    run_speedup="$(ratio_fmt "$total_nonmerged_ns" "$total_merged_ns")"
    echo "[RUN $i] non-merged mpile2seqz=$(ns_to_s "$mpile2seqz_ns")s binning=$(ns_to_s "$binning_ns")s total=$(ns_to_s "$total_nonmerged_ns")s | merged total=$(ns_to_s "$total_merged_ns")s | speedup=${run_speedup}x"
  fi

  if [[ "$keep_artifacts" -eq 0 ]]; then
    rm -f "$nonmerged_raw" "$nonmerged_raw.tbi" "$nonmerged_raw.csi"
    rm -f "$nonmerged_small" "$nonmerged_small.tbi" "$nonmerged_small.csi"
    rm -f "$merged_small" "$merged_small.tbi" "$merged_small.csi"
    rm -f "$run_dir"/nonmerged.raw.*.seqz.gz "$run_dir"/nonmerged.raw.*.seqz.gz.tbi "$run_dir"/nonmerged.raw.*.seqz.gz.csi
    rm -f "$run_dir"/nonmerged.small.*.seqz.gz "$run_dir"/nonmerged.small.*.seqz.gz.tbi "$run_dir"/nonmerged.small.*.seqz.gz.csi
    rm -f "$run_dir"/merged.small.*.seqz.gz "$run_dir"/merged.small.*.seqz.gz.tbi "$run_dir"/merged.small.*.seqz.gz.csi
  fi
done

sum_nonmerged_mpile2seqz=0
sum_nonmerged_binning=0
sum_nonmerged_total=0
sum_merged_total=0
if [[ "$merged_only" -eq 1 ]]; then
  for ((i=0; i<runs; i++)); do
    sum_merged_total=$((sum_merged_total + merged_total_ns[i]))
  done
  avg_nonmerged_mpile2seqz=-1
  avg_nonmerged_binning=-1
  avg_nonmerged_total=-1
  avg_merged_total=$((sum_merged_total / runs))
  avg_speedup="NA"
else
  for ((i=0; i<runs; i++)); do
    sum_nonmerged_mpile2seqz=$((sum_nonmerged_mpile2seqz + nonmerged_mpile2seqz_ns[i]))
    sum_nonmerged_binning=$((sum_nonmerged_binning + nonmerged_binning_ns[i]))
    sum_nonmerged_total=$((sum_nonmerged_total + nonmerged_total_ns[i]))
    sum_merged_total=$((sum_merged_total + merged_total_ns[i]))
  done
  avg_nonmerged_mpile2seqz=$((sum_nonmerged_mpile2seqz / runs))
  avg_nonmerged_binning=$((sum_nonmerged_binning / runs))
  avg_nonmerged_total=$((sum_nonmerged_total / runs))
  avg_merged_total=$((sum_merged_total / runs))
  avg_speedup="$(ratio_fmt "$avg_nonmerged_total" "$avg_merged_total")"
fi

fmt_ns_or_na() {
  local v="$1"
  if [[ "$v" -lt 0 ]]; then
    echo "NA"
  else
    ns_to_s "$v"
  fi
}

tsv_file="$outdir/benchmark_merged_vs_nonmerged.tsv"
{
  echo -e "run\tnonmerged_mpile2seqz_s\tnonmerged_binning_s\tnonmerged_total_s\tmerged_total_s\tspeedup_nonmerged_over_merged"
  for ((i=0; i<runs; i++)); do
    if [[ "$merged_only" -eq 1 ]]; then
      speedup_i="NA"
    else
      speedup_i="$(ratio_fmt "${nonmerged_total_ns[i]}" "${merged_total_ns[i]}")"
    fi
    echo -e "$((i+1))\t$(fmt_ns_or_na "${nonmerged_mpile2seqz_ns[i]}")\t$(fmt_ns_or_na "${nonmerged_binning_ns[i]}")\t$(fmt_ns_or_na "${nonmerged_total_ns[i]}")\t$(ns_to_s "${merged_total_ns[i]}")\t${speedup_i}"
  done
  echo -e "avg\t$(fmt_ns_or_na "$avg_nonmerged_mpile2seqz")\t$(fmt_ns_or_na "$avg_nonmerged_binning")\t$(fmt_ns_or_na "$avg_nonmerged_total")\t$(ns_to_s "$avg_merged_total")\t${avg_speedup}"
} > "$tsv_file"

echo "[SUMMARY]"
if [[ "$merged_only" -eq 1 ]]; then
  echo "  avg non-merged mpile2seqz: NA"
  echo "  avg non-merged binning:  NA"
  echo "  avg non-merged total:    NA"
else
  echo "  avg non-merged mpile2seqz: $(ns_to_s "$avg_nonmerged_mpile2seqz")s"
  echo "  avg non-merged binning:  $(ns_to_s "$avg_nonmerged_binning")s"
  echo "  avg non-merged total:    $(ns_to_s "$avg_nonmerged_total")s"
fi
echo "  avg merged total:        $(ns_to_s "$avg_merged_total")s"
if [[ "$merged_only" -eq 1 ]]; then
  echo "  avg speedup:             NA (merged-only mode)"
else
  echo "  avg speedup:             ${avg_speedup}x (non-merged / merged)"
fi
echo "  per-run metrics:         $tsv_file"
