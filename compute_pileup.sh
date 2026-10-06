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
  --force              Rebuild an existing cache only after it validates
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
  - Reuse requires matching .cache-key and .sha256 completion metadata.
  - Incomplete, stale, or hash-mismatched caches are never overwritten,
    including with --force; remove the exact paths shown by the error first.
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

pileup_index_path() {
  local f="$1"
  local count=0
  local selected=""
  if [[ -f "${f}.tbi" ]]; then
    selected="${f}.tbi"
    count=$((count + 1))
  fi
  if [[ -f "${f}.csi" ]]; then
    selected="${f}.csi"
    count=$((count + 1))
  fi
  if [[ "$count" -ne 1 ]]; then
    return 1
  fi
  printf '%s\n' "$selected"
}

pileup_cache_key_file() {
  printf '%s.cache-key\n' "$1"
}

pileup_cache_hash_file() {
  printf '%s.sha256\n' "$1"
}

file_cache_identity() {
  local file="$1"
  local absolute
  absolute="$(cd "$(dirname "$file")" && pwd -P)/$(basename "$file")"
  printf '%s|%s\n' "$absolute" "$(stat -Lc '%s|%y|%d|%i' "$file")"
}

executable_cache_identity() {
  local executable="$1"
  local resolved
  resolved="$(command -v "$executable")"
  printf '%s|sha256=%s\n' \
    "$(file_cache_identity "$resolved")" \
    "$(sha256sum -- "$resolved" | awk '{print $1}')"
}

write_expected_pileup_cache_key() {
  local destination="$1"
  local chromosome
  {
    printf 'format=sequenza-pileup-cache-v1\n'
    printf 'bam=%s\n' "$(file_cache_identity "$bam")"
    printf 'bam_index=%s\n' "$(file_cache_identity "${bam}.bai")"
    printf 'reference=%s\n' "$(file_cache_identity "$reference")"
    printf 'reference_fai=%s\n' "$(file_cache_identity "${reference}.fai")"
    printf 'samtools=%s\n' "$(executable_cache_identity "$samtools_bin")"
    printf 'bgzip=%s\n' "$(executable_cache_identity "$bgzip_bin")"
    printf 'tabix=%s\n' "$(executable_cache_identity "$tabix_bin")"
    printf 'script_sha256=%s\n' "$(sha256sum -- "$script_path" | awk '{print $1}')"
    printf 'mpileup_min_mapping_quality=20\n'
    printf 'mpileup_min_base_quality=20\n'
    printf 'chromosome_count=%s\n' "${#chromosomes[@]}"
    for chromosome in "${chromosomes[@]}"; do
      printf 'chromosome=%s\n' "$chromosome"
    done
  } > "$destination"
}

have_any_pileup_cache_artifact() {
  [[ -e "$output" || -e "${output}.tbi" || -e "${output}.csi" ||
     -e "$(pileup_cache_key_file "$output")" ||
     -e "$(pileup_cache_hash_file "$output")" ]]
}

print_pileup_cache_cleanup_command() {
  printf '  rm -f -- %q %q %q %q %q\n' \
    "$output" "${output}.tbi" "${output}.csi" \
    "$(pileup_cache_key_file "$output")" \
    "$(pileup_cache_hash_file "$output")"
}

pileup_cache_is_reusable() {
  local key_file hash_file index_file expected_key
  local expected_key_hash actual_key_hash hash_dir
  key_file="$(pileup_cache_key_file "$output")"
  hash_file="$(pileup_cache_hash_file "$output")"
  [[ -s "$output" && -f "$key_file" && -f "$hash_file" ]] || return 1
  if ! index_file="$(pileup_index_path "$output")" || [[ ! -s "$index_file" ]]; then
    echo "[ERROR] Cached pileup must have exactly one nonempty .tbi or .csi index: $output" >&2
    return 1
  fi

  expected_key="$(mktemp "${key_file}.expected.XXXXXX")"
  write_expected_pileup_cache_key "$expected_key"
  expected_key_hash="$(sha256sum -- "$expected_key" | awk '{print $1}')"
  actual_key_hash="$(sha256sum -- "$key_file" | awk '{print $1}')"
  if [[ "$expected_key_hash" != "$actual_key_hash" ]]; then
    rm -f "$expected_key"
    echo "[ERROR] Cached pileup key does not match current inputs, options, tools, or source." >&2
    echo "[ERROR]   path:            $key_file" >&2
    echo "[ERROR]   expected sha256: $expected_key_hash" >&2
    echo "[ERROR]   actual sha256:   $actual_key_hash" >&2
    return 1
  fi
  rm -f "$expected_key"

  hash_dir="$(dirname "$hash_file")"
  if ! "${script_dir}/scripts/verify_sha256_manifest.sh" \
      "$hash_file" "$hash_dir" \
      "$(basename "$output")" "$(basename "$index_file")"; then
    echo "[ERROR] Cached pileup artifact validation failed: $hash_file" >&2
    return 1
  fi
  return 0
}

commit_pileup_cache() {
  local key_file hash_file index_file key_tmp hash_tmp hash_dir
  key_file="$(pileup_cache_key_file "$output")"
  hash_file="$(pileup_cache_hash_file "$output")"
  if ! index_file="$(pileup_index_path "$output")" || [[ ! -s "$index_file" ]]; then
    echo "Error: refusing to commit pileup cache without exactly one nonempty index: $output" >&2
    return 1
  fi
  key_tmp="$(mktemp "${key_file}.tmp.XXXXXX")"
  hash_tmp="$(mktemp "${hash_file}.tmp.XXXXXX")"
  hash_dir="$(dirname "$hash_file")"
  write_expected_pileup_cache_key "$key_tmp"
  if ! (
    cd "$hash_dir"
    sha256sum -- "$(basename "$output")" "$(basename "$index_file")"
  ) > "$hash_tmp"; then
    rm -f "$key_tmp" "$hash_tmp"
    echo "Error: failed to hash completed pileup artifacts: $output" >&2
    return 1
  fi
  mv -f "$hash_tmp" "$hash_file"
  # The semantic key is the completion marker and is published last.
  mv -f "$key_tmp" "$key_file"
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
check_cmd sha256sum
check_cmd stat
check_file "${script_dir}/scripts/verify_sha256_manifest.sh"

check_file "$bam"
check_file "${bam}.bai"
check_file "$reference"
check_file "${reference}.fai"

mkdir -p "$(dirname "$output")"
tmp_parent="$(dirname "$output")"
output_base="$(basename "$output")"

echo "[INFO] Removing stale temporary pileup parts for: $output"
find "$tmp_parent" -maxdepth 1 -type d -name ".${output_base}.parts.*" -prune -exec rm -rf {} +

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

declare -A seen_chromosomes=()
for chrom in "${chromosomes[@]}"; do
  if [[ -z "$chrom" || "$chrom" == *$'\t'* || "$chrom" == *$'\n'* ]]; then
    echo "Error: invalid empty or control-containing chromosome name" >&2
    exit 1
  fi
  if [[ -n "${seen_chromosomes[$chrom]:-}" ]]; then
    echo "Error: duplicate chromosome requested: $chrom" >&2
    exit 1
  fi
  seen_chromosomes[$chrom]=1
done

if pileup_cache_is_reusable; then
  if [[ "$force" -eq 0 ]]; then
    echo "[INFO] Reusing validated manifest-backed pileup: $output"
    exit 0
  fi
  echo "[INFO] Removing validated pileup cache for forced rebuild: $output"
  rm -f -- \
    "$output" "${output}.tbi" "${output}.csi" \
    "$(pileup_cache_key_file "$output")" \
    "$(pileup_cache_hash_file "$output")"
elif have_any_pileup_cache_artifact; then
  echo "[ERROR] Refusing to reuse or overwrite an incomplete, stale, or corrupted pileup cache." >&2
  echo "[ERROR] Remove it explicitly before rebuilding:" >&2
  print_pileup_cache_cleanup_command >&2
  exit 1
fi

require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"

tmp_dir="$(mktemp -d "${tmp_parent}/.$(basename "$output").parts.XXXXXX")"
cleanup() {
  local pid attempt alive
  local -a owned_jobs=()
  # Snapshot Bash's job table, not a historical PID list (completed PIDs may
  # have been reused). Job control below gives each job its own process group.
  # This also covers a signal arriving between a launch and saving $!.
  trap '' INT TERM
  mapfile -t owned_jobs < <(jobs -p)
  for pid in "${owned_jobs[@]}"; do
    kill -TERM -- "-$pid" 2>/dev/null || true
  done
  # Allow normal tools to shut down; bound cleanup if a worker ignores TERM.
  for ((attempt = 0; attempt < 20; ++attempt)); do
    alive=0
    for pid in "${owned_jobs[@]}"; do
      if kill -0 -- "-$pid" 2>/dev/null; then
        alive=1
      fi
    done
    [[ "$alive" -eq 1 ]] || break
    sleep 0.05
  done
  for pid in "${owned_jobs[@]}"; do
    kill -KILL -- "-$pid" 2>/dev/null || true
    wait "$pid" 2>/dev/null || true
  done
  if [[ -n "${tmp_dir:-}" && -d "$tmp_dir" ]]; then
    rm -rf -- "$tmp_dir"
  fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

declare -a part_files=()

run_one_chromosome() {
  # Keep samtools, bgzip, and any descendants in this job's process group.
  set +m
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
# Never signal our caller's process group. Bash job control isolates each
# asynchronous job without requiring a new setsid/Python runtime dependency.
set -m
running_jobs=0
for i in "${!chromosomes[@]}"; do
  chrom="${chromosomes[$i]}"
  safe_name="$(sanitize_name "$chrom")"
  printf -v part "%s/%04d_%s.pileup.gz" "$tmp_dir" "$i" "$safe_name"
  part_files+=("$part")
  run_one_chromosome "$chrom" "$part" &
  running_jobs=$((running_jobs + 1))
  if [[ "$running_jobs" -ge "$threads" ]]; then
    if ! wait -n; then
      echo "Error: one or more chromosome pileup jobs failed" >&2
      exit 1  # EXIT cleanup stops sibling jobs before removing their files.
    fi
    require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"
    running_jobs=$((running_jobs - 1))
  fi
done

while [[ "$running_jobs" -gt 0 ]]; do
  if ! wait -n; then
    echo "Error: one or more chromosome pileup jobs failed" >&2
    exit 1
  fi
  require_free_space_gb "$tmp_parent" "$min_free_gb" "pileup generation"
  running_jobs=$((running_jobs - 1))
done

tmp_output="${tmp_dir}/merged.pileup.gz"

require_free_space_for_merge "$tmp_parent" "$tmp_dir" "$min_free_gb"

echo "[INFO] Merging chromosome pileups -> $output"
# Use interruptible waits here too; a parent-only signal must not wait for a
# large merge or index operation to finish before running the cleanup trap.
cat "${part_files[@]}" > "$tmp_output" &
wait "$!"
"$tabix_bin" -f -s 1 -b 2 -e 2 "$tmp_output" &
wait "$!"

if [[ ! -s "$tmp_output" ]]; then
  echo "Error: merged pileup is empty: $tmp_output" >&2
  exit 1
fi
if ! tmp_index="$(pileup_index_path "$tmp_output")" || [[ ! -s "$tmp_index" ]]; then
  echo "Error: tabix did not produce exactly one nonempty index for: $tmp_output" >&2
  exit 1
fi

mv -f "$tmp_output" "$output"
case "$tmp_index" in
  *.tbi) mv -f "$tmp_index" "${output}.tbi" ;;
  *.csi) mv -f "$tmp_index" "${output}.csi" ;;
  *)
    echo "Error: unexpected temporary pileup index path: $tmp_index" >&2
    exit 1 ;;
esac

commit_pileup_cache

echo "[INFO] Pileup complete with validated cache manifest: $output"
