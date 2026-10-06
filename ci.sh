#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  ci.sh [options]

Run the end-to-end Sequenza redesign validation workflow:
  1) hash-checked input downloads
  2) shell syntax checks
  3) staged sequenza_redesign package build
  4) strict R CMD check --as-cran
  5) WES old-baseline vs redesign equality test
  6) optional full SEQC2 WGS redesign smoke run

Defaults are intentionally conservative for a workstation CI run.

Options:
  --threads N                 Worker count for WES/WGS stages (default: 8)
  --memory-max SIZE           Memory limit passed to heavy stages (default: 64G)
  --memory-swap-max SIZE      Swap budget where supported (default: 0)
  --min-free-gb N             Required free disk reserve before large stages
                               (default: 100)
  --primary-testdata DIR      Durable downloaded input data directory
                               (default: ./primary_testdata)
  --work-dir DIR              Build/test scratch directory
                               (default: ./ephemeral_build_testdata)
  --skip-downloads            Do not download inputs; only verify existing files
  --inputs-only               Download/verify inputs and write hash manifest,
                               then exit before build/test stages
  --skip-package-check        Skip strict R CMD check --as-cran
  --skip-wes                  Skip WES equality test
  --skip-wgs                  Skip full WGS redesign smoke test
  --no-wipe-wes-cache         Do not wipe WES seqz/results before equality test
  --wipe-wes-pileups          Also recompute WES pileups
  --alt-slpp-abs-tol X        Absolute tolerance passed to WES equality for
                               alternative_solutions SLPP drift (default: 0.01)
  --wgs-pair ID               SEQC2 WGS pair (default: IL_1)
  --wgs-hash-manifest FILE    SHA-256 manifest for WGS files
                               (default: <primary>/seqc2_wgs_data/SHA256SUMS.<pair>.sha256)
  --bootstrap-wgs-hashes      Download WGS files and write the WGS manifest if it
                               is missing. Review this file before treating it as
                               trusted CI input.
  --force-wgs-pileup          Recompute cached WGS pileups
  --no-memory-limit           Disable memory limiter for called scripts
  -h, --help                  Show this help

Notes:
  - Large downloads are written directly under --primary-testdata.
  - Temporary download files are created next to their final destination, not in /tmp.
  - WES BAMs and GRCh38 reference inputs are pinned by hardcoded SHA-256 hashes.
  - BAM indexes are never downloaded; they are generated locally with samtools.
  - WGS inputs are too large to bootstrap casually; CI requires a WGS hash
    manifest unless --bootstrap-wgs-hashes is used explicitly.
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
primary_dir="${script_dir}/primary_testdata"
work_dir="${script_dir}/ephemeral_build_testdata"
threads=8
memory_max="64G"
memory_swap_max="0"
min_free_gb=100
run_downloads=1
inputs_only=0
run_package_check=1
run_wes=1
run_wgs=1
wipe_wes_cache=1
wipe_wes_pileups=0
alt_slpp_abs_tol="0.01"
wgs_pair="IL_1"
wgs_hash_manifest=""
bootstrap_wgs_hashes=0
force_wgs_pileup=0
enable_memory_limit=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads)
      threads="$2"; shift 2 ;;
    --memory-max)
      memory_max="$2"; shift 2 ;;
    --memory-swap-max)
      memory_swap_max="$2"; shift 2 ;;
    --min-free-gb)
      min_free_gb="$2"; shift 2 ;;
    --primary-testdata)
      primary_dir="$2"; shift 2 ;;
    --work-dir)
      work_dir="$2"; shift 2 ;;
    --skip-downloads)
      run_downloads=0; shift ;;
    --inputs-only)
      inputs_only=1; shift ;;
    --skip-package-check)
      run_package_check=0; shift ;;
    --skip-wes)
      run_wes=0; shift ;;
    --skip-wgs)
      run_wgs=0; shift ;;
    --no-wipe-wes-cache)
      wipe_wes_cache=0; shift ;;
    --wipe-wes-pileups)
      wipe_wes_pileups=1; shift ;;
    --alt-slpp-abs-tol)
      alt_slpp_abs_tol="$2"; shift 2 ;;
    --wgs-pair)
      wgs_pair="$2"; shift 2 ;;
    --wgs-hash-manifest)
      wgs_hash_manifest="$2"; shift 2 ;;
    --bootstrap-wgs-hashes)
      bootstrap_wgs_hashes=1; shift ;;
    --force-wgs-pileup)
      force_wgs_pileup=1; shift ;;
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

if ! [[ "$threads" =~ ^[0-9]+$ ]] || [[ "$threads" -lt 1 ]]; then
  echo "Error: --threads must be an integer >= 1 (got: $threads)" >&2
  exit 1
fi
if ! [[ "$min_free_gb" =~ ^[0-9]+$ ]]; then
  echo "Error: --min-free-gb must be an integer >= 0 (got: $min_free_gb)" >&2
  exit 1
fi
if ! [[ "$alt_slpp_abs_tol" =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$ ]]; then
  echo "Error: --alt-slpp-abs-tol must be a non-negative number (got: $alt_slpp_abs_tol)" >&2
  exit 1
fi
if [[ ! "$wgs_pair" =~ ^(EA|FD|IL|LL|NC|NS)_[0-9]+$ ]]; then
  echo "Error: invalid --wgs-pair '$wgs_pair'; expected e.g. IL_1 or EA_1" >&2
  exit 1
fi

primary_dir="$(mkdir -p "$primary_dir" && cd "$primary_dir" && pwd -P)"
work_dir="$(mkdir -p "$work_dir" && cd "$work_dir" && pwd -P)"
ci_dir="${work_dir}/ci"
log_dir="${ci_dir}/logs"
manifest_dir="${ci_dir}/manifests"
mkdir -p "$log_dir" "$manifest_dir"

if [[ -z "$wgs_hash_manifest" ]]; then
  wgs_hash_manifest="${primary_dir}/seqc2_wgs_data/SHA256SUMS.${wgs_pair}.sha256"
fi

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
    exit 1
  fi
}

available_kb_for_path() {
  local path="$1"
  mkdir -p "$path"
  df -Pk "$path" | awk 'NR == 2 {print $4}'
}

require_free_space_gb() {
  local path="$1"
  local min_gb="$2"
  local label="$3"
  local available_kb required_kb

  if [[ "$min_gb" -eq 0 ]]; then
    return
  fi

  available_kb="$(available_kb_for_path "$path")"
  required_kb=$((min_gb * 1024 * 1024))
  if [[ "$available_kb" -lt "$required_kb" ]]; then
    echo "Error: insufficient free disk before ${label}" >&2
    echo "Error: available=$((available_kb / 1024 / 1024))G required_reserve=${min_gb}G path=${path}" >&2
    exit 1
  fi
}

log_disk() {
  echo "[INFO] Disk status"
  df -h "$script_dir" "$primary_dir" "$work_dir" 2>/dev/null || df -h "$script_dir"
  du -sh "$primary_dir" "$work_dir" 2>/dev/null || true
}

run_step() {
  local name="$1"
  shift
  local log="${log_dir}/${name}.log"

  echo
  echo "==> ${name}"
  log_disk
  "$@" 2>&1 | tee "$log"
}

verify_hash() {
  local file="$1"
  local expected="$2"
  local actual

  if [[ ! -s "$file" ]]; then
    echo "Error: file not found or empty: $file" >&2
    exit 1
  fi

  actual="$(sha256sum "$file" | awk '{print $1}')"
  if [[ "$actual" != "$expected" ]]; then
    echo "Error: SHA-256 mismatch for $file" >&2
    echo "Error: expected $expected" >&2
    echo "Error: actual   $actual" >&2
    exit 1
  fi
  echo "[OK] sha256 $expected  $file"
}

fetch_hashed() {
  local url="$1"
  local dest="$2"
  local expected="$3"
  local tmp

  mkdir -p "$(dirname "$dest")"
  if [[ -s "$dest" ]]; then
    echo "[INFO] Reusing existing file: $dest"
    verify_hash "$dest" "$expected"
    return
  fi

  if [[ "$run_downloads" -eq 0 ]]; then
    echo "Error: missing input and --skip-downloads was set: $dest" >&2
    exit 1
  fi

  tmp="${dest}.download.$$"
  rm -f "$tmp"
  echo "[INFO] Downloading: $url"
  echo "[INFO] Destination: $dest"
  curl -fL --retry 3 --retry-delay 2 -o "$tmp" "$url"
  verify_hash "$tmp" "$expected"
  mv -f "$tmp" "$dest"
  verify_hash "$dest" "$expected"
}

ensure_local_bam_index() {
  local bam="$1"
  local bai="$2"
  local expected="${3:-}"
  local force="${4:-0}"
  local tmp="${bai}.local-index.$$"
  local actual

  if [[ ! -s "$bam" ]]; then
    echo "Error: BAM not found or empty: $bam" >&2
    exit 1
  fi

  if [[ "$force" -eq 1 ]]; then
    echo "[INFO] Regenerating BAM index locally: $bai"
  elif [[ -n "$expected" && -s "$bai" ]]; then
    actual="$(sha256sum "$bai" | awk '{print $1}')"
    if [[ "$actual" == "$expected" ]]; then
      echo "[OK] existing local BAM index hash matches: $bai"
      return
    fi
    echo "Error: cached BAM index SHA-256 mismatch: $bai" >&2
    echo "Error: expected $expected" >&2
    echo "Error: actual   $actual" >&2
    echo "Error: refusing to overwrite a mismatching cached artifact automatically." >&2
    echo "Error: remove it manually, then rerun:" >&2
    echo "Error:   rm -f '$bai'" >&2
    exit 1
  elif [[ -s "$bai" ]]; then
    echo "[INFO] Reusing existing BAM index: $bai"
    return
  fi

  rm -f "$tmp"
  echo "[INFO] Generating BAM index locally: $bai"
  samtools index -@ "$threads" -b "$bam" "$tmp"
  if [[ -n "$expected" ]]; then
    verify_hash "$tmp" "$expected"
  fi
  mv -f "$tmp" "$bai"
  if [[ -n "$expected" ]]; then
    verify_hash "$bai" "$expected"
  else
    echo "[OK] generated BAM index: $bai"
  fi
}

fetch_unpinned_for_bootstrap() {
  local url="$1"
  local dest="$2"
  local tmp

  mkdir -p "$(dirname "$dest")"
  if [[ -s "$dest" ]]; then
    echo "[WARN] Reusing existing unpinned file for bootstrap: $dest"
    return
  fi
  if [[ "$run_downloads" -eq 0 ]]; then
    echo "Error: missing WGS input and --skip-downloads was set: $dest" >&2
    exit 1
  fi

  tmp="${dest}.download.$$"
  rm -f "$tmp"
  echo "[WARN] Bootstrapping unpinned WGS download: $url"
  echo "[WARN] Review the generated hash manifest before trusting it."
  curl -fL --retry 3 --retry-delay 2 -o "$tmp" "$url"
  mv -f "$tmp" "$dest"
}

download_and_verify_wes() {
  local wes_dir="${primary_dir}/seqc_wes_data"
  local base_url="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES"

  require_free_space_gb "$primary_dir" "$min_free_gb" "WES input download"
  fetch_hashed "${base_url}/WES_EA_T_1.bwa.dedup.bam" \
    "${wes_dir}/WES_EA_T_1.bwa.dedup.bam" \
    "9303ebfaa46e006e7d7de36704c3ca01a5eb249945db71a9f92c78a77df46be6"
  fetch_hashed "${base_url}/WES_EA_N_1.bwa.dedup.bam" \
    "${wes_dir}/WES_EA_N_1.bwa.dedup.bam" \
    "00201aeb890908339831f58022cb8aa6304a36f5c209edce9f919f87dc227ff5"

  ensure_local_bam_index \
    "${wes_dir}/WES_EA_T_1.bwa.dedup.bam" \
    "${wes_dir}/WES_EA_T_1.bwa.dedup.bam.bai" \
    "e639f04735980962461f9ad866179e47b16cc051a58252184ac49682da607e37"
  ensure_local_bam_index \
    "${wes_dir}/WES_EA_N_1.bwa.dedup.bam" \
    "${wes_dir}/WES_EA_N_1.bwa.dedup.bam.bai" \
    "f9c5ee3bc0b146e149ad30747471205e0c922c9b7eec1655a38b93ff1567069e"
}

download_and_verify_reference() {
  local ref_dir="${primary_dir}/reference"
  local base_url="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0"

  require_free_space_gb "$primary_dir" "$min_free_gb" "GRCh38 reference download"
  fetch_hashed "${base_url}/Homo_sapiens_assembly38.fasta" \
    "${ref_dir}/Homo_sapiens_assembly38.fasta" \
    "93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564"
  fetch_hashed "${base_url}/Homo_sapiens_assembly38.fasta.fai" \
    "${ref_dir}/Homo_sapiens_assembly38.fasta.fai" \
    "edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b"
}

wgs_rel_paths() {
  local platform="${wgs_pair%_*}"
  local replicate="${wgs_pair##*_}"
  printf 'seqc2_wgs_data/WGS_%s_T_%s.bwa.dedup.bam\n' "$platform" "$replicate"
  printf 'seqc2_wgs_data/WGS_%s_N_%s.bwa.dedup.bam\n' "$platform" "$replicate"
}

wgs_url_for_rel() {
  local rel="$1"
  local base_url="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WGS"
  local filename remote

  filename="$(basename "$rel")"
  remote="$filename"
  printf '%s/%s\n' "$base_url" "$remote"
}

manifest_hash_for_rel() {
  local manifest="$1"
  local rel="$2"
  awk -v rel="$rel" -v rel2="primary_testdata/${rel}" '
    /^[[:space:]]*($|#)/ { next }
    ($2 == rel || $2 == rel2) { print $1; found = 1; exit }
    END { if (!found) exit 1 }
  ' "$manifest"
}

bootstrap_wgs_manifest() {
  local tmp_manifest="${wgs_hash_manifest}.download.$$"
  local rel dest url

  mkdir -p "$(dirname "$wgs_hash_manifest")"
  rm -f "$tmp_manifest"
  {
    printf '# Generated by ci.sh --bootstrap-wgs-hashes on %s\n' "$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
    printf '# Review and commit/preserve this file before treating WGS CI as pinned.\n'
  } > "$tmp_manifest"

  while IFS= read -r rel; do
    dest="${primary_dir}/${rel}"
    url="$(wgs_url_for_rel "$rel")"
    fetch_unpinned_for_bootstrap "$url" "$dest"
    sha256sum "$dest" | awk -v base="${primary_dir}/" '{ sub("^" base, "", $2); print $1 "  " $2 }' >> "$tmp_manifest"
  done < <(wgs_rel_paths)

  ensure_wgs_indexes

  mv -f "$tmp_manifest" "$wgs_hash_manifest"
  echo "[WARN] Wrote bootstrapped WGS hash manifest: $wgs_hash_manifest"
}

download_and_verify_wgs() {
  local rel dest url expected

  require_free_space_gb "$primary_dir" "$min_free_gb" "WGS input download"

  if [[ ! -s "$wgs_hash_manifest" ]]; then
    if [[ "$bootstrap_wgs_hashes" -eq 1 ]]; then
      bootstrap_wgs_manifest
    else
      cat >&2 <<EOF
Error: WGS hash manifest not found: $wgs_hash_manifest

This workflow is hash-based and will not run full WGS from unpinned inputs.
Create the manifest once with:
  bash ci.sh --bootstrap-wgs-hashes --wgs-pair ${wgs_pair} --skip-package-check --skip-wes

Then review/preserve the generated manifest and rerun ci.sh normally.
EOF
      exit 1
    fi
  fi

  while IFS= read -r rel; do
    dest="${primary_dir}/${rel}"
    url="$(wgs_url_for_rel "$rel")"
    if ! expected="$(manifest_hash_for_rel "$wgs_hash_manifest" "$rel")"; then
      echo "Error: missing WGS SHA-256 entry for ${rel} in ${wgs_hash_manifest}" >&2
      exit 1
    fi
    fetch_hashed "$url" "$dest" "$expected"
  done < <(wgs_rel_paths)

  ensure_wgs_indexes
}

ensure_wgs_indexes() {
  local platform="${wgs_pair%_*}"
  local replicate="${wgs_pair##*_}"
  local wgs_dir="${primary_dir}/seqc2_wgs_data"
  local tumor_bam="${wgs_dir}/WGS_${platform}_T_${replicate}.bwa.dedup.bam"
  local normal_bam="${wgs_dir}/WGS_${platform}_N_${replicate}.bwa.dedup.bam"

  ensure_local_bam_index "$tumor_bam" "${tumor_bam}.bai" "" 1
  ensure_local_bam_index "$normal_bam" "${normal_bam}.bai" "" 1
}

write_verified_manifest() {
  local out="${manifest_dir}/verified_inputs.sha256"
  {
    sha256sum \
      "${primary_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam" \
      "${primary_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai" \
      "${primary_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam" \
      "${primary_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai" \
      "${primary_dir}/reference/Homo_sapiens_assembly38.fasta" \
      "${primary_dir}/reference/Homo_sapiens_assembly38.fasta.fai"
    if [[ "$run_wgs" -eq 1 ]]; then
      while IFS= read -r rel; do
        sha256sum "${primary_dir}/${rel}"
      done < <(wgs_rel_paths)
    fi
  } > "$out"
  echo "[INFO] Verified input manifest written to: $out"
}

check_cmd awk
check_cmd bash
check_cmd curl
check_cmd df
check_cmd du
check_cmd sha256sum
check_cmd samtools
check_cmd tee

memory_args=(--memory-max "$memory_max" --memory-swap-max "$memory_swap_max")
if [[ "$enable_memory_limit" -eq 0 ]]; then
  memory_args+=(--no-memory-limit)
fi

echo "[INFO] primary_testdata: $primary_dir"
echo "[INFO] work dir:         $work_dir"
echo "[INFO] logs:             $log_dir"
echo "[INFO] WGS pair:         $wgs_pair"
echo "[INFO] WGS manifest:     $wgs_hash_manifest"

bundle_workdir="${work_dir}/sequenza_redesign_cran_bundle"
redesign_check_lib="${work_dir}/r_libs/redesign_sequenza_300"
staged_redesign_src="${bundle_workdir}/sequenza_redesign"

run_step "inputs-wes" download_and_verify_wes
run_step "inputs-reference" download_and_verify_reference
if [[ "$run_wgs" -eq 1 ]]; then
  run_step "inputs-wgs" download_and_verify_wgs
fi
write_verified_manifest

if [[ "$inputs_only" -eq 1 ]]; then
  echo "[OK] input verification completed."
  echo "[INFO] Verified input hashes: ${manifest_dir}/verified_inputs.sha256"
  exit 0
fi

run_step "syntax" \
  bash -n \
    "${script_dir}/scripts/run_with_memory_limit.sh" \
    "${script_dir}/compose_sequenza_redesign_cran_bundle.sh" \
    "${script_dir}/run_sequenza_redesign.sh" \
    "${script_dir}/run_sequenza_cnv.sh" \
    "${script_dir}/compute_pileup.sh" \
    "${script_dir}/run_seqc2_wgs_redesign.sh" \
    "${script_dir}/test_redesign_equal.sh" \
    "${script_dir}/container_envs/build_and_smoke_check.sh" \
    "${script_dir}/container_envs/run_non_wgs_ci.sh" \
    "${script_dir}/container_envs/run_test_redesign_equal_fedora_42.sh" \
    "${script_dir}/tests/test-cnv002-cli.sh" \
    "${script_dir}/tests/test-compute-pileup-cache.sh"

run_step "cnv002-cli-contract" \
  bash "${script_dir}/tests/test-cnv002-cli.sh"

run_step "pileup-cache-contract" \
  bash "${script_dir}/tests/test-compute-pileup-cache.sh"

require_free_space_gb "$work_dir" "$min_free_gb" "package build"
run_step "package-build-no-check" \
  bash "${script_dir}/compose_sequenza_redesign_cran_bundle.sh" \
    --workdir "$bundle_workdir" \
    --check-lib "$redesign_check_lib" \
    --memory-max "$memory_max" \
    --no-check \
    --force

if [[ "$run_package_check" -eq 1 ]]; then
  require_free_space_gb "$work_dir" "$min_free_gb" "R CMD check"
  run_step "package-check-as-cran" \
    bash "${script_dir}/compose_sequenza_redesign_cran_bundle.sh" \
      --workdir "$bundle_workdir" \
      --check-lib "$redesign_check_lib" \
      --memory-max "$memory_max" \
      --force
else
  echo "[INFO] Skipping package check"
fi

if [[ "$run_wes" -eq 1 ]]; then
  wes_args=(
    --threads "$threads"
    --memory-max "$memory_max"
    --memory-swap-max "$memory_swap_max"
    --min-free-gb "$min_free_gb"
    --alt-slpp-abs-tol "$alt_slpp_abs_tol"
    --tumor-bam "${primary_dir}/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
    --normal-bam "${primary_dir}/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
    --reference "${primary_dir}/reference/Homo_sapiens_assembly38.fasta"
    --sex female
    --old-outdir "${work_dir}/out_wes_old300"
    --new-outdir "${work_dir}/out_wes_redesign300"
    --tmpdir "${work_dir}/tmp/redesign_equal"
    --cache-r-lib "${work_dir}/r_libs/cache"
    --old-r-lib "${work_dir}/r_libs/old_sequenza_300"
    --new-r-lib "${work_dir}/r_libs/redesign_sequenza_300"
  )
  if [[ "$wipe_wes_cache" -eq 1 ]]; then
    wes_args+=(--wipe-cache)
  fi
  if [[ "$wipe_wes_pileups" -eq 1 ]]; then
    wes_args+=(--wipe-pileups)
  fi
  if [[ "$enable_memory_limit" -eq 0 ]]; then
    wes_args+=(--no-memory-limit)
  fi

  require_free_space_gb "$work_dir" "$min_free_gb" "WES equality"
  run_step "wes-equality" \
    bash "${script_dir}/test_redesign_equal.sh" "${wes_args[@]}"
else
  echo "[INFO] Skipping WES equality"
fi

if [[ "$run_wgs" -eq 1 ]]; then
  wgs_args=(
    --pair "$wgs_pair"
    --input-dir "${primary_dir}/seqc2_wgs_data"
    --reference "${primary_dir}/reference/Homo_sapiens_assembly38.fasta"
    --sex female
    --outdir "${work_dir}/seqc2_wgs_redesign/${wgs_pair}"
    --sequenza-src "$staged_redesign_src"
    --r-lib "${work_dir}/r_libs/run_seqc2_wgs_redesign"
    --threads "$threads"
    --memory-max "$memory_max"
    --memory-swap-max "$memory_swap_max"
  )
  if [[ "$force_wgs_pileup" -eq 1 ]]; then
    wgs_args+=(--force-pileup)
  fi
  if [[ "$enable_memory_limit" -eq 0 ]]; then
    wgs_args+=(--no-memory-limit)
  fi

  require_free_space_gb "$work_dir" "$min_free_gb" "WGS redesign smoke"
  run_step "wgs-redesign-smoke" \
    bash "${script_dir}/run_seqc2_wgs_redesign.sh" "${wgs_args[@]}"
else
  echo "[INFO] Skipping WGS smoke"
fi

echo
echo "[OK] ci.sh completed."
echo "[INFO] Logs: $log_dir"
echo "[INFO] Verified input hashes: ${manifest_dir}/verified_inputs.sha256"
