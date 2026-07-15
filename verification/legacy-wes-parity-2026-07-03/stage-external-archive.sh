#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"
archive_dir="${1:-${repo_root}/external_archive/legacy-wes-parity-2026-07-03}"

cd "$repo_root"

mkdir -p "$archive_dir/inputs/seqc_wes_data" "$archive_dir/inputs/reference" "$archive_dir/results/legacy" "$archive_dir/results/redesign" "$archive_dir/logs" "$archive_dir/environment" "$archive_dir/source"

tracked_manifest="$script_dir/external-archive.sha256"
archive_manifest="$archive_dir/MANIFEST.sha256"
if [[ -s "$tracked_manifest" ]]; then
  if [[ ! -s "$archive_manifest" ]]; then
    if find "$archive_dir/inputs" "$archive_dir/results" "$archive_dir/logs" "$archive_dir/environment" "$archive_dir/source" -type f -print -quit | grep -q .; then
      echo "Error: archive payload exists without its required manifest: $archive_manifest" >&2
      echo "Investigate the archive and remove the incomplete staging directory manually before recreating it." >&2
      exit 1
    fi
  else
    tracked_hash="$(sha256sum "$tracked_manifest" | awk '{print $1}')"
    archive_hash="$(sha256sum "$archive_manifest" | awk '{print $1}')"
    if [[ "$tracked_hash" != "$archive_hash" ]]; then
      echo "Error: existing archive manifest differs from the Git-tracked manifest" >&2
      echo "Error: expected sha256: $tracked_hash" >&2
      echo "Error: actual sha256:   $archive_hash" >&2
      echo "Error: path: $archive_manifest" >&2
      exit 1
    fi
    if ! (cd "$archive_dir" && sha256sum --check MANIFEST.sha256); then
      echo "Error: existing archive payload failed verification." >&2
      echo "Do not regenerate or overwrite it automatically; investigate the reported file." >&2
      exit 1
    fi
  fi
fi

stage_hardlink() {
  local source="$1"
  local destination="$2"
  local source_hash destination_hash

  if [[ ! -s "$source" ]]; then
    echo "Error: archive source not found or empty: $source" >&2
    exit 1
  fi
  if [[ -e "$destination" ]]; then
    source_hash="$(sha256sum "$source" | awk '{print $1}')"
    destination_hash="$(sha256sum "$destination" | awk '{print $1}')"
    if [[ "$source_hash" != "$destination_hash" ]]; then
      echo "Error: existing archive file hash mismatch: $destination" >&2
      echo "Error: expected sha256: $source_hash" >&2
      echo "Error: actual sha256:   $destination_hash" >&2
      echo "Remove it manually only after investigating:" >&2
      echo "  rm -f -- '$destination'" >&2
      exit 1
    fi
    return
  fi
  ln "$source" "$destination"
}

stage_copy() {
  local source="$1"
  local destination="$2"
  local source_hash destination_hash

  if [[ ! -s "$source" ]]; then
    echo "Error: archive source not found or empty: $source" >&2
    exit 1
  fi
  if [[ -e "$destination" ]]; then
    source_hash="$(sha256sum "$source" | awk '{print $1}')"
    destination_hash="$(sha256sum "$destination" | awk '{print $1}')"
    if [[ "$source_hash" != "$destination_hash" ]]; then
      echo "Error: existing archive file hash mismatch: $destination" >&2
      echo "Error: expected sha256: $source_hash" >&2
      echo "Error: actual sha256:   $destination_hash" >&2
      echo "Remove it manually only after investigating:" >&2
      echo "  rm -f -- '$destination'" >&2
      exit 1
    fi
    return
  fi
  cp -p "$source" "$destination"
}

stage_hardlink primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam "$archive_dir/inputs/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam"
stage_hardlink primary_testdata/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai "$archive_dir/inputs/seqc_wes_data/WES_EA_T_1.bwa.dedup.bam.bai"
stage_hardlink primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam "$archive_dir/inputs/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam"
stage_hardlink primary_testdata/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai "$archive_dir/inputs/seqc_wes_data/WES_EA_N_1.bwa.dedup.bam.bai"
stage_hardlink primary_testdata/reference/Homo_sapiens_assembly38.fasta "$archive_dir/inputs/reference/Homo_sapiens_assembly38.fasta"
stage_hardlink primary_testdata/reference/Homo_sapiens_assembly38.fasta.fai "$archive_dir/inputs/reference/Homo_sapiens_assembly38.fasta.fai"

for name in segments mutations alternative_solutions confints_CP; do
  stage_hardlink "ephemeral_build_testdata/out_wes_old300/results/tumor_vs_normal_${name}.txt" "$archive_dir/results/legacy/tumor_vs_normal_${name}.txt"
  stage_hardlink "ephemeral_build_testdata/out_wes_redesign300/results/tumor_vs_normal_${name}.txt" "$archive_dir/results/redesign/tumor_vs_normal_${name}.txt"
done

for name in inputs-wes.log inputs-reference.log package-check-as-cran.log wes-equality.log verified_inputs.sha256
do
  stage_copy "$script_dir/logs/$name" "$archive_dir/logs/$name"
done

if [[ ! -e "$archive_dir/environment/old-r-library.tar.gz" ]]; then
  tar -czf "$archive_dir/environment/old-r-library.tar.gz" -C ephemeral_build_testdata/r_libs old_sequenza_300
fi
if [[ ! -e "$archive_dir/environment/redesign-r-library.tar.gz" ]]; then
  tar -czf "$archive_dir/environment/redesign-r-library.tar.gz" -C ephemeral_build_testdata/r_libs redesign_sequenza_300
fi
if [[ ! -e "$archive_dir/source/sequenza1-through-72e1ae9.bundle" ]]; then
  git bundle create "$archive_dir/source/sequenza1-through-72e1ae9.bundle" bug_fixes_w_gpt56
fi

manifest_tmp="$archive_dir/MANIFEST.sha256.new.$$"
trap 'rm -f "$manifest_tmp"' EXIT
(
  cd "$archive_dir"
  find inputs results logs environment source -type f -print0 | sort -z | xargs -0 sha256sum
) > "$manifest_tmp"

if [[ -e "$archive_manifest" ]]; then
  expected_hash="$(sha256sum "$archive_manifest" | awk '{print $1}')"
  actual_hash="$(sha256sum "$manifest_tmp" | awk '{print $1}')"
  if [[ "$expected_hash" != "$actual_hash" ]]; then
    echo "Error: staged file set differs from the existing archive manifest" >&2
    echo "Error: expected manifest sha256: $expected_hash" >&2
    echo "Error: actual manifest sha256:   $actual_hash" >&2
    echo "The existing manifest was not replaced." >&2
    exit 1
  fi
else
  mv "$manifest_tmp" "$archive_manifest"
fi

if [[ -s "$tracked_manifest" ]]; then
  tracked_hash="$(sha256sum "$tracked_manifest" | awk '{print $1}')"
  archive_hash="$(sha256sum "$archive_manifest" | awk '{print $1}')"
  if [[ "$tracked_hash" != "$archive_hash" ]]; then
    echo "Error: newly staged archive does not match the Git-tracked manifest" >&2
    echo "Error: expected sha256: $tracked_hash" >&2
    echo "Error: actual sha256:   $archive_hash" >&2
    exit 1
  fi
fi
rm -f "$manifest_tmp"
trap - EXIT

echo "[OK] Staged external archive: $archive_dir"
echo "[INFO] Logical archive size:"
du -sh --apparent-size "$archive_dir"
echo "[INFO] Newly allocated archive components (inputs/results are hard links):"
du -ch "$archive_dir/environment" "$archive_dir/source" "$archive_dir/logs" | tail -1
