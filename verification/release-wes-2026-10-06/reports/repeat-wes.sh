#!/usr/bin/env bash
set -euo pipefail
repo=/root/sequenza1
work=/root/sequenza1/ephemeral_build_testdata/release-wes.xwmd3E
pileups="$repo/ephemeral_build_testdata/tmp/redesign_equal/pileup"
[[ -s "$work/pileup-hashes.log" && -s "$work/primary-hashes.log" ]]
mkdir "$work/repeat-inputs"
for sample in normal tumor; do
  name="tumor_vs_normal.${sample}.pileup.gz"
  ln -s "$pileups/$name" "$work/repeat-inputs/$name"
  cp "$pileups/$name.tbi" "$work/repeat-inputs/$name.tbi"
done
git -C "$repo" rev-parse HEAD > "$work/source-revision.txt"
bash "$repo/scripts/hash_source_tree.sh" "$repo/sequenza_redesign" > "$work/r-source.sha256"
bash "$repo/scripts/sequenza_core_build_hash.sh" "$repo/sequenza-utils_redesign" > "$work/core-source.sha256"
[[ "$(< "$work/r-source.sha256")" == "$(< "$repo/verification/wes-correctness-2026-10-06/reports/r-source.sha256")" ]]
[[ "$(< "$work/core-source.sha256")" == "$(< "$repo/verification/wes-correctness-2026-10-06/reports/core-source.sha256")" ]]
exec bash "$repo/run_sequenza_redesign.sh" \
  --normal-pileup "$work/repeat-inputs/tumor_vs_normal.normal.pileup.gz" \
  --tumor-pileup "$work/repeat-inputs/tumor_vs_normal.tumor.pileup.gz" \
  --reference "$repo/primary_testdata/reference/Homo_sapiens_assembly38.fasta" \
  --sex female --assembly hg38 --threads 8 \
  --chromosome-selection canonical24 --ignore-nonchr-contigs \
  --sample-id tumor_vs_normal --outdir "$work/repeat" \
  --sequenza-src "$work/package/sequenza_redesign" \
  --r-lib "$work/r-library" --memory-max 64G --memory-swap-max 0
