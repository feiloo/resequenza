#!/usr/bin/env bash
set -euo pipefail
repo=/root/sequenza1
work=/root/sequenza1/ephemeral_build_testdata/wes-correctness.aPU8SC
pileups="$repo/ephemeral_build_testdata/tmp/redesign_equal/pileup"
mkdir -p "$work/inputs" "$work/tmp"
for sample in normal tumor; do
  name="tumor_vs_normal.${sample}.pileup.gz"
  ln -s "$pileups/$name" "$work/inputs/$name"
  cp "$pileups/$name.tbi" "$work/inputs/$name.tbi"
done
export TMPDIR="$work/tmp"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j2
bash "$repo/compose_sequenza_redesign_cran_bundle.sh" \
  --workdir "$work/package" --no-check --memory-max 64G \
  > "$work/package-build.log" 2>&1
git -C "$repo" rev-parse HEAD > "$work/source-revision.txt"
bash "$repo/scripts/hash_source_tree.sh" "$repo/sequenza_redesign" > "$work/r-source.sha256"
bash "$repo/scripts/sequenza_core_build_hash.sh" "$repo/sequenza-utils_redesign" > "$work/core-source.sha256"
setsid timeout --kill-after=10s 45m bash "$repo/run_sequenza_redesign.sh" \
  --normal-pileup "$work/inputs/tumor_vs_normal.normal.pileup.gz" \
  --tumor-pileup "$work/inputs/tumor_vs_normal.tumor.pileup.gz" \
  --reference "$repo/primary_testdata/reference/Homo_sapiens_assembly38.fasta" \
  --sex female --assembly hg38 --threads 8 \
  --chromosome-selection canonical24 --ignore-nonchr-contigs \
  --sample-id tumor_vs_normal --outdir "$work/run" \
  --sequenza-src "$work/package/sequenza_redesign" \
  --r-lib "$work/r-library" --memory-max 64G --memory-swap-max 0 \
  > "$work/pipeline.log" 2>&1 &
pipeline_pid=$!
stop_pipeline() {
  kill -TERM -- "-$pipeline_pid" 2>/dev/null || true
  sleep 3
  kill -KILL -- "-$pipeline_pid" 2>/dev/null || true
}
trap 'stop_pipeline; exit 130' INT TERM
while kill -0 "$pipeline_pid" 2>/dev/null; do
  available_kb=$(df -Pk "$work" | awk 'NR==2 {print $4}')
  output_kb=$(du -sk "$work" | awk '{print $1}')
  printf '%s free_kib=%s scratch_kib=%s\n' "$(date -u +%FT%TZ)" "$available_kb" "$output_kb" >> "$work/resources.log"
  if (( available_kb < 100 * 1024 * 1024 || output_kb > 10 * 1024 * 1024 )); then
    printf '%s\n' 'FAIL: disk guard triggered; stopping WES before exhausting storage.' | tee -a "$work/resources.log"
    stop_pipeline
    wait "$pipeline_pid" || true
    exit 1
  fi
  sleep 15
done
set +e
wait "$pipeline_pid"
status=$?
set -e
printf 'Pipeline exit code: %s\n' "$status" | tee "$work/pipeline-status.log"
exit "$status"
