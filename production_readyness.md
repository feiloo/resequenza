# Production Readiness

## Assessment

`sequenza_redesign` is not production quality yet.

It is a strong working prototype and an internal-production candidate for the main intended workflow, but it is not yet at the point where it should be treated as a finished production-grade package.

## What Is Working Well

1. Main workflow quality is good.
- `bash test_redesign_equal.sh --wipe-cache` passes end-to-end on `GRCh38` / `hg38`.
- The old baseline and redesign agree on:
  - `segments`
  - `mutations`
  - `alternative_solutions`
  - `confints_CP`
- The redesign path is materially cleaner than before:
  - `sequenza_core` is the native backend
  - the segmentation subset from `copynumber` is vendored into `sequenza_redesign`
  - the redesign no longer depends on the old Python preprocessing path

2. The package architecture is substantially improved.
- `sequenza_redesign` now has a real CRAN-style composition/build path.
- `sequenza_core` can be staged into the package for source builds.
- Cytoband handling has been simplified and documented for the intended `GRCh38` / `hg38` workflow.

## Why It Is Not Production Quality Yet

1. Packaging is improved, but not fully hardened.
- The package now builds in a CRAN-style way, but that alone is not enough.
- It should not be considered production-grade until a fresh strict `R CMD check --as-cran` passes again after the recent structural changes.
- The Fedora 42 clean-container equality rerun now passes, which is strong evidence that the main workflow is reproducible from a fresh environment.
- Remaining hardening work is now mostly around package quality and test coverage rather than the main clean-environment execution path.

2. Fresh-environment reproducibility is improved, but not complete.
- The local equality test now works.
- The Fedora 42 clean-container path is now green.
- Fresh-environment confidence is materially better than before, but this still does not replace package-level hardening such as strict `R CMD check --as-cran` and broader platform coverage.

3. The test strategy is still too integration-heavy.
- The equality/parity test is valuable and gives strong evidence.
- But there is still too little focused unit coverage, especially around:
  - `sequenza_core`
  - the R/C++ boundary
  - package-level edge cases
- A single successful integration path is not enough for production confidence.

4. There is still operational and compatibility debt in the repo.
- The old baseline had a broken native `c_pileup` parser and had to be hard-disabled.
- That does not directly make the redesign bad, but it shows that the repository still contains brittle compatibility edges.
- Production quality means fewer hidden traps, fewer script-level workarounds, and less environment-sensitive behavior.

## Current Bottom-Line Assessment

`sequenza_redesign` is basically working for the intended `GRCh38` / `hg38` WES workflow.

It is good enough for serious internal use when the environment is controlled.

It is not yet ready to be described as a fully production-grade software package or release-quality distribution.

## Highest-Value Next Steps

1. Run the production-readiness gates from smallest to largest.
- Do not start with WGS or `--wipe-cache`.
- Every heavy command should run under the default `64G` process-tree memory
  budget.
- The shared wrapper tries `systemd-run` first, then cgroup v2, then falls back
  to per-process `ulimit -v` with a warning.

2. Re-run and clean up strict `R CMD check --as-cran`.
- That is the strongest remaining packaging-quality gate, but it should happen
  only after the smaller build/unit-test gates pass.

3. Add focused unit tests.
- Add/keep unit coverage for:
  - typed seqz TSV reading
  - chromosome partition naming and missing-file errors
  - `hg38` cytoband loading and non-`hg38` rejection
  - p/q arm assignment from minimized cytobands
  - `sequenza_core` R wrapper argument validation

4. Reduce special-case harness behavior.
- Production-ready systems should rely less on ad hoc script logic and more on explicit, stable, testable interfaces.

## Memory-Safe Gate Order

Run gates in this order. Stop at the first failure and debug that layer before
scaling up.

### 0. Syntax / Static Checks

Cheap shell-only checks:

```bash
bash -n scripts/run_with_memory_limit.sh \
  compose_sequenza_redesign_cran_bundle.sh \
  run_sequenza_redesign.sh \
  run_sequenza_cnv.sh \
  compute_pileup.sh \
  run_seqc2_wgs_redesign.sh \
  test_redesign_equal.sh
```

### 1. Tiny Package / Unit Gate

Build the staged package, but skip `R CMD check` first:

```bash
bash compose_sequenza_redesign_cran_bundle.sh \
  --memory-max 64G \
  --no-check \
  --force
```

Then run targeted package tests if the package installs cleanly.

### 2. Package Check Gate

Run package check only after the tiny gate passes:

```bash
bash compose_sequenza_redesign_cran_bundle.sh \
  --memory-max 64G \
  --force
```

This runs strict `R CMD check --as-cran` by default.

### 3. Cached WES Equality Gate

Use existing cached pileups/seqz/results first:

```bash
bash test_redesign_equal.sh \
  --memory-max 64G
```

This is the first integration gate. It should not recompute large artifacts
unless the cached output is stale.

### 4. WES Equality Recompute Gate

Only after the cached equality gate passes:

```bash
bash test_redesign_equal.sh \
  --memory-max 64G \
  --wipe-cache
```

Use `--wipe-pileups` only if pileup cache validity is specifically in question.

### 5. Small WGS / Cached WGS Gate

Before a full WGS recompute, validate cached WGS seqz/results or restrict to a
small subset/chromosome-level workflow where possible.

### 6. Full WGS Smoke Gate

Run full WGS only after all smaller gates pass:

```bash
bash run_seqc2_wgs_redesign.sh \
  --pair IL_1 \
  --threads 8 \
  --memory-max 64G
```

Do not use all CPUs by default for WGS smoke on shared workstations. Increase
threads only after memory behavior is stable.

## Practical Interpretation

If the question is whether the redesign is technically viable and basically working: yes.

If the question is whether it is already polished, reproducible, hardened, and release-ready: no.
