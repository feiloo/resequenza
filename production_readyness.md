# Production Readiness

## Assessment

`sequenza_redesign` is not production quality yet.

It is a working compatibility prototype for the main intended workflow. It
must not be used as a trusted production CNV caller until the critical and high
correctness findings in `bug_audit.md` are resolved.

The detailed correctness review in `bug_audit.md` identified open inherited and
rewrite-specific defects, including a critical nonfinite-likelihood CN calling
failure. The successful original/rewrite equality test remains useful
compatibility evidence, but it must not be interpreted as proof that the shared
behavior is scientifically correct. The open findings and exit criteria in
`bug_audit.md` take precedence over earlier parity-based confidence statements
in this document.

## What Is Working Well

1. Main compatibility workflow is reproducible.
- `bash test_redesign_equal.sh --sex female --wipe-cache` passes end-to-end on
  `GRCh38` / `hg38`.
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
- Native build/install caches are now keyed by complete source content, seqz
  partitions and equality results have completion/hash manifests, and all
  package build paths use the same reproducible cytoband preparation helper.
- A fresh strict `R CMD check --as-cran` now executes `testthat` instead of
  skipping it. The exposed cytoband arm-lookup and chromosome-normalization
  failure is fixed and covered by focused package tests. A local
  `--as-cran --no-manual` run passes compilation, examples, and all package
  tests; the remaining compiled-code warning concerns the pre-existing native
  `_exit`/`stderr` findings. Full manual generation was unavailable because
  this environment lacks TeX.
- The Fedora 42 clean-container equality rerun now passes, which is strong evidence that the main workflow is reproducible from a fresh environment.
- A current-head local WES rerun from fresh analysis outputs also passes all
  four baseline-versus-redesign comparisons, and full-WES fast segmentation
  succeeds on all 24 canonical chromosomes.
- Remaining work includes the other primary CNV/preprocessing correctness
  fixes, reference-consistency enforcement, the remaining native
  package-check warning, and adding a manifest to the pileup cache. The
  chromosome-label and explicit-sex contract is now enforced by CNV-002.

2. Fresh-environment reproducibility is improved, but not complete.
- The local equality test now works.
- The Fedora 42 clean-container path is now green.
- Fresh-environment confidence is materially better than before, but this still does not replace package-level hardening such as strict `R CMD check --as-cran` and broader platform coverage.

3. The test strategy is still too integration-heavy.
- The equality/parity test is valuable and gives strong evidence.
- Focused regression tests now cover mpileup reference skips, exact native
  cleanup, failed partition commits, and the R/C++ error boundary.
- There is still too little focused unit coverage, especially around:
  - `sequenza_core`
  - the R/C++ boundary
  - package-level edge cases
- A single successful integration path is not enough for production confidence.

4. There is still operational and compatibility debt in the repo.
- The old baseline had a broken native `c_pileup` parser and had to be hard-disabled.
- That does not directly make the redesign bad, but it shows that the repository still contains brittle compatibility edges.
- Production quality means fewer hidden traps, fewer script-level workarounds, and less environment-sensitive behavior.

## Current Bottom-Line Assessment

`sequenza_redesign` executes the intended `GRCh38` / `hg38` WES workflow and
matches the original on the cached equality fixture.

That parity does not make its current CN calls production-trustworthy because
the original and rewrite share verified correctness defects.

It is not yet ready to be described as a fully production-grade software package or release-quality distribution.

## Highest-Value Next Steps

1. Execute the remediation phases in `bug_audit.md`, beginning with mandatory
tests and direct CNV mathematics.

2. Run the production-readiness gates from smallest to largest.
- Do not start with WGS or `--wipe-cache`.
- Every heavy command should run under the default `64G` process-tree memory
  budget.
- The shared wrapper tries `systemd-run` first, then cgroup v2, then falls back
  to per-process `ulimit -v` with a warning.

3. Clean up strict `R CMD check --as-cran` findings.
- Remove the native `_exit`/`stderr` warning, then run the full manual check in
  an environment with TeX, `pandoc`, and HTML Tidy.

4. Add focused unit tests.
- Add/keep unit coverage for:
  - typed seqz TSV reading
  - chromosome partition naming and missing-file errors
  - `hg38` cytoband loading and non-`hg38` rejection
  - p/q arm assignment from minimized cytobands
  - `sequenza_core` R wrapper argument validation

5. Reduce special-case harness behavior.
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
  --sex female \
  --memory-max 64G
```

This is the first integration gate. It should not recompute large artifacts
unless the cached output is stale.

### 4. WES Equality Recompute Gate

Only after the cached equality gate passes:

```bash
bash test_redesign_equal.sh \
  --sex female \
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
  --sex female \
  --threads 8 \
  --memory-max 64G
```

Do not use all CPUs by default for WGS smoke on shared workstations. Increase
threads only after memory behavior is stable.

## Practical Interpretation

If the question is whether the redesign architecture and main workflow are
technically viable: yes.

If the question is whether its current CNV output is sufficiently validated for
production use: no; resolve `bug_audit.md` first.
