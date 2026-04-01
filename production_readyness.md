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
- There are still script/package inconsistencies. For example, `run_sequenza_redesign.sh` still contains redesign-side `iotools` install/update logic even though `sequenza_redesign` no longer depends on `iotools`.

2. Fresh-environment reproducibility is not fully closed out yet.
- The local equality test now works.
- The clean Fedora 42 container path has been improved significantly, but it still needs to be rerun cleanly after the latest old-baseline fixes to demonstrate reproducible from-scratch behavior.
- Until the clean container workflow is green, the project is not yet at production-readiness level.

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

1. Pass the clean Fedora 42 container equality test after the latest fixes.
- This is the most important remaining proof that the workflow is reproducible from a fresh environment.

2. Re-run and clean up strict `R CMD check --as-cran`.
- That is the strongest remaining packaging-quality gate.

3. Remove stale redesign-side dependency and bootstrap logic.
- In particular, clean up leftover `iotools` installation/update behavior and any other script logic that no longer matches the current package dependencies.

4. Add focused unit tests.
- Add unit coverage for:
  - `sequenza_core`
  - chromosome/region selection
  - partition naming and file generation
  - R wrapper argument propagation
  - assembly handling

5. Reduce special-case harness behavior.
- Production-ready systems should rely less on ad hoc script logic and more on explicit, stable, testable interfaces.

## Practical Interpretation

If the question is whether the redesign is technically viable and basically working: yes.

If the question is whether it is already polished, reproducible, hardened, and release-ready: no.
