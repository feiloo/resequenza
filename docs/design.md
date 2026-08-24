# Sequenza Design Summary

## What It Is
`sequenza` is an R package for paired tumor-normal sequencing analysis. It estimates tumor cellularity (purity) and ploidy, then derives allele-specific and total copy number profiles plus mutation allele information.

The main user workflow is:
1. `sequenza.extract()`
2. `sequenza.fit()`
3. `sequenza.results()`

Fitting and result construction require the same explicit `sex = "female"` or
`sex = "male"` normal-copy-number model. Internally, every chromosome label is
canonicalized to `chr1` through `chrY`; mixed prefixed and prefix-free inputs
are rejected. Female results exclude Y, while male X/Y segment and mutation
results carry `CNn = 1`.

## Core Models and Components
- **Input/Parsing:** `read.seqz()` ingests `.seqz(.gz)` data, using tabix (`.tbi`) when present for region-level reads.
- **GC Normalization:** GC-depth modeling and normalization are handled in `R/gcstats.R` and extraction internals.
- **Segmentation:** Sliding-window change detection on depth ratio and BAF (`slide_matrix`) followed by peak-based break detection and segment summarization (`segment.breaks`).
- **Copy-number likelihood model:** Theoretical relationships in `R/model.R` plus Bayesian inference in `R/bayes.R`.
  - `baf.bayes()` scores allele states using depth-ratio and BAF evidence.
  - `mufreq.bayes()` supports mutation-frequency-based inference.
- **Cellularity/Ploidy search:** `baf.model.fit()` / `mufreq.model.fit()` perform grid search over cellularity × ploidy and produce posterior surfaces.
- **Result rendering:** `sequenza.results()` writes portable core TSV result
  tables. Plot generation is split into the optional
  `sequenza.results.plots()` path.

## Architecture and Code Organization
- `R/`: Orchestration and domain modules (`extract`, `fit`, `results`, `bayes`, `model`, `segments`, `mutations`, `graphics`, etc.).
- `src/`: Rcpp/RcppArmadillo performance code (sliding statistics, linear algebra helpers, Gibbs/cluster conditionals).
- `tests/testthat/`: Unit tests for model math and seqz-reading behavior.
- `man/`, `vignettes/`: Reference docs and user workflow guide.
- `inst/extdata/`: Packaged example input data.

## Dependencies
From `DESCRIPTION` and build files:
- **R/runtime:** `R (>= 3.2.0)`.
- **R packages:** no mandatory CRAN runtime dependencies in
  `sequenza_redesign`; plotting requires manually installing optional
  `squash`.
- **Linking/system:** C++17, zlib, and a prebuilt `sequenza_core` static
  library.
- **External preprocessing companion:** `sequenza-utils` (plus common BAM/tabix tooling) to generate `.seqz` from aligned sequencing data.

## Design Decision (2026-02-19): Pileup-First Preprocessing

For the redesign of this repository tooling, we will require **indexed pileup inputs** and remove BAM/FASTQ handling from the core runner.

### Decision
- Core preprocessing mode is now **pileup-only**.
- Required inputs:
  - `normal.pileup.gz` + `normal.pileup.gz.tbi`
  - `tumor.pileup.gz` + `tumor.pileup.gz.tbi`
  - GC wiggle file (e.g., `ref.gc50.wig.gz`)
- Core conversion command:
  - `sequenza-utils mpile2seqz --pileup -n <normal.pileup.gz> -t <tumor.pileup.gz> -gc <gc.wig.gz> -o <sample.seqz.gz>`

### Rationale
- Performance priority is higher than UX for this project.
- The main bottleneck is generating mpileup from BAM, not only parsing.
- Requiring pileup enables reuse of precomputed intermediates and better HPC throughput.

### Architecture Impact
- mpileup generation is treated as an **upstream responsibility** (separate stage/tool).
- The sequenza runner focuses on:
  1. pileup -> seqz
  2. seqz binning
  3. sequenza R fitting/reporting
- Cache `seqz.gz` and `small.seqz.gz` outputs for iterative reruns.
