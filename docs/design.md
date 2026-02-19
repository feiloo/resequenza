# Sequenza Design Summary

## What It Is
`sequenza` is an R package for paired tumor-normal sequencing analysis. It estimates tumor cellularity (purity) and ploidy, then derives allele-specific and total copy number profiles plus mutation allele information.

The main user workflow is:
1. `sequenza.extract()`
2. `sequenza.fit()`
3. `sequenza.results()`

## Core Models and Components
- **Input/Parsing:** `read.seqz()` ingests `.seqz(.gz)` data, using tabix (`.tbi`) when present for region-level reads.
- **GC Normalization:** GC-depth modeling and normalization are handled in `R/gcstats.R` and extraction internals.
- **Segmentation:** Sliding-window change detection on depth ratio and BAF (`slide_matrix`) followed by peak-based break detection and segment summarization (`segment.breaks`).
- **Copy-number likelihood model:** Theoretical relationships in `R/model.R` plus Bayesian inference in `R/bayes.R`.
  - `baf.bayes()` scores allele states using depth-ratio and BAF evidence.
  - `mufreq.bayes()` supports mutation-frequency-based inference.
- **Cellularity/Ploidy search:** `baf.model.fit()` / `mufreq.model.fit()` perform grid search over cellularity × ploidy and produce posterior surfaces.
- **Result rendering:** `sequenza.results()` writes tables and plots (genome/chromosome views, contours, diagnostics).

## Architecture and Code Organization
- `R/`: Orchestration and domain modules (`extract`, `fit`, `results`, `bayes`, `model`, `segments`, `mutations`, `graphics`, etc.).
- `src/`: Rcpp/RcppArmadillo performance code (sliding statistics, linear algebra helpers, Gibbs/cluster conditionals).
- `tests/testthat/`: Unit tests for model math and seqz-reading behavior.
- `man/`, `vignettes/`: Reference docs and user workflow guide.
- `inst/extdata/`: Packaged example input data.

## Dependencies
From `DESCRIPTION` and build files:
- **R/runtime:** `R (>= 4.0.0)`.
- **R packages:** `Rcpp`, `stringr`, `dplyr`, `tibble`, `readr`, `pbapply`, `squash`, `iotools`, `seqminer`, `ks`, `Runuran`, `digest`.
- **Linking/system:** `RcppArmadillo`, `RcppProgress`, BLAS/LAPACK/OpenMP toolchain, and `pandoc` for vignette builds.
- **External preprocessing companion:** `sequenza-utils` (plus common BAM/tabix tooling) to generate `.seqz` from aligned sequencing data.
