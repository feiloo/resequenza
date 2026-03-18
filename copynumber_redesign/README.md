<!-- README.md is generated from README.Rmd. Please edit that file -->

# copynumber_redesign

This package is a reduced `copynumber` fork kept only for the
`sequenza_redesign` segmentation path.

Retained functionality:

- `winsorize()`
- `pcf()`
- `aspcf()`

Removed functionality:

- plotting helpers
- aberration calling helpers
- subsetting helpers
- bundled example datasets
- multi-sample convenience surface not used by `sequenza_redesign`

The package still ships the bundled cytoband data needed for chromosome-arm
assignment, including the additional assemblies used by the redesign workflow.

## Scope

This is not a full replacement for upstream `copynumber`. It is the minimal
segmentation subset required by `sequenza_redesign`.

## Example

```r
library(copynumber)

logR <- data.frame(
  chrom = rep(1, 8),
  pos = seq(1, by = 100, length.out = 8),
  s1 = c(rep(0, 4), rep(0.4, 4))
)

BAF <- data.frame(
  chrom = rep(1, 8),
  pos = seq(1, by = 100, length.out = 8),
  s1 = c(rep(0.12, 4), rep(0.38, 4))
)

logR.wins <- winsorize(logR, verbose = FALSE)
pcf(logR.wins, gamma = 1, kmin = 2, verbose = FALSE)
aspcf(logR.wins, BAF, gamma = 1, kmin = 2, verbose = FALSE)
```
