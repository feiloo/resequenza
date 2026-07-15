# Current Head Status at Collection

This file separates current source status from the historical July 3 WES
parity evidence.

## Revision

- collection date: 2026-07-15
- collection `HEAD`: `72e1ae963a2dab7d14d676496344d38f0a784b76`
- historical WES source revision: inferred
  `1ea494ba6368ebc175e93cfdffea826940d775f4`

## Cheap Gates Run on Current Head

- shell syntax checks passed for the CI, equality, redesign runner, pileup, and
  package-composition scripts;
- Python syntax checks passed for the changed CLI and test files;
- `git diff --check` passed before evidence files were added;
- the native C++ `canonical24` resolver regression compiled and passed;
- R model, partition reader, and R/C++ binding tests passed;
- one R cytoband assertion failed because `numericChrom()` maps `chr1`, `chrX`,
  and `chrY` to `NA`.

The failing assertion is
`sequenza_redesign/tests/testthat/test.cytobands.R:32` and corresponds to the
known chromosome-normalization finding `CNV-005` in `bug_audit.md`.

## Not Yet Run on Current Head

A full WES old-versus-rewrite equality run was not rerun after the July 15
partition, cache, parser, and chromosome-selection commits. Therefore the
historical results in this evidence set are a legacy oracle, not a completed
current-head release gate.

Before deleting the active old implementation, resolve the package test policy
for `CNV-005`, run one current-head WES equality test from fresh analysis
outputs, and preserve that run as a new evidence set rather than replacing this
historical snapshot.
