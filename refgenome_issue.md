# Reference Genome Issue

## Problem

`sequenza_redesign` is not fully consistent when run against GRCh38/hg38 inputs.

Today the pipeline has two separate genome-build inputs:

1. The preprocessing reference FASTA passed to `sequenza_core`
2. The `assembly` argument used by the R segmentation layer

Those two inputs control different things:

- The FASTA controls sequence-derived preprocessing, mainly GC-window content.
- The R `assembly` controls cytoband metadata used by `copynumber` to assign
  chromosome arms (`p` vs `q`) during winsorization and segmentation.

That means passing an hg38 FASTA does **not** automatically make the full
pipeline an hg38 run.

## Current State

### What already supports hg38

- `sequenza_core` preprocessing can use an hg38 FASTA directly.
- `sequenza_redesign` vendors the segmentation/cytoband subset directly and
  ships `hg38` cytoband data in `sequenza_redesign/R/sysdata.rda`.
- The vendored segmentation entry points accept `assembly = "hg38"`:
  - `sequenza_redesign/R/winsorize.r`
  - `sequenza_redesign/R/pcf.r`
  - `sequenza_redesign/R/aspcf.r`

### What is still wrong

`sequenza_redesign` still defaults to `hg19`, and the CLI layer does not yet
expose assembly selection cleanly.

Default still set to hg19:

- `sequenza_redesign/R/extract.R`
- `sequenza_redesign/man/workflow.Rd`

What was previously wrong in segmentation has already been fixed:

- `sequenza_redesign/R/segments.R` now passes `assembly` explicitly to:
  - `winsorize(..., assembly = assembly)`
  - `aspcf(..., assembly = assembly)`
  - `pcf(..., assembly = assembly)`

So the remaining inconsistency is primarily:

- preprocessing FASTA can be hg38
- segmentation supports hg38
- but the runner/default path still leans on `hg19` unless the user changes the
  package-level `assembly` setting manually

## Why This Matters

The segmentation code operates per chromosome arm. The assembly affects the
cytoband table and therefore the inferred `p`/`q` arm boundaries.

Most loci away from centromeres may behave similarly between hg19 and hg38, but
the run is still inconsistent, and arm-boundary-sensitive behavior can differ.

## Solution Approach

### 1. Make assembly explicit end-to-end

Keep `assembly` explicit end-to-end. The segmentation layer already propagates
it correctly; the remaining work is to expose and set it consistently from the
top-level workflow.

### 2. Expose assembly in the runner

`run_sequenza_redesign.sh` currently invokes:

- `sequenza.extract(seqz_file, verbose = TRUE)`

It should accept an `--assembly` option and pass:

- `sequenza.extract(seqz_file, verbose = TRUE, assembly = "<build>")`

### 3. Decide on the default

Two reasonable options:

- Keep the default as `hg19`, but require users to set `assembly = "hg38"` when
  running GRCh38/hg38 data
- Change the default to `hg38` everywhere if that is now the intended primary
  build

If the default changes, update:

- `sequenza_redesign/R/extract.R`
- `sequenza_redesign/man/workflow.Rd`
- optionally also the defaults in the vendored segmentation helpers:
  - `sequenza_redesign/R/winsorize.r`
  - `sequenza_redesign/R/pcf.r`
  - `sequenza_redesign/R/aspcf.r`

### 4. Validate

Validation should compare:

- hg19 run with hg19 FASTA and `assembly = "hg19"`
- hg38 run with hg38 FASTA and `assembly = "hg38"`

At minimum verify:

- segmentation completes
- chromosome-arm assignment is stable
- `test_redesign_equal.sh` still passes for the intended default build

## Recommended Fix Order

1. Add `--assembly` to `run_sequenza_redesign.sh`
2. Decide whether to change the default from `hg19` to `hg38`
3. Add a regression test that proves the selected assembly reaches the full workflow
