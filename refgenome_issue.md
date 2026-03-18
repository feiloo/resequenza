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
- `copynumber_redesign` ships `hg38` cytoband data in
  `copynumber_redesign/R/sysdata.rda`.
- The retained `copynumber_redesign` entry points accept `assembly = "hg38"`:
  - `copynumber_redesign/R/winsorize.r`
  - `copynumber_redesign/R/pcf.r`
  - `copynumber_redesign/R/aspcf.r`

### What is still wrong

`sequenza_redesign` still defaults to `hg19` and does not propagate the
`assembly` argument consistently through segmentation.

Default still set to hg19:

- `sequenza_redesign/R/extract.R`
- `sequenza_redesign/man/workflow.Rd`

Missing `assembly` propagation in segmentation:

- `sequenza_redesign/R/segments.R`
  - `copynumber::winsorize(...)` is called without `assembly`
  - in the `fast` path, `copynumber::aspcf(...)` is called without `assembly`
  - `copynumber::pcf(...)` and `copynumber::aspcf(...)` should also receive
    `assembly` explicitly for consistency

Because `copynumber_redesign` defaults those functions to `hg19`, an hg38 run is
currently mixed:

- GC preprocessing comes from the hg38 FASTA
- segmentation arm boundaries may still come from hg19

## Why This Matters

The segmentation code operates per chromosome arm. The assembly affects the
cytoband table and therefore the inferred `p`/`q` arm boundaries.

Most loci away from centromeres may behave similarly between hg19 and hg38, but
the run is still inconsistent, and arm-boundary-sensitive behavior can differ.

## Solution Approach

### 1. Make assembly explicit end-to-end

Thread `assembly` through all segmentation helpers in
`sequenza_redesign/R/segments.R` and pass it explicitly to every
`copynumber` call:

- `copynumber::winsorize(..., assembly = assembly)`
- `copynumber::aspcf(..., assembly = assembly)`
- `copynumber::pcf(..., assembly = assembly)`

This applies to:

- `extract_breaks()`
- `breaks_fast()`
- `find.breaks()`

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
- optionally also the defaults in:
  - `copynumber_redesign/R/winsorize.r`
  - `copynumber_redesign/R/pcf.r`
  - `copynumber_redesign/R/aspcf.r`

### 4. Validate

Validation should compare:

- hg19 run with hg19 FASTA and `assembly = "hg19"`
- hg38 run with hg38 FASTA and `assembly = "hg38"`

At minimum verify:

- segmentation completes
- chromosome-arm assignment is stable
- `test_redesign_equal.sh` still passes for the intended default build

## Recommended Fix Order

1. Patch `sequenza_redesign/R/segments.R` to propagate `assembly`
2. Add `--assembly` to `run_sequenza_redesign.sh`
3. Decide whether to change the default from `hg19` to `hg38`
4. Add a regression test that proves `assembly` reaches every segmentation call
