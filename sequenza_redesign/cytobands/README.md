# Cytobands Source

This directory stores the committed upstream cytoband source artifact and its
metadata for the `sequenza_redesign` build workflow.

Current pinned build:

- `GRCh38` / `hg38`

Current source artifact:

- `source/hg38/cytoBand.txt.gz`

Upstream source URL:

- `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz`

The intended workflow is:

1. keep the original upstream source artifact committed here
2. verify its checksum during build preparation
3. minimize it with `data-raw/prepare-cytobands.R`
4. merge the minimized artifact into the staged package build

The raw source artifact is committed for reproducibility. The minimized artifact
is what should be packaged into the built R package.
