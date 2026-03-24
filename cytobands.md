# Cytobands

## What Cytobands Are

Cytobands are chromosome-band annotations such as:

- `17p13.1`
- `1q21.3`
- `8p11.23`

They come from cytogenetic banding maps and assembly metadata. They are **not**
derived directly from the FASTA sequence.

In practice, cytoband tables provide:

- chromosome names
- band start coordinates
- band end coordinates
- band labels
- stain classes such as `gneg`, `gpos50`, `acen`

For segmentation tools, the most important derived information is often the
chromosome arm split:

- `p` arm
- `q` arm


## What Cytobands Are Used For Here

In this repository, cytobands are used by the vendored segmentation code in
`sequenza_redesign` to determine chromosome arms during winsorization and
segmentation.

Relevant code paths:

- `sequenza_redesign/R/winsorize.r`
- `sequenza_redesign/R/pcf.r`
- `sequenza_redesign/R/aspcf.r`
- `sequenza_redesign/R/getArms.r`

Those functions use the selected `assembly` to load built-in cytoband metadata
from:

- `sequenza_redesign/R/sysdata.rda`

This affects:

- chromosome arm assignment (`p` vs `q`)
- segmentation boundaries that are handled per chromosome arm

This does **not** affect sequence-derived preprocessing such as GC windows.
Those come from the reference FASTA via `sequenza_core`.


## Where The Cytobands Come From

The human cytoband tables used here ultimately come from UCSC.

Common download sources:

- hg19:
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz`
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBandIdeo.txt.gz`
- hg38:
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz`
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBandIdeo.txt.gz`

Reference pages:

- UCSC hg19 database:
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/`
- UCSC hg38 database:
  - `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/`
- UCSC hg38 cytoband track:
  - `https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cytoBand`

For newer assemblies the exact file layout can differ. For example, `hs1`
exposes mapped cytobands via UCSC `gbdb` rather than the old
`goldenPath/<db>/database/cytoBand.txt.gz` pattern:

- `https://hgdownload.soe.ucsc.edu/gbdb/hs1/cytoBandMapped/cytoBandMapped.bb`


## GRCh38 / GATK Note

For Broad/GATK `GRCh38`, use the UCSC `hg38` cytobands.

Useful reference:

- GATK reference-build note:
  - `https://gatk.broadinstitute.org/hc/en-us/articles/360035890951-Human-genome-reference-builds-GRCh38-or-hg38-b37-hg19`

Important caveat:

- the standard cytoband tables apply to the primary assembled chromosomes
  (`chr1`-`chr22`, `chrX`, `chrY`, often `chrM`)
- they do **not** provide meaningful standard cytobands for ALT, decoy, EBV,
  or other auxiliary contigs sometimes present in GATK analysis sets


## Why This Matters

A run can be inconsistent if:

- preprocessing uses an hg38 FASTA
- but segmentation still uses `assembly = "hg19"`

That mismatch means:

- GC windows come from one genome build
- chromosome-arm boundaries come from another

For more detail on that issue, see:

- `refgenome_issue.md`


## Short Version

- Cytobands are annotation, not sequence.
- `sequenza_redesign` uses them for chromosome arms in segmentation.
- Use UCSC `hg19` / `hg38` cytoband tables for the corresponding human builds.
- For GATK `GRCh38`, the correct cytoband source is UCSC `hg38`.
