# Design

## Cytobands and Reference Genome Policy

`sequenza_redesign` should package a minimal internal cytoband dataset and rely
on an external reference FASTA.

### Cytobands

The intended workflow for cytobands is:

1. Manually download the upstream cytoband source data
2. Filter and reduce it with a small script to only the information actually
   needed by `sequenza_redesign`
3. Package that reduced data efficiently inside `sequenza_redesign`

This is the right tradeoff here because:

- cytobands are small enough to ship inside the package
- the segmentation layer only needs a minimal subset of the data
- packaging them internally avoids a runtime dependency on remote resources
- it keeps installs and runs more robust and reproducible
- it minimizes package and system dependencies
- it is simple and fast enough for the actual use case

In practice, `sequenza_redesign` only needs the small amount of cytoband
information required to derive chromosome arms for segmentation.

### Manual Cytoband Preparation Workflow

The intended near-term workflow for preparing cytobands for shipping is manual
and minimal:

1. Download the upstream cytoband source file for the pinned build
2. Verify its checksum against a hardcoded checksum stored in this repository
3. Run a small R script that filters the file down to only the fields and rows
   needed by `sequenza_redesign`
4. Package that minimized result into `sequenza_redesign`

The packaging step itself can be refined later. The important part now is to
lock down the preparation path and make the source artifact reproducible.

#### Source download

For the current pinned build, the upstream source should be:

- `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz`

The source artifact should be downloaded manually into a temporary/staging
location, not fetched dynamically at package install time.

#### Checksum verification

The downloaded source file should be verified against a hardcoded checksum kept
in this repository.

That checksum should itself be produced reproducibly:

1. Download the exact upstream file
2. Compute its checksum locally
3. Record that checksum in a small checked-in metadata/config file
4. Fail preparation if the file checksum does not match

This ensures that:

- the upstream artifact is pinned
- rebuilds are reproducible
- unexpected upstream changes are caught explicitly

For now, the exact checksum value and the specific metadata file can be added
when the preparation script is introduced.

#### Minimization step

After checksum verification, an R script should reduce the raw cytoband table
to only the data actually needed by `sequenza_redesign`.

That minimized dataset should keep only what is required for chromosome-arm
derivation, which is roughly:

- chromosome
- band end coordinate
- band label or equivalent arm-identifying field

Anything not needed for the segmentation path should be dropped.

The output should be a small internal data artifact suitable for bundling into
`sequenza_redesign`.

#### Scope boundary

What is in scope now:

- manual download
- checksum verification
- R-based minimization

What is intentionally deferred:

- final packaging automation
- release integration
- multi-build support machinery
- automatic downloads during install/build

### Reference Genome

`sequenza_redesign` should be pinned to a specific reference genome family.

Current intended pinned build:

- `GRCh38` / `hg38`

The policy should allow multiple patches within that build family, but not mix
different genome-build families implicitly.

That means:

- cytoband data packaged in `sequenza_redesign` should correspond to
  `GRCh38` / `hg38`
- the user-supplied preprocessing FASTA should also be a `GRCh38` / `hg38`
  reference

### Why The FASTA Is External

The reference genome itself is too large to package inside `sequenza_redesign`.

So the reference FASTA must:

- be downloaded externally
- be managed outside the package
- be provided explicitly through CLI arguments / workflow arguments

This keeps the package small and practical while still allowing the native
preprocessing layer to compute GC windows from the real reference sequence.

### Summary

Design choice:

- package minimal cytobands internally
- keep the full reference FASTA external

Rationale:

- robust
- low dependency surface
- simple
- efficient enough
- good packaging behavior
