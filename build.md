# Build

## Manual Cytoband Preparation Workflow

This workflow prepares the cytoband source data that will later be packaged
into `sequenza_redesign`.

Current target build:

- `GRCh38` / `hg38`

Current upstream source:

- `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz`

Committed source artifact in this repo:

- `sequenza_redesign/cytobands/source/hg38/cytoBand.txt.gz`

Pinned checksum file:

- `sequenza_redesign/cytobands/source/hg38/cytoBand.txt.gz.sha256`

Preparation script:

- `sequenza_redesign/data-raw/prepare-cytobands.R`

Wrapper build script with targets:

- `build_sequenza_redesign.sh`

This is intentionally a manual workflow for now. The later packaging automation
can be added on top of this.

## Build Targets

The current wrapper script exposes these targets:

- `build-sequenza-core`
- `prepare-cytobands`
- `merge-minimized-cytobands`
- `build-sequenza-redesign`

Examples:

```bash
bash build_sequenza_redesign.sh build-sequenza-core
bash build_sequenza_redesign.sh prepare-cytobands
bash build_sequenza_redesign.sh merge-minimized-cytobands
bash build_sequenza_redesign.sh build-sequenza-redesign
```

### 1. Download the upstream cytoband file

Download the raw UCSC source file into a temporary or staging location.

Example:

```bash
mkdir -p ephemeral_build_testdata/cytobands
curl -L \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz \
  -o ephemeral_build_testdata/cytobands/cytoBand.hg38.txt.gz
```

### 2. Calculate the checksum

Compute a checksum for the downloaded source artifact.

Example:

```bash
sha256sum ephemeral_build_testdata/cytobands/cytoBand.hg38.txt.gz
```

The current pinned checksum is stored in:

- `sequenza_redesign/cytobands/source/hg38/cytoBand.txt.gz.sha256`

### 3. Verify the checksum against the pinned value

Before using the file, verify that the checksum matches the hardcoded pinned
checksum stored in this repository.

The intended rule is:

- if checksum matches: continue
- if checksum does not match: stop and treat the source artifact as changed

The current wrapper script performs this verification automatically in the
`prepare-cytobands` target.

### 4. Run the R minimization script

Run a small R script that reduces the raw cytoband table down to only the data
needed by `sequenza_redesign`.

The minimized output should contain only what is necessary for chromosome-arm
derivation, roughly:

- chromosome
- band end coordinate
- band label or equivalent arm-identifying field

The current script is:

- `sequenza_redesign/data-raw/prepare-cytobands.R`

The important build rule is:

- start from the verified UCSC source file
- minimize it with an R script
- keep only the fields actually used by the segmentation code

### 5. Stage the minimized data for packaging

The minimized result should then be staged as the internal cytoband data
artifact to be bundled into `sequenza_redesign`.

The current wrapper script stages the minimized artifact into the staged
package build under:

- `R/hg38-cytobands-minimal.R`

The staged package build lives under:

- `ephemeral_build_testdata/sequenza_redesign_build/stage/sequenza_redesign`

The built source tarball is written under:

- `ephemeral_build_testdata/sequenza_redesign_build/dist`

What matters at this stage is that the data artifact is:

- derived from a pinned upstream file
- checksum-verified
- minimized deterministically
- byte-identical to the committed generated R source

Both `build_sequenza_redesign.sh` and
`compose_sequenza_redesign_cran_bundle.sh` enforce this through the shared
`scripts/prepare_packaged_cytobands.sh` helper. The helper writes through a
temporary file and commits the generated artifact only after the source
checksum and generated SHA-256 checks pass.

## Reference FASTA

The reference FASTA is not part of this packaging workflow.

Policy:

- do not package the full reference genome in `sequenza_redesign`
- download it externally
- provide it explicitly through CLI / workflow arguments

Reason:

- the FASTA is too large to ship inside the package
- only the small cytoband metadata should be bundled
