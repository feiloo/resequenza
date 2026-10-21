# scarHRDcore: pure-R package and standalone CLI

Small, offline, base-R derivative of [scarHRD](https://github.com/sztup/scarHRD),
pinned to `c98f8bc42ed0810393a98677d415114360616725` (upstream version 0.1.1).
Computes HRD-LOH, telomeric allelic imbalance (TAI), large-scale transitions
(LST), and their unadjusted sum. This is **not a clinical HRD classifier**.
No positivity cutoff, treatment recommendation, or clinical validation is implied.

The boundary is an allele-specific **segment table**, not seqz, BAM, pileup,
BAF, or an R Sequenza object. There is no dependency on Sequenza, copynumber,
data.table, Python, a compiler, or network access at scoring time. Only Rscript
and the packages shipped with R (`utils`, `tools`) are used by the CLI.
`scarHRDcore` is a separate package, not the original `scarHRD` package or a
drop-in replacement for its API. `R/hrd.R` contains the scorer and input adapters.
Version 0.2.0 adds ASCAT input without changing the scoring algorithm; its source
fingerprint changes because that file also contains the adapters.

## Install and distribute

From this checkout, install into a writable, dedicated prefix:

```bash
./install_hrd.sh --prefix "$HOME/.local"
"$HOME/.local/bin/hrd-score" --version
"$HOME/.local/bin/hrd-score" --help
```

The Linux convenience helper builds a source archive, installs the package in
`PREFIX/lib/R/library`, then generates `PREFIX/bin/hrd-score`. It needs R/Rscript,
Bash, `tar` and GNU core utilities (`realpath`, `sha256sum`); it downloads nothing,
does not need root, and does not edit your PATH or R configuration. Existing
installs require explicit `--force`; symlink targets and protected prefixes
are refused. A generated launcher pins its absolute installed library and works
outside this checkout, including paths containing spaces/apostrophes. Regenerate
it with `hrd_install_cli()` if the library moves. Scoring only needs Rscript and
a POSIX shell, not the build/install helpers.

To make a distributable artifact without installing:

```bash
./build_hrd.sh --outdir /path/to/new-dist
# scarHRDcore_0.2.0.tar.gz and scarHRDcore_0.2.0.tar.gz.sha256
./install_hrd.sh --prefix /path/to/hrd \
  --tarball /path/to/new-dist/scarHRDcore_0.2.0.tar.gz
```

The builder refuses to overwrite existing artifact paths. The installer checks
the SHA-256 sidecar when present; a mismatch fails without replacing/rebuilding
anything and prints the expected/actual hash and a manual quarantine command.
Distribute both files. Without a sidecar there is no checksum verification;
only install trusted source archives (R installation executes package code).
The helper's `--tarball` route works without the checkout or source tree.

Standard R tools also work; `src/hrd/` is a complete standalone source package:

```bash
R CMD build src/hrd
mkdir -p /path/to/r-library
R CMD INSTALL --library=/path/to/r-library scarHRDcore_0.2.0.tar.gz
Rscript --vanilla -e 'library(scarHRDcore, lib.loc="/path/to/r-library"); scarHRDcore::hrd_install_cli("/path/to/bin")'
```

Or, in R, install a trusted tarball with
`install.packages("scarHRDcore_0.2.0.tar.gz", repos=NULL, type="source", lib="/path/to/r-library")`.
There is no compilation and no third-party R dependency. Declared minimum R is
3.5.0; the current packaging checks were run on R 4.5.3/Linux. This is a local
source distribution, not a CRAN/Bioconductor/Conda publication.

## Local Conda package / Nextflow

With `conda-build` and `conda-index` installed in a dedicated build environment:

```bash
./build_hrd_conda.sh --outdir "$PWD/ephemeral_build_testdata/hrd-conda-local"
conda env create --prefix /path/to/new-hrd-env \
  --file "$PWD/ephemeral_build_testdata/hrd-conda-local/environment.yml"
/path/to/new-hrd-env/bin/hrd-score --help
```

This builds `r-scarhrdcore` directly from source, runs tiny generic/ASCAT CLI
smokes, and produces an indexed local `file:///` channel plus an environment
YAML. Use that YAML in a Nextflow process's `conda` directive, with
`-with-conda`; installing HRD into `base` is not a substitute for declaring the
process dependency. No upload or base-environment install is performed.
See [Conda build/install, Nextflow and later hosting](../../conda_hrd/README.md)
for commands, runtime constraints and the reusable Nextflow smoke.

## Small standalone container

From the repository root:

```bash
./build_hrd_container.sh
podman run --rm localhost/scarhrdcore:latest hrd-score --help
podman run --rm localhost/scarhrdcore:latest /bin/bash -uec 'hrd-score --version'
# Alternative engine/name:
./build_hrd_container.sh --runtime docker --tag scarhrdcore:local
```

The image has **no fixed entrypoint**. Supply `hrd-score` explicitly, or run
`bash`, `Rscript`, or another command normally. With no command, it defaults to
`hrd-score --help` via `CMD`. Workflow task scripts can call `hrd-score` on PATH
without an `--entrypoint` workaround. Rebuild older images to use this convention.

One build stage installs directly from `src/hrd/`: no tarball step, host R,
compiler, Python, Sequenza stack, or extra R packages. The restricted build
context excludes tests, repository data and caches. Debian slim plus `r-base-core`
provides the runtime; the tested arm64 image is about 248 MB uncompressed.
The base image is digest-pinned; Debian package updates are not snapshot-pinned,
so builds are not bit-for-bit reproducible. Building needs network access;
scoring does not. No image is published automatically.

The helper checks the actual Podman/Docker engine before building and fails
on errors, with no host/chroot fallback. It checks direct `hrd-score` invocation,
the default help command and a Bash-launched known-score input in both generic
and ASCAT formats through the containerized CLI, with networking disabled,
a read-only root filesystem and small writable temporary mounts. This is a
command-dispatch/scoring smoke, not an end-to-end Nextflow run.
The default image user is non-root UID/GID 65532. For local rootless Podman,
map your user to access inputs and write outputs in an existing `hrd-data/` directory:

```bash
podman run --rm --network none --userns=keep-id --user "$(id -u):$(id -g)" \
  -v "$PWD/hrd-data:/data:Z" localhost/scarhrdcore:latest \
  hrd-score --input /data/segments.tsv --format generic --assembly hg38 \
  --output /data/hrd.tsv
```

`:Z` relabels that dedicated directory for SELinux. For Docker, omit
`--userns=keep-id`. Bind-mount paths belong to the **engine host**, which may
differ from the client with a remote runtime. The build helper's smoke uses
stdin and temporary mounts, so it also works with a remote engine.
Real Podman/arm64 validation is recorded in the
[command-dispatch smoke evidence](../../verification/hrd-container-command-2026-10-21/README.md)
and [initial container smoke](../../verification/hrd-container-2026-10-16/README.md);
Docker and other architectures have not been tested here.

## Run

Using the installed CLI on already-computed resequenza or Sequenza results
(add its bin directory to PATH, or use the absolute executable path):

```bash
hrd-score --input out/results/case_segments.txt \
  --format sequenza --sample-id case --assembly hg38 \
  --output out/results/case_hrd.tsv
```

For final ASCAT `.segments.txt` output, no conversion or purity/ploidy file is needed:

```bash
hrd-score --input case.segments.txt --format ascat \
  --assembly hg38 --output case.hrd.tsv
```

Use `--assembly hg19` for GRCh37. Sample IDs come from the input's `sample`
column; do not supply `--sample-id`. In the container, invoke `hrd-score` with
the same arguments (mount the input/output directory as above). Existing 0.1.0
installations/images must be upgraded or rebuilt to recognize `ascat`.

For another caller, map its allele-specific segment columns to the generic
schema below (the caller need not use Sequenza at all):

```bash
hrd-score --input allele_specific_segments.tsv \
  --format generic --assembly grch37 --output hrd.tsv
```

Omit `--output` for TSV on stdout. The parent directory must already exist;
replacing an existing output requires `--force`. Validation happens before
writing, and a complete same-directory temporary file is atomically published
(a no-overwrite hard link; `--force` uses rename). The output filesystem must
support that operation; racing non-force writers cannot overwrite each other. A failed
replacement leaves the previous output intact; check exit status and its input
hash rather than treating an older file as a successful new result.

The checkout compatibility wrapper `./run_hrd.sh` now uses the installed package,
not source files. For a prefix install, select its library explicitly:

```bash
export SCARHRD_R_LIB="$HOME/.local/lib/R/library"
./run_hrd.sh --version
# Then append --hrd to your normal ./run_sequenza_redesign.sh invocation.
```

`--hrd` runs this same scoring API after final copy-number calling. It checks
that the package can load before preprocessing/fitting; it does not silently
install it. `--chromosome-selection canonical24` is
recommended. HRD is off by default and changes neither CNV fitting nor caches.
With `--hrd`, the manifest must contain 22 selected, analyzable autosomes before
CNV fitting starts; final segments must also contain all 22. The result is
`results/<sample>_hrd.tsv`, deliberately regenerated (`--force`) from that run's
segments. An HRD failure fails the overall command; CNV outputs remain available.
No partial-score switch is exposed through the production CNV pipeline.

## Input contract

Generic TSV header (named columns, not positional; extra columns are ignored):

```text
SampleID	Chromosome	Start_position	End_position	total_cn	A_cn	B_cn
```

- One or multiple samples; no missing sample IDs, control characters or
  surrounding whitespace. Quoted TSV fields are supported, multiline fields are
  not. A `ploidy` column from scarHRD input may remain but is not used: these
  three unadjusted metrics use segment calls and the TAI chromosome-modal CN.
- Human GRCh38 (`hg38`, `grch38`) or GRCh37 (`hg19`, `hg37`, `grch37`), explicitly
  selected, case-insensitive. No build inference/liftover. GRCh37 support here
  does not broaden the production resequenza pipeline's hg38-only contract.
- Chromosomes `1..22`, `X/Y` or `23/24`, with or without `chr`. Labels are
  normalized; unknown contigs are errors. X/Y are explicitly excluded from all
  three metrics and their excluded row count is reported. Missing X/Y allele
  calls are allowed (e.g. male Sequenza output); missing autosomal calls are not.
- Coordinates are in base pairs, default **1-based closed**. For a BED-like table explicitly
  specify `--coordinates 0-based-half-open`; start is converted to start + 1.
  Coordinates must be finite integers, positive after conversion, and ordered
  within each interval. Duplicate/overlapping intervals within a sample and
  chromosome fail, including a shared endpoint in closed coordinates.
- Autosomal copy numbers must be finite integers in `0..200` with
  `total_cn == A_cn + B_cn`. A/B are treated as unordered and normalized to
  major/minor. No rounding, missing-value imputation, segmentation, CN inference,
  or guessing subclonal/fractional calls. Convert another caller's schema, not
  its scientific estimates, to satisfy this interface.
- Input rows may be shuffled; scoring uses deterministic sample, numeric
  chromosome and start order. Missing autosomes fail by default. Explicit
  `--allow-partial` is for restricted-scope exploration/tests: it warns and labels
  each affected result `partial_autosomes` with its missing chromosomes.

The Sequenza adapter requires `chromosome`, `start.pos`, `end.pos`, `CNt`, `A`,
`B` plus an explicit `--sample-id`. It does not load Sequenza or refit anything.

The ASCAT adapter (`--format ascat`, `hrd_from_ascat()`) requires the standard
[ASCAT segment columns](https://github.com/VanLoo-lab/ascat/blob/master/ASCAT/R/ascat.runAscat.R):
`sample`, `chr`, `startpos`, `endpos`, `nMajor`, `nMinor`. It maps sample and
coordinates directly, sets `A_cn = nMajor`, `B_cn = nMinor`, and computes
`total_cn = nMajor + nMinor`. Column order does not matter, extra columns are
ignored, and one or multiple samples are supported. Use the final integer
allele calls, not fractional raw estimates; balanced/neutral segments must be
kept. Standard ASCAT positions use the default 1-based closed convention.
The [purity/ploidy summary](https://github.com/nf-core/modules/blob/master/modules/nf-core/ascat/main.nf)
is not read, and cannot substitute for segment data. No purity correction,
ploidy scaling, rounding, missing-call imputation or assembly inference is
performed. All shared validation rules above remain in force.

## Preserved scoring rules and limitations

The human centromere coordinates are the exact small tables shipped upstream.
No cytoband or reference downloads occur at runtime. The core follows upstream's
internal allele-specific algorithms, not every bug in its public file wrapper;
see [provenance and intentional differences](inst/UPSTREAM.md).

- Length is **end - start**, not inclusive base count, to retain scarHRD's
  threshold behavior after coordinate conversion.
- LOH: merge loss states across changes in positive major CN, count spans
  **>15 Mb**, exclude homozygous deletions and chromosomes whose observed
  segments all have zero minor CN.
- TAI: after merging, retain spans **>=1 Mb**. Infer length-weighted modal
  **total** CN per chromosome (excluding CN 0), then apply upstream's even/odd
  modal-CN imbalance rule. Count imbalanced first/last retained segments only
  when confined beyond their respective centromere boundaries. Whole-chromosome
  imbalance is not a telomeric event. Modal ties use first occurrence in the
  deterministic sample-wide chromosome/position order.
- LST: split at centromeres, iteratively remove spans **<3 Mb** and remerge,
  then count adjacent spans each **>=10 Mb** with separation **<3 Mb**. The
  exact 3 Mb gap is excluded, matching the implementation rather than loosely
  worded descriptions of the method.

Important inherited assumptions: equal successive allele states are merged
across gaps; LST extends innermost observed arm segments to centromere edges;
TAI uses the first/last observed segments as telomeric proxies, not measured
distance to the actual telomeres. No chromosome-end coverage/assembly detection
or clinical QC is performed. Thus `all_autosomes` certifies chromosome presence,
**not** adequate genome coverage. Use genome-wide allele-specific segmentation
(WES/WGS), not sparse panel/gene segments; do not invent neutral calls to fill
missing regions. Partial scores are not comparable to a genome-wide HRD sum.
Segmentation, coverage, purity, ploidy and subclonality can affect these scores.

## R API and outputs

```r
library(scarHRDcore, lib.loc = "/path/to/r-library")
segments <- hrd_read_segments("segments.tsv", format = "generic")
scores <- hrd_score(segments, assembly = "grch38")
# Or adapt an in-memory Sequenza result without loading its package:
# segments <- hrd_from_sequenza(result_table, sample_id = "case")
# Or: segments <- hrd_read_segments("case.segments.txt", format = "ascat")
# Or: segments <- hrd_from_ascat(ascat_segment_data_frame)
# help("hrd_score", package = "scarHRDcore")
```

One output row per sample: `HRD_LOH`, `TAI`, `LST`, `HRD_sum`, assembly, scope,
autosome/missing/excluded-row counts, method version and upstream commit.
CLI output adds input format/coordinate convention, input/engine MD5 hashes and
`package_version`. `engine_md5` identifies the scoring/adapter source at build time,
not the installed lazy-load database; the builder verifies that fingerprint.
These are content identities, not security signatures. R API scoring performs no file
writes. Keep these fields with the scores; identical numbers alone do not show
that two runs used the same segmentation or algorithm.

## Tests and current validation

```bash
./run_hrd_tests.sh
```

Offline, small tests require the build/install tools above and Python 3
(standard-library `unittest`). They build a fresh archive, require a clean
`R CMD check --no-manual`, install it into an isolated library outside the
checkout, then exercise the installed R API and CLI. They also check tarball-only
installation, upgrades, path quoting, checksum failures, symlink protections and
the checkout wrapper. Artifacts/logs stay in a fresh small `/tmp/scarhrd-package.*`
directory, printed by the runner. No CNV fitting or large downloads occur.
The tests cover hand-calculated thresholds, validation, adapters,
multi-sample behavior, upstream parity on 24 seeded genomes across both builds,
upstream-wrapper regression cases, the actual pipeline prefit presence check,
and CLI output/error/concurrent-writer contracts. Checked-in
upstream test sources/data are checksum-pinned; none are used at runtime.
Algorithm and R interface tests are in the source package's `tests/` and run
under ordinary `R CMD check` without Python or this checkout. They are omitted
from normal installations; `R CMD INSTALL --install-tests` includes them.

The [0.2.0 ASCAT checks](../../verification/hrd-ascat-2026-10-16/README.md)
cover generic/ASCAT score equality on both assemblies, sample identities,
invalid-input rejection and original-file provenance, plus a real Podman smoke.
They use synthetic/schema-transformed fixtures, not a real ASCAT patient cohort.

See [package evidence](../../verification/hrd-package-2026-10-06/README.md) and
[original integration evidence](../../verification/hrd-integration-2026-10-06/README.md).
Current evidence includes scoring the existing 380-row WES segment table and
agreement with upstream internals, **not** a fresh WES CNV run or biological
HRD truth-set validation. The standalone container smoke above is a delivery-path
check, not a rerun of this scientific suite. WGS, full resequenza container
validation and diagnostic cutoffs remain separate.
