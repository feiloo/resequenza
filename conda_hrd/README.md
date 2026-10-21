# Local Conda package and Nextflow

Package name: **`r-scarhrdcore`**. R package: `scarHRDcore`. Command: `hrd-score`.
This is the small standalone scorer, not the upstream `r-scarhrd` package or
the full resequenza pipeline. Its only runtime package dependency is `r-base`
(plus Conda's `__unix` platform marker). No additional R packages, Python or
caller dependencies are requested. R's own Conda dependency tree is larger
than this package and can include compiler/toolchain packages.

## Build once

Use a separate build-tools environment, not your base environment:

```bash
conda create -n scarhrd-build --override-channels -c conda-forge conda-build conda-index
conda activate scarhrd-build
./build_hrd_conda.sh --outdir "$PWD/ephemeral_build_testdata/hrd-conda-local"
```

Or pass `--conda /absolute/path/to/build-env/bin/conda`. The helper also needs
Bash, Python 3 and `sha256sum`; no host R or source tarball is required.
It installs directly from `src/hrd/`, checks the scoring-source fingerprint,
builds and tests the package, then indexes a local channel. Generic and ASCAT
CLI smokes must both produce LOH/TAI/LST **2/2/2, sum 6**. Errors fail the build;
there is no host-install fallback, upload, or installation into base.

The output directory must not already exist (omit `--outdir` for a fresh
temporary name). It contains:

```text
channel/noarch/r-scarhrdcore-0.2.0-r46_0.conda
channel/noarch/SHA256SUMS
channel/noarch/repodata.json       # plus Conda's other index files
environment.yml                  # absolute file:/// channel URL + exact HRD build
```

Build scratch is retained separately under `ephemeral_build_testdata/`; its
path is printed. Network access is normally needed for Conda tools and R;
scoring is offline. The recipe builds against R 4.6 and pins the installed
runtime to that minor series. It is `noarch: generic` (no native HRD code),
with a POSIX launcher: Unix only, not Windows. Other R minor series require a
recipe update/rebuild. Only actually tested platforms are listed in the
[validation evidence](../verification/hrd-conda-2026-10-21/README.md).

## Install locally

```bash
conda env create --prefix /absolute/path/to/new-hrd-env \
  --file /absolute/path/to/hrd-conda-local/environment.yml
conda activate /absolute/path/to/new-hrd-env
hrd-score --input case.segments.txt --format ascat --assembly hg38 --output case.hrd.tsv
```

The generated YAML uses `file:///absolute/path/to/channel` as a **channel**,
alongside `conda-forge` for R and its dependencies; `nodefaults` excludes
implicit default channels. The URL points to the channel root, not `noarch/`
or the individual `.conda` archive. Paths containing spaces are URL-encoded.
An equivalent package-name install is:

```bash
conda create -n hrd --override-channels \
  -c file:///absolute/path/to/hrd-conda-local/channel -c conda-forge \
  r-scarhrdcore=0.2.0=r46_0
```

Do not use a lone archive `file:///.../*.conda` as the process environment:
explicit package-file installs do not solve the full R dependency tree.
Use the indexed channel + package name, or the generated YAML.
Use an environment prefix without spaces (current Conda rejects them).
The installed launcher selects its own environment's R and R library, so
`/absolute/path/to/new-hrd-env/bin/hrd-score --help` also works without activation.
Invoke that actual path rather than making an external symlink to the launcher.

## Nextflow

Reference the generated YAML from a process and enable Conda:

```groovy
// main.nf
process SCORE_HRD {
    conda '/absolute/path/to/hrd-conda-local/environment.yml'
    input:
    path segments
    output:
    path 'hrd.tsv'
    script:
    """
    hrd-score --input "${segments}" --format ascat --assembly hg38 --output hrd.tsv
    """
}
```

Run your pipeline with `nextflow run main.nf -with-conda` (or set
`conda.enabled = true`). The YAML path must end in `.yml` or `.yaml`.
The reusable, tiny integration smoke is:

```bash
nextflow run ./conda_hrd/smoke.nf -with-conda \
  --hrd_env /absolute/path/to/hrd-conda-local/environment.yml \
  -work-dir "$PWD/ephemeral_build_testdata/hrd-nextflow-work"
```

**Installing HRD into Conda's `base` does not declare it as a process dependency.**
Nextflow creates and activates a separate environment for the process. Do not
rely on accidental PATH inheritance from base. Alternatively, preinstall a
dedicated environment and use `conda '/absolute/path/to/hrd-env'` in the process;
Nextflow then uses that existing prefix. Using base explicitly is possible but
couples the workflow to a mutable, shared environment and is not recommended.

For cluster runs, the YAML/channel must be accessible where environments are
created, and the installed environments must be visible to the workers
(configure `conda.cacheDir` on shared storage). `file:///` is a local/shared
filesystem URL, not a way to distribute files to remote machines. Conda support
is not available with executors that use remote object-storage work directories,
such as AWS Batch. See [Nextflow's Conda documentation](https://docs.seqera.io/nextflow/conda).

## Move or publish later

Keep artifacts immutable: use a new package version or increment both the
recipe build number and `r46_N` build string when packaging changes. Do not
replace an archive under an existing name; Nextflow and Conda cache environments
and packages. Before copying a channel, verify `sha256sum -c SHA256SUMS` from its
`noarch/` directory. A mismatch is an error to investigate, not permission to
rebuild or overwrite that cached artifact.

To move the local channel, copy it intact and update the absolute channel URL
in `environment.yml`. To host it, put the package in a channel's `noarch/`
directory, run `conda index` on that channel root and serve the indexed tree
over HTTPS (or publish through your chosen Conda repository). Replace only the
channel URL in the YAML. A hosted source-build recipe would additionally need
an immutable source URL + SHA-256 instead of this checkout-relative source path.
Nothing here publishes or registers the package automatically.
See [Conda's custom-channel guide](https://docs.conda.io/projects/conda/en/stable/user-guide/tasks/create-custom-channels.html).

The YAML pins HRD's version/build, not every transitive R dependency. For a
release requiring full environment reproducibility, additionally lock the
resolved dependencies for each target platform; this helper is not a lockfile
generator. Scientific input requirements and limitations remain in the
[HRD README](../src/hrd/README.md).

Offline build-helper failure/no-overwrite guards run with
`python3 tests/test-hrd-conda.py` and are included in `./run_hrd_tests.sh`.
They do not substitute for the real package-build or Nextflow smokes above.
