# Conda/Bioconda Package Smoke

This folder contains a local Bioconda-style package build/test harness for the
redesigned `sequenza` R package.

Run from the repository root:

```bash
bash conda_bioconda/build_test_bioconda_package.sh
```

Keep the generated package and local conda channel for manual installation:

```bash
bash conda_bioconda/build_test_bioconda_package.sh --keep-workdir
```

The script prints the kept workdir at the end. Install the built package from
that workdir's indexed local channel:

```bash
WORKDIR="ephemeral_build_testdata/conda_bioconda/build-test.XXXXXXXX"
conda create -n sequenza-redesign \
  --override-channels \
  -c "file://${PWD}/${WORKDIR}/conda-bld" \
  -c conda-forge \
  -c bioconda \
  r-sequenza=3.0.0
```

For an existing environment, use:

```bash
conda install -n sequenza-redesign \
  --override-channels \
  -c "file://${PWD}/${WORKDIR}/conda-bld" \
  -c conda-forge \
  -c bioconda \
  r-sequenza=3.0.0
```

Prefer installing from the local `conda-bld` channel instead of directly from
the `.conda` artifact path, because the local channel includes `repodata.json`
and lets the solver resolve the matching R and runtime dependencies.

The script:
- composes the CRAN-style `sequenza_redesign` source with bundled `sequenza_core`
- writes a temporary Bioconda-style `r-sequenza` recipe
- builds the conda package with `conda-build`
- installs the built package into a clean conda environment
- verifies that R can load `sequenza`, packaged cytobands, and the registered
  native `sequenza_core` symbol

The generated recipe pins the conda-build R variant to `r_base: 4.6`.

All generated files are placed in a temporary directory under
`ephemeral_build_testdata/conda_bioconda/` and are removed on success by default.
Use `--keep-workdir` to inspect the generated recipe, conda package, build logs,
and test environment.
