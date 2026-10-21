# HRD local Conda / Nextflow delivery check (2026-10-21)

Scope: real local Conda package creation, installation from an indexed `file:///`
channel, installed CLI contracts and a real single-process Nextflow run. Linux
aarch64 only. No scientific changes, WES/WGS run, distro/container matrix,
publication or clinical validation. The existing scoring source is unchanged:
`src/hrd/R/hrd.R` MD5 `e8ca2468bce1f1ea6ea83b64f1c884b3`.

## Artifact and tools

- `r-scarhrdcore-0.2.0-r46_0.conda`: **76,795 bytes**, no native HRD code.
- SHA-256: `25c7592912298904ec43fd58d92cd1b25b1c7a1d47663565f9321ae84d37d76e`.
- Declared runtime dependencies in the built artifact: `__unix`,
  `r-base >=4.6,<4.7.0a0`. No extra R/Python/caller packages.
- Conda 26.5.3, conda-build 26.5.0, R 4.6.1, Nextflow 26.10.3,
  OpenJDK 21.0.10; existing build-tools environment reused, Nextflow tools
  installed into a separate scratch prefix. No base-environment install.
- Installed R environment approximately 1.4 GiB apparent size including R's
  system/toolchain dependencies; do not confuse the small HRD archive with the
  complete runtime. Cached packages/hardlinks reduce incremental disk use.

## Results

1. `build_hrd_conda.sh` completed real `conda build` including isolated package
   installation/test, then `conda index` and generated `environment.yml` with
   an absolute `file:///` channel and exact HRD version/build.
2. Both recipe CLI smokes passed: generic and ASCAT forms of the same 24-segment,
   22-autosome fixture returned LOH/TAI/LST **2/2/2, sum 6**; format, input hash,
   package version and complete-autosome scope checked.
3. `conda env create --prefix NEW_PREFIX --file environment.yml` succeeded.
   Installed `conda-meta` records the HRD package URL from the local channel
   and the SHA-256 above. This was a distinct prefix, not the build/test prefix.
4. All **19 existing CLI contract tests** passed against that installed command
   from `/tmp`, with only `/usr/bin:/bin` on PATH (no Conda activation). Includes
   generic/Sequenza/ASCAT agreement, argument/input validation, provenance,
   atomic writes, failure preservation and no-add-on-R-library checks.
5. Absolute CLI invocation also passed with `SCARHRD_R_LIB` and `R_LIBS_USER`
   deliberately pointing to nonexistent libraries; the launcher selects its
   own prefix's R and installed package.
6. Real `nextflow run conda_hrd/smoke.nf -with-conda --hrd_env .../environment.yml`
   created **another fresh environment** from the generated YAML, activated it,
   and executed one local process. Its printed `hrd-score` path was inside
   Nextflow's Conda cache. Both generic/ASCAT known-score smokes passed;
   Nextflow reported **1 succeeded, 0 failed, 0 cached**, process exit 0.
7. **6 offline builder-guard tests** passed: help, invalid arguments, missing
   Conda, failed tool preflight, existing output directory and dangling symlink.
   Failure paths create no output or leave existing targets untouched. These
   guards are also wired into `run_hrd_tests.sh`; that full R/scientific suite
   was not rerun for this packaging-only change.
8. Shell syntax checks and `git diff --check` passed.

Initial integration feedback: Nextflow 26's parser rejected a top-level
conditional in the new smoke; it was moved into the workflow before the passing
run. Conda rejected an environment prefix containing spaces before installing;
the successful prefix uses no spaces and this limitation is documented. Neither
failure was replaced by a host-only simulation or counted as a passing run.

## Reproduce

With the build tools installed and activated as described in
[the usage guide](../../conda_hrd/README.md):

```bash
./build_hrd_conda.sh --outdir /absolute/path/to/new-dist
conda env create --prefix /absolute/path/to/new-env --file /absolute/path/to/new-dist/environment.yml
SCARHRD_TEST_RUNNER=/absolute/path/to/new-env/bin/hrd-score \
  SCARHRD_TEST_FIXTURES="$PWD/src/hrd/tests/fixtures/scarhrd-upstream" \
  python3 tests/test-hrd-cli.py
python3 tests/test-hrd-conda.py
nextflow run ./conda_hrd/smoke.nf -with-conda \
  --hrd_env /absolute/path/to/new-dist/environment.yml \
  -work-dir "$PWD/ephemeral_build_testdata/hrd-nextflow-work"
```

Local scratch (not an archive):
`ephemeral_build_testdata/hrd-conda-2026-10-21/` contains the channel, YAML,
package inspection, installation/CLI logs, `nextflow-output-fixed.log`,
`nextflow.log` and `nextflow-work/`. CLI install prefix:
`ephemeral_build_testdata/hrd-conda-install-2026-10-21/`. Nextflow tools:
`ephemeral_build_testdata/hrd-nextflow-tools-2026-10-21/`. Build scratch:
`ephemeral_build_testdata/hrd-conda-build.TlBYZ4/` (Conda cleaned its temporary
prefixes after success). Only this small report is tracked. Free filesystem
space was checked before/during/after (~90 GiB before, ~88 GiB after); no
biological data or large pipeline intermediates were generated.

Other platforms/R minor versions, remote cluster executors and a publicly
hosted channel were **not tested**. `noarch` describes the artifact, not a claim
of a tested OS matrix. The environment YAML pins HRD but is not a complete
transitive-dependency lockfile. Existing scientific/production gates remain open.
