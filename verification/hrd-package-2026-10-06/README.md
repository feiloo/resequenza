# Pure-R HRD package and CLI validation — 2026-10-06

Scope: package the existing segment-only scorer as `scarHRDcore` 0.1.0 and
provide an independently installed `hrd-score` executable. Generic inputs need
no Sequenza installation. No CNV fitting, BAM/pileup preprocessing, WGS, real
container-runtime/distro matrix, clinical classification or publication was run.

Base revision: `32eb23a6a1e61339533b97d12ed1cdc91a0e53db` on `add_scarhrd`, plus
the packaging changes identified in [source.sha256](source.sha256). Local tools:
R 4.5.3, Python 3.13.13, aarch64 Linux. R reports Fedora Linux 42 (Container
Image); that is the supplied workspace identity, **not** a Podman/Docker test.
The declared R minimum is 3.5.0; other R versions/platforms were not tested here.

## Results

| Check | Result |
|---|---|
| Standard source build | Passed; `NeedsCompilation: no`; Imports only bundled `utils`, `tools` |
| `R CMD check --no-manual` | Status OK: no errors, warnings or notes |
| Ordinary full `R CMD check` | Status OK, including PDF manual; not `--as-cran` |
| Installed scoring tests | 17 blocks / 122 assertions, no third-party R dependency |
| Pinned upstream differential | Both human centromere tables, example 25/35/33 sum 93, 24 seeded genomes, deliberate wrapper-bug differences retained |
| Installed R interface tests | Exports/version, attribution notice, launcher generation, no-overwrite/force/symlink/self-overwrite guards |
| Installed CLI | 16/16 contracts passed outside checkout, including concurrent writers, output protection, partial scope and no default add-on packages |
| Checkout CLI wrapper | Same 16/16 contracts passed against the installed library |
| Installer | 9/9 tests, including one-step local build/install and tarball-only installation with no source tree |
| Pipeline gates | 3/3 tests: optional flag, actual embedded autosome gate and early package-load guard; not an end-to-end pipeline run |
| Existing WES final segments | Installed API and external CLI equal upstream internals: LOH 33, TAI 30, LST 25, sum 88 |

`R/hrd.R` is byte-identical to the pre-packaging engine:
MD5 `365f400c17490f2b365f28478e55b53b`. The original oracle source/data/license
and SHA-256 manifest also compare byte-identical across their relocation into
the package. `engine_md5` in CLI output now identifies that source fingerprint,
not an installed lazy-load database. `package_version` is an additional output
column; all existing scoring/validation and atomic-output semantics are retained.

Installer checks include spaces, apostrophes and literal `~+~` in the prefix;
a symlink to the generated launcher; a conflicting R library/environment;
explicit force upgrades; existing artifact refusal; malformed package identity;
symlink target/prefix escapes; protected roots; and a deliberately corrupted
tarball. The corrupt copy fails with expected/actual hashes and a manual
quarantine command, without repairing it or changing the installed launcher.

An initial launcher failed because Rscript encodes spaces in `--file` and
decodes literal `~+~`. The final launcher supplies its exact library through the
child environment and uses `Rscript -e` to load the installed entry point. This
is covered by the quoted-prefix test; it does not need a repository path.
The source fixture move initially dropped a final blank line; the unchanged
SHA-256 manifest caught it and the original source bytes were restored before
the passing runs. No expected SHA-256 was changed to accommodate that error.

One earlier scratch install emitted a warning about the host's missing
`/usr/share/doc/R/html/R.css`. No system R files were changed. The final install
log below and both final package checks contain no such warning; PDF help passed.
This evidence does not certify the host's separately packaged HTML styling.

## Reproduce

```bash
./run_hrd_tests.sh
```

The runner builds a fresh source archive, checks it, installs with tests into
an isolated library, copies the standalone Python CLI tests outside the checkout,
and runs the installed scoring/CLI suites there. Tarball-only installer tests
copy only the helper, archive and checksum into a separate temporary directory.
No third-party packages are downloaded. The normal installed package omits
the oracle/tests; `R CMD INSTALL --install-tests` makes them available for QA.

This passing run's scratch directory was `/tmp/scarhrd-package.SpCUX0`.
The extra full check used:

```bash
cd /tmp/scarhrd-package.SpCUX0/manual-check
R CMD check /tmp/scarhrd-package.SpCUX0/dist/scarHRDcore_0.1.0.tar.gz
```

The [WES check](check-wes-hrd.R) takes an input table, an installed library with
tests, and the generated executable. This run used:

```bash
R_DEFAULT_PACKAGES=base Rscript --vanilla \
  verification/hrd-package-2026-10-06/check-wes-hrd.R \
  ephemeral_build_testdata/wes-correctness.aPU8SC/run/results/tumor_vs_normal_segments.txt \
  /tmp/scarhrd-package.SpCUX0/library /tmp/scarhrd-package.SpCUX0/bin/hrd-score
```

Input identity: SHA-256
`8f3d6f2f155c59335a5af676d3edd98048b334d4f0052245df81b146c72126f4`,
MD5 `3cc8d0defca07d58ef20aa4e45b5596b`. The script fails hard on a mismatch;
it never downloads, repairs or overwrites the cached segments. It verified 380
input rows, 376 autosomal rows, four excluded sex-chromosome rows and an unchanged
input hash after scoring. Regression parity is not biological ground truth.

## Small retained evidence and artifact

- [Full package check](package-check-full.log), [no-manual check](package-check-no-manual.log),
  [build](build.log), [install](install.log).
- [Installed R](installed-r.log), [installed CLI](installed-cli.log),
  [checkout CLI](checkout-cli.log), [installer contracts](installer-tests.log),
  [pipeline gates](pipeline-gates-final.log), [installed WES comparison](installed-wes-final.log).
- [Source identity manifest](source.sha256); verify from the repository root with
  `sha256sum --check verification/hrd-package-2026-10-06/source.sha256`.

Tested artifact: `scarHRDcore_0.1.0.tar.gz`, 34,191 bytes, SHA-256
`c869507c8839a69d8d6706bd48f7faaec29452fc12f5df086ac7204672f85b54`.
A copy plus its checksum is at
`ephemeral_build_testdata/hrd-package.NVSSTI/release/`, not in Git or a public
package registry. The final external test work, including manual checking,
used about 1.5 MiB; free workspace disk remained about 300 GiB. Only these small
text logs/manifests are retained in verification. Ephemeral paths may be cleaned
later and are not a durable archive.

Source-package/CLI packaging is complete locally. A current-code full WES run
with optional HRD, independent HRD truth/sensitivity validation, other R/platform
checks, distribution publication (if desired), containers and WGS remain separate.
