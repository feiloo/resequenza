# Native ASCAT input — 2026-10-16

`scarHRDcore` 0.2.0 adds `--format ascat`, `hrd_read_segments(..., format =
"ascat")` and `hrd_from_ascat()`. Standard final segment columns are mapped by
name; total CN is `nMajor + nMinor`. No ASCAT package dependency, purity/ploidy
input, rounding or missing-call imputation is added. Sample identifiers and
coordinates are preserved, with the existing shared scoring validation.

`./run_hrd_tests.sh` exited 0 using an isolated source archive and installation
outside the checkout (`/tmp/scarhrd-package.IOWnIo`, 888 KB including logs).
R 4.5.3 on Linux/arm64:

- [Ordinary package check](package-check.log): `R CMD check --no-manual`,
  0 errors, warnings or notes; not a CRAN submission or PDF manual check.
- [Installed R tests](installed-r.log): 19 blocks / 150 assertions, exported
  API/launcher checks and existing upstream parity on 24 seeded genomes.
- [Installed CLI](installed-cli.log) and [checkout wrapper](checkout-cli.log):
  19 tests each. Added ASCAT/generic equality on GRCh37 and GRCh38, multi-sample
  IDs including `001`/quotes, reordered columns, ignored raw/purity columns,
  sex-chromosome exclusion, source-file hashes and invalid-input/output safety.
- [Installer](installer-tests.log): 9 tests; [pipeline gates](pipeline-gates.log):
  3 tests. No full CNV fitting or WES run.

`./build_hrd_container.sh` exited 0 with actual remote Podman/arm64; it reused
the existing Debian/R base layers and installed the changed source directly.
The non-root CLI scored the same 24-segment, all-autosome fixture in generic
and ASCAT formats: LOH/TAI/LST **2/2/2**, sum **6**, with no network and a
read-only root filesystem. [Full build/smoke output](container-build-and-smoke.log).
Image `localhost/scarhrdcore:latest`:
`d017dcd0a0e54d87bcda61e5a27c6e6283941e59a0490f3b7f5e2e4e44cd1004`,
248,318,403 bytes. Remote-runtime ambient-capability warnings did not prevent
the build or smoke; no security flags were relaxed. Docker was not tested.

The scoring/adapter source fingerprint is
`e8ca2468bce1f1ea6ea83b64f1c884b3`. Function-body/formal and constant comparisons
against the prior revision confirmed that all existing functions except reader
dispatch are unchanged, including scoring, normalization, centromeres and the
Sequenza adapter. Method ID remains `scarHRD-segments-v1`.

ASCAT cases are synthetic or schema transformations of existing fixtures,
not an independently validated ASCAT patient cohort. This is input-format and
regression evidence, not clinical validation or a WES/distro-matrix claim.
Historical 0.1.0 reports and their hashes are unchanged.
