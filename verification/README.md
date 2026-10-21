# Verification Evidence

This directory contains small, Git-tracked validation evidence and manifests
needed to interpret test artifacts, including externally archived historical sets.

Large inputs, generated results, installed dependency trees, and repository
bundles belong under the Git-ignored `external_archive/` staging directory and
must be copied to durable external storage. Do not treat
`ephemeral_build_testdata/` as an archive.
For the current release/WES follow-up the user explicitly excluded large
artifacts: only small reports are retained, and no large archival was performed.
That scoped review does not claim scratch outputs are durably archived.

Current evidence sets:

- [hrd-conda-2026-10-21/](hrd-conda-2026-10-21/README.md): real local Conda
  build/install from an indexed `file:///` channel, 19 installed CLI contracts,
  6 offline build guards and an actual one-process Nextflow/Conda run with
  generic/ASCAT scoring. Linux aarch64 only; no publication or WES/scientific rerun.
- [hrd-container-command-2026-10-21/](hrd-container-command-2026-10-21/README.md):
  removed the fixed entrypoint; real Podman direct CLI, default help and
  Bash-launched generic/ASCAT scoring smokes passed. Not a Nextflow pipeline run.
- [hrd-ascat-2026-10-16/](hrd-ascat-2026-10-16/README.md): native ASCAT segments
  in `scarHRDcore` 0.2.0; clean R package check, 150 assertions, 19 CLI tests
  against both entry points, installer/pipeline gates and real Podman generic/
  ASCAT smoke. Scoring functions unchanged; no real ASCAT cohort or WES rerun.
- [hrd-container-2026-10-16/](hrd-container-2026-10-16/README.md): direct-source
  HRD-only image built and smoke-tested with real Podman/arm64. Non-root CLI
  scored a tiny all-autosome input 2/2/2, sum 6; unavailable-engine preflight
  failed before building. No full scientific suite, WES or distro-matrix rerun.
- [hrd-package-2026-10-06/](hrd-package-2026-10-06/README.md): pure-R
  `scarHRDcore` and installed `hrd-score`; clean ordinary R package check with
  PDF manual, 122 scoring assertions plus R interface checks, 16 CLI contracts
  run against both entry points, 9 installer and 3 pipeline-gate tests. Installed
  API/CLI reproduce cached WES scores 33/30/25, sum 88. No full CNV run,
  container/WGS validation, distribution publication or clinical readiness claim.
- [hrd-integration-2026-10-06/](hrd-integration-2026-10-06/README.md): standalone
  scarHRD-derived scoring, 122 base-R assertions and 17 CLI tests; pinned upstream
  comparisons on both human references and cached WES segments (LOH/TAI/LST
  33/30/25, sum 88). No new full CNV pipeline, WGS, containers or clinical HRD
  validation. Upstream wrapper/input differences are explicitly documented.
- [pre004-ops002-2026-10-06/](pre004-ops002-2026-10-06/README.md): parser and
  worker-lifecycle fixes; 21 real-tool/failure tests passed in five runs,
  2 CTests, 37 focused Python tests, 356 R expectations, and 177,004 read-only
  WES-subset rows matched independent counts. Full strict check: 0 errors,
  1 warning, 3 notes. No full post-fix WES/WGS/container run or large archive.
- [release-wes-2026-10-06/](release-wes-2026-10-06/README.md): full strict package
  check (0 errors, 1 warning, 3 notes; 356 expectations, no skips), review of
  corrected WES differences, exact pileup-to-results repeatability, and bounded
  real-WES upstream BAM comparisons. At that revision, failure tests passed
  9/11 and exposed PRE-004/OPS-002; both are fixed in the newer evidence above.
  Only small evidence retained; no large
  archival, WGS, containers, or biological truth-set claim.
- [wes-correctness-2026-10-06/](wes-correctness-2026-10-06/README.md): fresh
  current-code WES pileup-to-results validation from verified historical
  inputs; independent preprocessing samples, all segment calculations, full
  fitting-grid checks, classified legacy differences, and captured bandwidth
  warnings. No BAM-to-pileup, WGS, container, or biological truth-set claim.
  Subsequent decision (2026-10-06): retain the original bandwidth behavior as a
  [documented limitation](../bug_audit.md#baf-bandwidth-policy-original-behavior-retained).
  The evidence snapshot's pending policy question is superseded by that
  decision; its README, logs, outputs, and hash manifests are unchanged.
- `cnv005-fix-2026-07-15/`: package, full-WES equality, and
  full-WES fast-segmentation evidence for the CNV-005 chromosome handling fix.
  "Current head" in that evidence refers to its July collection revision.
- `legacy-wes-parity-2026-07-03/`: the completed GRCh38 SEQC WES comparison
  between the adapted Sequenza 3.0.0 baseline and the rewrite.

Each evidence set documents its scope and limitations. In particular, a
historical parity result must not be represented as verification of a later
source revision.
