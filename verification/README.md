# Verification Evidence

This directory contains small, Git-tracked evidence needed to interpret and
verify externally archived test artifacts.

Large inputs, generated results, installed dependency trees, and repository
bundles belong under the Git-ignored `external_archive/` staging directory and
must be copied to durable external storage. Do not treat
`ephemeral_build_testdata/` as an archive.

Current evidence sets:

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
