# Verification Evidence

This directory contains small, Git-tracked evidence needed to interpret and
verify externally archived test artifacts.

Large inputs, generated results, installed dependency trees, and repository
bundles belong under the Git-ignored `external_archive/` staging directory and
must be copied to durable external storage. Do not treat
`ephemeral_build_testdata/` as an archive.

Current evidence sets:

- `cnv005-fix-2026-07-15/`: current-head package, full-WES equality, and
  full-WES fast-segmentation evidence for the CNV-005 chromosome handling fix.
- `legacy-wes-parity-2026-07-03/`: the completed GRCh38 SEQC WES comparison
  between the adapted Sequenza 3.0.0 baseline and the rewrite.

Each evidence set documents its scope and limitations. In particular, a
historical parity result must not be represented as verification of a later
source revision.
