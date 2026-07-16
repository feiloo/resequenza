# CNV-005 Fix Verification

This evidence set records the 2026-07-15 verification of the CNV-005 fix in
`sequenza_redesign`. It binds the tested source files and WES results to
SHA-256 checksums and retains the small logs needed to interpret the run.
Large inputs, generated seqz data, results, package libraries, and build trees
remain outside Git under `primary_testdata/` and
`ephemeral_build_testdata/`.

## Scope

CNV-005 was the failure of optional fast segmentation on the canonical
`chr1` through `chr22`, `chrX`, and `chrY` names emitted by
`sequenza_core`. The fix now:

- uses one strict chromosome normalizer in cytoband and segmentation paths;
- accepts numeric IDs 1 through 24 and canonical prefixed or prefix-free names;
- maps X and Y consistently and preserves canonical prefixed output;
- rejects unsupported contigs and mixed prefix conventions;
- removes unintended row-count output from `breaks_fast()`.

`test_redesign_equal.sh` was also corrected to isolate the R library used for
partition-manifest validation. Without that isolation, the validator could
load an unrelated stale `sequenza` installation even after both pipelines had
completed successfully.

## Source State

The tests ran from the working tree based on commit
`a445bfa0f5d6f3b32bf12f3ca7eff1068f146ca7`. The fix was not committed when
this evidence was collected. `source-files.sha256` binds every implementation,
test, package documentation, audit documentation, and harness file changed by
the fix. A later Git commit should be treated as the authoritative source
snapshot; the manifest detects any difference from what was tested here.

## Verification Results

- The composed package built successfully and reproducibly regenerated the
  minimized hg38 cytobands with 862 rows.
- `R CMD check --as-cran --no-manual` installed the package and passed
  examples and all package tests: 22 `testthat` blocks, 76 assertions, no test
  failures, warnings, or skips.
- The package check ended with one WARNING and three NOTEs. The warning is the
  pre-existing `sequenza_core_core.o` use of `_exit` and `stderr`; it is not a
  CNV-005 failure. The NOTEs cover package metadata/time checks and unavailable
  online repository indices.
- A full `--as-cran` check was attempted separately. Code, examples, and tests
  passed, but PDF-manual generation could not run because this environment has
  no `pdflatex`. The successful no-manual check is the retained package gate.
- A fresh GRCh38 WES analysis recomputed baseline and redesign analysis
  outputs. Both paths covered all 24 canonical chromosomes and all four
  compatibility outputs are byte-identical.
- Full-WES `breaks.method="fast"` extraction succeeded for all 24 canonical
  chromosomes and returned 194 nonempty segments without unexpected stdout.
- WGS was intentionally skipped. This evidence does not claim WGS coverage.

The fresh CI log ends after the biological work at a partition-manifest
validator error. That error came from the stale R-library selection described
above, not from either analysis. After the harness fix, the validation run
reused the same freshly generated, manifest-validated outputs and passed all
four comparisons. See `logs/ci-wes-fresh.log` followed by
`logs/ci-wes-validation.log`.

## Commands

The full non-WGS CI run used:

```bash
bash ci.sh \
  --threads 8 \
  --memory-max 64G \
  --memory-swap-max 0 \
  --min-free-gb 100 \
  --skip-downloads \
  --skip-package-check \
  --skip-wgs
```

After correcting R-library isolation in the validator, the same command was
rerun with `--no-wipe-wes-cache` to validate and compare the fresh outputs
without repeating the expensive analysis.

The package gate used the composed source tarball and a 64 GiB per-process
fallback limit:

```bash
ulimit -v 67108864
R CMD check --as-cran --no-manual sequenza_3.0.0.tar.gz
```

The host lacked a process-tree limiter, so `ci.sh` also fell back to
per-process `ulimit -v 67108864`. Disk availability remained between 961 and
964 GiB during the WES workflow. `primary_testdata/` was only read and hash
checked.

## Manifests

- `inputs.sha256`: the exact tumor BAM, normal BAM, locally generated BAM
  indexes, GRCh38 FASTA, and FASTA index used by the WES run.
- `build-artifacts.sha256`: the composed source-tarball checksum.
- `source-files.sha256`: source and documentation state exercised by the run.
- `results.sha256`: all eight baseline/redesign compatibility result files.
- `result-inventory.tsv`: logical result names, sizes, row counts, and hashes.
- `run-metadata.tsv`: platform, toolchain, invocation, and scope metadata.
- `logs.sha256`: integrity checks for the retained raw logs, including the full
  check that stopped only at unavailable PDF-manual tooling.

When the local data and outputs are still present, verify them from the
repository root with:

```bash
sha256sum --check verification/cnv005-fix-2026-07-15/inputs.sha256
sha256sum --check verification/cnv005-fix-2026-07-15/build-artifacts.sha256
sha256sum --check verification/cnv005-fix-2026-07-15/source-files.sha256
sha256sum --check verification/cnv005-fix-2026-07-15/results.sha256
sha256sum --check verification/cnv005-fix-2026-07-15/logs.sha256
```

Do not regenerate or overwrite an existing file that fails a checksum. Fail
hard, report the mismatch, and require explicit manual cleanup as specified in
`AGENTS.md`.
