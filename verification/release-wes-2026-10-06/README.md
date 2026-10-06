# Release checks and WES follow-up — 2026-10-06

Requested scope: (1) fresh strict package check and review, (2) review the
corrected WES evidence without large-artifact archival, and (3) repeatability,
bounded upstream validation, and small malformed/interruption/resource tests.
No WGS, container tests, biological truth benchmark, or bandwidth change.

Outcome: the strict check completed with findings; WES review, numerical
repeatability, and bounded upstream comparisons passed. The new failure suite
is **not green**: 9/11 passed, with PRE-004 and OPS-002 newly open. This is not
a production-release approval.

## Source and environment

Source HEAD: `b9e1ae21471fec0cdddb0f96c725fdce3a598b7d`. R and native source
hashes match the previous October WES evidence exactly (application source
`1cb87d8`, last application fix `196bd9e`). Application code was not changed;
this follow-up adds validation scripts, regression tests, and documentation.

This is the existing local aarch64 Fedora-labelled environment, R 4.5.3,
GCC 15.2.1, samtools/HTSlib 1.23.1, Python 3.13.13. It is **not** a new
Podman/Docker distro run. See `reports/check-session-info.txt` and
`reports/check-rpm-versions.txt` for queried versions.

The first composition command used `--check-lib /usr/lib64/R/library`.
With `R_LIBS_SITE` hidden, its dependency probe could not load the installed
test environment and automatically installed CRAN testthat 3.3.2 plus
dependencies into that system R library. This was not an isolated dependency
install. It also hid `crayon`, producing four skipped expectations, and the
full check failed because TeX was absent. The failed log is retained.

For the final checks, `check-library/` in scratch exposes packages from both
`/usr/lib64/R/library` and `/usr/share/R/library` through symlinks, with lib64
precedence. Check tools were installed with DNF weak dependencies disabled:
`texlive-latex`, `texinfo-tex`, `texlive-inconsolata`,
`texlive-collection-fontsrecommended`, `diffutils`, `tidy`, and `pandoc`, plus
their dependencies (399 packages). `reports/check-tools-install.log` records
that environment change. No dependency tree is copied into this evidence set.

## 1. Strict package check and findings review

Fresh source bundle:

```bash
bash compose_sequenza_redesign_cran_bundle.sh \
  --workdir "$work/package" --check-lib /usr/lib64/R/library --memory-max 64G
```

The final check ran from the fresh scratch directory with:

```bash
R_LIBS_USER="$work/check-library" R_LIBS="$work/check-library" R_LIBS_SITE="" \
  _R_CHECK_FORCE_SUGGESTS_=true \
  bash "$work/run-guarded.sh" strict-full-complete-env 20m \
  bash /root/sequenza1/scripts/run_with_memory_limit.sh \
    --memory-max 64G --label strict-full -- \
    R CMD check --as-cran "$work/package/dist/sequenza_3.0.0.tar.gz"
```

`$work` denotes `ephemeral_build_testdata/release-wes.xwmd3E` under this repo.
The recorded runner scripts contain the actual absolute paths and are audit
records, not safe invitations to reuse that populated scratch directory.

| Attempt | Result |
|---|---|
| Initial full composition/check | Exit 1: 1 error, 2 warnings, 6 notes; missing TeX and four skipped expectations |
| Complete R library, `--no-manual` diagnostic | Exit 0: 1 warning, 4 notes; all 356 expectations, no skips; not the final manual gate |
| Provisioned full `--as-cran` | Exit 0: **0 errors, 1 warning, 3 notes**; 51 blocks / 356 expectations, no failures, warnings, or skips within tests; PDF and HTML manuals OK |

The remaining package-check findings were reviewed, not hidden:

- Incoming feasibility warning: inherited archived `sequenza` identity,
  submitted/existing version both 3.0.0, URL checking failed to open a connection,
  and an old Date field. Existing maintainer/authorship was not changed to make
  the check appear clean. A release identity/version decision and successful
  URL verification remain necessary.
- Note: unable to verify current time. This does not prove source timestamps
  are wrong; clock verification was inconclusive in this environment.
- Note: Fedora hardening/compiler flags are classified as nonportable.
- Note: native code references `stderr`. The historical `_exit` finding was
  absent in this fresh check. Native diagnostic portability still needs review.

The build logs also retain unused C++ helper and R.css-copy warnings. Earlier
Python packaging deprecations remain maintenance work; Python packaging was
not rerun as a new acceptance gate here. Full check evidence is in
`reports/strict-full-00check.log`, `strict-full-testthat.Rout`, and
`strict-full-00install.out`. Initial and intermediate failures are retained
under their own names.

## 2. Review of corrected WES evidence

Reviewed the unchanged, hash-pinned
[prior WES evidence](../wes-correctness-2026-10-06/README.md), its independent
calculations, GC ablation, boundary counts, and the compact
[`reviewed-call-differences.tsv`](reports/reviewed-call-differences.tsv).

- All 40,307 legacy GC differences and 42,819 adjacent row-order swaps were
  previously classified by the independent preprocessing comparison.
- PRE-001's corrected GC inputs explain the two changed chr15 intervals via
  the controlled four-way ablation. The other 378 intervals are shared.
- CNV-004's segment-start ownership accounts for all shared-interval count
  increases. Among shared intervals, 24 total-CN and 28 allele-specific calls
  change. The compact table has 31 rows: changed calls, changed intervals,
  and/or formerly nonfinite scores, with counts/statistics for review.
- All 380 current CN states/scores and all 5,551 fitting-grid points pass the
  independent current-model calculation again. Nonfinite segment scores are
  0 now versus 9 in the legacy comparator. Selected cellularity/ploidy remains
  1 / 3.2. No legacy calls were adopted as expected biological truth.

Review decision: the corrected October outputs are suitable as a **scoped
implementation regression reference** for this pinned fixture and current
model. The evidence does not establish biological accuracy or optimality of
the BAF estimator. No expected-output fixture was replaced, and the historical
evidence/hash manifests remain unchanged. Only small reports and hashes are
retained here; no large inputs/results or archive bundles were copied.

The original bandwidth policy is unchanged. The prior extraction captured
5,105 warnings; this repeat emitted warnings too, but did not count each
production warning anew. The independent result recheck recorded 380 density
warnings. These are estimator-call warnings, not counts of incorrect calls.

## 3. Repeatability, upstream, and failure tests

### Fresh canonical WES pileup-to-results repeat

All six pinned primary BAM/index/FASTA/FAI hashes and both historical
pileup/index manifests were verified before testing. The approximately 65 GiB
of existing compressed pileups were reused as verified inputs, not copied or
regenerated. Fresh symlinks and private copied indexes protected the originals
from the runner's indexing step. Cache mismatches were never auto-repaired.

The repeat used a fresh composed source package/library/output directory,
female/hg38, `canonical24`, 8 workers, and the same binning/filter/segmentation
settings as the earlier run. It completed in about 7.5 minutes without the
parallel FASTA deadlock. The first attempt stopped because `cmp` was absent;
it did not run preprocessing. The preserved runner uses shell hash comparison.

`check-wes-repeat.py` verified the pinned baseline first and then found:

- All 24 seqz partitions plus their partition metadata byte-identical.
- All nine scientific result tables byte-identical, including segments,
  mutations, window tables, fitting grid, and alternatives/confidence intervals.
- Metadata/version log differences confined to creation timestamps.
- Run/cache provenance differences confined to expected scratch input/index
  paths and filesystem identities; semantic options, code hashes, and index
  contents agree.

The first comparator attempt included creation timestamps in byte equality;
that failure is preserved. The final comparator explicitly validates timestamp
format/order and narrowly permits the reviewed provenance differences; it
does not normalize or rewrite either output set. The independent result
validator was also rerun on the fresh outputs, reusing the previously pinned
raw-GC oracle because the complete seqz set is byte-identical.

### Real-WES upstream subsets

`check-wes-upstream.py` deterministically selects 96 one-kilobase windows
(four per canonical chromosome, seed 20261006) from the earlier seqz, extracts
small BAM subsets from the pinned original BAMs, and runs the real upstream
wrapper with four workers. Both samples passed:

| Comparison | Normal | Tumor |
|---|---:|---:|
| Reads in subset | 87,530 | 106,980 |
| Parallel wrapper vs independent one-pass samtools, exact rows | 88,206 | 88,798 |
| Selected-window rows vs samtools reading original full BAM | 76,948 | 77,820 |
| Original-BAM window comparisons | 96 | 96 |
| Manifest verification and unchanged cache reuse | Passed | Passed |

The subsets and compressed pileups total about 39 MiB in scratch. This is
bounded upstream validation, **not full original-BAM pileup recomputation**.
Both comparison paths use samtools; this checks wrapper orchestration/output
equivalence, not an independent implementation of samtools itself.

### Small real-tool and injected-failure regressions

Run against a freshly installed current-source package:

```bash
SEQUENZA_TEST_R_LIBRARY=/absolute/path/to/current/R-library \
  PYTHONDONTWRITEBYTECODE=1 python3 tests/test-pipeline-failures.py
```

`SEQUENZA_TEST_SCRATCH` optionally selects an existing temporary-parent
directory. The test owns/removes its tiny fixtures and requires real samtools,
bgzip, tabix, and Rscript. Missing tools fail, rather than skip. No primary
inputs are edited. The recorded run used the 64 GiB wrapper and ten-minute
outer timeout. It currently exits 1, deliberately exposing two unfixed bugs.

Passed: valid native output, tiny real-BAM/direct agreement with explicit
depth/base checks, missing columns, nonnumeric depth, worker exit, injected
compressor ENOSPC, preflight disk reserve, kernel file-size limit, and whole
process-group termination. A positive control proves the file-size limit is
smaller than the normal partition output.

Failed and confirmed in a second run:

- **PRE-004:** twenty quality-bearing bases with one quality character are
  accepted by native preprocessing; exit 0 and a published partition manifest.
- **OPS-002:** SIGTERM to the runner alone leaves both chromosome workers alive;
  whole-process-group termination succeeds. The harness kills its owned group
  in cleanup even on assertion failure, preventing test-worker leaks.

See `reports/failure-tests-confirmed.log` and the
[defect register](../../bug_audit.md#follow-up-findings-2026-10-06). No production
fix was silently added under this validation request. Existing
`tests/test-compute-pileup-cache.sh` and `tests/test-cnv002-cli.sh` also passed.
These probes are not exhaustive synthetic parser-to-CNV truth fixtures or an
aggregate-memory/OOM stress test.

## Storage safeguards and evidence integrity

Scratch: `ephemeral_build_testdata/release-wes.xwmd3E/`, about 399 MiB after
validation, with approximately 308 GiB free. The runner sampled disk every
10 seconds, required at least 100 GiB free, limited its scratch tree to 4 GiB,
and imposed stage timeouts. Its cancellation targets the owned process group.
The memory wrapper fell back to **per-process** 64 GiB `ulimit`, not a
process-tree memory cap; OpenMP/BLAS used one thread each.

No large-artifact archive was created. The small evidence directory is under
1 MiB; generated BAMs, pileups, seqz, result tables, compiled packages, and
dependency installations remain outside it. Scratch is not durable storage.
Historical evidence was reverified without changing any pinned file.
Original primary/pileup indexes and the previous auxiliary histogram pins
were also checked again after the runs. `repeat-results.sha256` records all
twelve fresh result files relative to the repeat's `results/` directory;
the existing October `seqz.sha256` applies unchanged to the fresh `seqz/`.

```bash
# From this evidence directory:
sha256sum --check evidence.sha256
# From the repository root:
sha256sum --check verification/release-wes-2026-10-06/reports/failure-test-source.sha256
```

Validators expose `--help` (Python) or a usage error (R). They require verified
inputs and, for upstream output, a new scratch directory. Do not reuse the
historical scratch directory for a fresh run or automatically repair any hash
mismatch. The tests establish the scoped results above, not truth-set accuracy,
WGS scale, reproducible distro behavior, or a clean production-release gate.
