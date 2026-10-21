# Production Readiness

## Current assessment (2026-10-06)

All 12 original primary findings in [bug_audit.md](bug_audit.md), including
critical CNV-001 and all high-severity findings, are implemented in the rewrite.
The three secondary hardening findings have also been addressed; HARD-002
covers the explicit R/C++ error boundary, not every possible R allocation
failure. The original Sequenza implementation remains a historical baseline.

The follow-up findings PRE-004 (truncated base qualities) and OPS-002
(parent-only cancellation leaving workers alive) are now fixed. The expanded
real-tool/failure suite passes 21/21, repeated five times; historical 9/11
failure evidence remains unchanged. See the
[fix evidence](verification/pre004-ops002-2026-10-06/README.md).

This is not yet a production-release or biological-accuracy claim. The remaining
work includes packaging, broader validation, and independent truth-set
assessment. Original/rewrite equality alone is not a
correctness criterion: intentional fixes must change some legacy results.

Latest fixes: PRE-004/OPS-002 changes on base revision `646820f`.
The earlier full WES evidence used application source `1cb87d8`, including
the `196bd9e` HTSlib deadlock fix. That full WES pipeline has not been rerun
after these latest changes; current validation is recorded separately below.

## Implemented fixes and improvements

### HRD feature branch (2026-10-06)

The `add_scarhrd` branch introduced the independently installable pure-R
package `scarHRDcore` 0.1.0 and `hrd-score` CLI, derived from pinned scarHRD
(0.2.0 adds ASCAT support; see the update below).
`build_hrd.sh` creates a standard source archive plus SHA-256;
`install_hrd.sh --prefix DIR` installs a library and CLI that work without the
checkout. It consumes generic allele-specific segments or a Sequenza-table
adapter. `--hrd` opts into the same installed scorer after production CNV
calling; `SCARHRD_R_LIB` selects its library, and a missing package fails before
preprocessing/fitting. No Sequenza/data.table dependency, refitting, plots,
online downloads or large fixtures were added. [Contract and limits](src/hrd/README.md).

The 0.1.0 packaging left the scoring source byte-identical. Its artifact validation:
ordinary `R CMD check`, including the PDF manual, passed with 0 errors, warnings
or notes (not a CRAN submission check). Installed tests passed 17 base-R blocks /
122 assertions, R API/launcher checks, both centromere tables and upstream-internal
parity on 24 seeded genomes. All 16 CLI contracts passed against both the installed
executable and checkout wrapper; 9 installer and 3 pipeline-gate tests passed.
The installed R API and CLI still score the existing WES segments LOH 33, TAI 30,
LST 25, sum 88, agreeing with upstream internals. This is segment-only testing,
not a new full WES pipeline run or a biological HRD truth benchmark. The optional
pipeline flag is not yet validated by rerunning the full pipeline with it.
[Package evidence](verification/hrd-package-2026-10-06/README.md);
[earlier integration evidence](verification/hrd-integration-2026-10-06/README.md).

Before production use of HRD: independent truth-labelled HRD validation,
caller/segmentation and purity/ploidy/coverage sensitivity assessment, review of
inherited telomeric-proxy/gap assumptions, and a current-code WES run with the
optional stage. No diagnostic cutoff is supplied. HRD source-package/CLI
packaging is complete locally; broader CNV release packaging, other R/platform
validation, WGS and full resequenza real-container gates remain open as
documented. This is not a CRAN/Bioconductor/Conda publication or a clinical release.

HRD-only container update (2026-10-16): `./build_hrd_container.sh` now builds a
single-stage image directly from package source, without a tarball intermediary.
Real Podman/arm64 build and CLI smoke passed (LOH/TAI/LST 2/2/2, sum 6), running
as non-root with networking disabled and a read-only root filesystem. The image
is about 248 MB including R; a missing engine fails before the build. Scoring
source was unchanged in that 0.1.0 image. This narrow delivery check does not close the scientific,
WES or distro-matrix gates above. [Evidence](verification/hrd-container-2026-10-16/README.md).

ASCAT input update (2026-10-16): `scarHRDcore` 0.2.0 accepts final ASCAT segment
tables via `--format ascat` / `hrd_from_ascat()`. No purity/ploidy file, caller
dependency or new scientific adjustment is introduced. The source fingerprint
changes for the adapter/reader additions; existing scoring functions and shared
validation are unchanged. `R CMD check --no-manual` is clean; 19 base-R blocks /
150 assertions, 19 CLI tests against each entry point, 9 installer and 3 pipeline
gate tests pass. The rebuilt real Podman/arm64 image passes both generic and
ASCAT known-score smokes. This is format/regression validation, not a real ASCAT
cohort, new WES run or biological truth benchmark.
[ASCAT evidence](verification/hrd-ascat-2026-10-16/README.md).

HRD Conda delivery update (2026-10-21): `./build_hrd_conda.sh` builds the small
`r-scarhrdcore` package directly from source, smoke-tests it and emits an indexed
local channel plus a Nextflow environment YAML using `file:///`. Real build and
separate-prefix install passed on Linux aarch64/R 4.6.1, as did 19 installed CLI
contracts, 6 builder safety guards and one real Nextflow 26.10.3 process that
created/activated its own Conda environment and scored generic/ASCAT fixtures
2/2/2, sum 6. No base install or publication; R's dependency tree remains much
larger than the ~75 KiB HRD artifact. Other platforms/remote executors, hosted
channel publication, full dependency locking and the scientific/WES gates above
are not covered. [Usage](conda_hrd/README.md);
[evidence](verification/hrd-conda-2026-10-21/README.md).

### CNV and preprocessing

- CNV-001: shared finite-uncertainty policy and rejection of unsupported or
  nonfinite CN model choices.
- CNV-002: canonical chromosome normalization, explicit sex model, and sex in
  result/cache provenance.
- CNV-003/004/006: paired validity masks for weighted statistics, explicit
  segment-boundary ownership, and deterministic sparse-window geometry.
- CNV-005: canonical chromosome labels work in fast segmentation.
- PRE-001/002/003: correct boundary-bin GC, normal/tumor/FASTA consistency and
  GRCh38 profile checks, and correct pileup reference-skip quality consumption.
- PRE-004: shared, format-aware base/quality validation before coverage
  filtering or partition commit; malformed unmatched input tails also fail.
- IO-001: manifest-driven chromosome subsets; `canonical24` requires all
  autosomes and includes X/Y only where present in both inputs.
- OPS-001: transactional seqz/pileup outputs, hash/provenance-backed caches,
  complete native source/build identities, and hard failure on corrupt caches.
- OPS-002: isolated upstream job groups, bounded TERM/KILL cleanup and worker
  waits before temporary-file removal; worker failures stop sibling jobs.
- QA-001: missing `testthat` or zero executed package tests is an error.
- HARD-001/002/003: restricted cleanup, safer explicit R error handling, and
  one checksum-verified, reproducible cytoband preparation path.
- The production R path uses the shared native C++ backend directly. FASTA
  consistency reads use separate HTSlib faidx handles per worker; they no longer
  invoke `samtools faidx`. Upstream BAM/pileup fixture preparation is separate.

## Evidence and its limits

| Gate | Latest evidence | Scope / limitation |
|---|---|---|
| Fresh local source builds | Passed 2026-10-06 | C++ core, R package, Python bindings; local workspace only |
| C++ CTest | 2/2 passed after fixes | Chromosome selection plus 39 grammar cases and direct native-entry checks |
| R regressions | 51 blocks, 356 expectations passed | No failures, errors, skips, or test warnings |
| Focused Python regressions | 37/37 passed after fixes | Includes grammar/binding checks and isolated-HTSlib parallel preflight; not the complete integration suite |
| CLI and pileup-cache contracts | Both passed again in follow-up | Includes corruption rejection and failed output commit |
| Real-tool preprocessing smoke | Passed | Real bgzip/tabix, eight synthetic contigs; 1 vs 8 workers byte-identical; 32 rows checked against explicit expected values |
| Fresh strict package check | Completed: 0 errors, 1 warning, 3 notes | Full `--as-cran`, PDF/HTML manuals OK; 356 expectations, no skips; not warning-free |
| Full WES correctness before PRE-004/OPS-002 | Passed scoped checks, 2026-10-06 | Historical pileup-to-results run, independent preprocessing samples, all segment calculations and full fitting grid; not rerun after these latest fixes |
| WES repeatability and evidence review before PRE-004/OPS-002 | Passed; scoped regression reference | All 24 seqz partitions plus partition metadata and nine scientific tables byte-identical; no legacy fixture replaced |
| Upstream WES BAM-to-pileup before OPS-002 | Passed bounded comparisons | 96 selected windows per sample, 192 original-BAM comparisons; not a full BAM recomputation |
| WES parser check after PRE-004 | 177,004 rows passed | Read-only, hash-pinned subsets; all base/strand counts match the independent parser; not a full WES rerun |
| Real-tool/failure regressions after fixes | **21/21 passed, five consecutive runs** | Malformed normal/tumor inputs and tails, TERM/INT, stubborn descendants, sibling failure, indexer cancellation, output order, and prior resource/cache controls |
| WGS / independent biological truth | Not established | Separate acceptance work |

The local baseline logs and runners are currently under
`ephemeral_build_testdata/local-baseline.O4HJa9/`; `RESULTS.txt` records the
commands' scope, initial failed attempts, final passes, and limitations.
This directory is scratch storage, not a durable archive.
Its compact `RESULTS.txt` has also been copied into the WES evidence reports.

Current WES evidence is in
[verification/wes-correctness-2026-10-06/](verification/wes-correctness-2026-10-06/README.md).
All 4,767,204 seqz rows were inspected; 238 bins were independently reconstructed
from pileup and FASTA. All 380 segment summaries/CN scores and all 5,551
purity/ploidy grid points matched independent calculations. There are no
nonfinite segment scores (the legacy comparator has nine). The 40,307 GC changes
and two changed chr15 intervals were explained by PRE-001; segment-start count
changes on shared intervals matched CNV-004. No legacy fixture was replaced.

That initial run was not a fresh BAM-to-pileup run, a container test, a biological
truth-set benchmark, or a repeat full pipeline. R 4.5.3 emitted 5,105 instances of
`Selecting bandwidth *not* using 'weights'` during extraction. A repeat
extraction reproduced the segment statistics and captured the warning set;
this is not a zero-warning pass. Decision (2026-10-06, user direction): retain
the original Sequenza bandwidth behavior as a documented statistical
limitation, with no estimator change or warning suppression. Changing the
bandwidth is not an active remediation task; biological accuracy is still not
established by these checks. See the
[bandwidth decision and concern](bug_audit.md#baf-bandwidth-policy-original-behavior-retained).
Historical evidence retains its original scope and revision.

The [release/WES follow-up](verification/release-wes-2026-10-06/README.md)
completed the fresh strict check, review, full canonical WES pileup-to-results
repeat, independent result recheck, bounded upstream validation, and small
fault tests. The strict warning concerns inherited CRAN submission metadata
(archived name/version, URL-check failure, old Date); the three notes concern
clock verification, compiler flags, and native `stderr`. Package identity and
authorship were not changed. Check dependencies were provisioned locally;
this was not a clean container environment.

Only small reports, hashes, and diagnostic code are retained in Git. Per user
direction, no large-artifact archival or replacement expected-output fixture
was performed. The fresh scratch run used about 399 MiB, including 39 MiB of
WES-derived upstream subsets/pileups; the existing approximately 65 GiB of
historical pileups were read, not copied or regenerated. Details and initial
failed check attempts are preserved in the follow-up evidence.

The subsequent PRE-004/OPS-002 fix validation rebuilt C++, R, and Python,
reran the full strict package/manual check with unchanged findings and all
356 expectations active, and repeated the real-tool serial/eight-worker smoke
(32 explicitly checked rows). It used about 43 MiB of new scratch and generated
no new WES BAM/pileup artifacts. No bandwidth/model changes were made.

## Remaining tasks, in priority order

1. Resolve the reviewed packaging/release decisions: submission identity and
   version, URL checks, and native `stderr` portability. The full manual check
   and active-test check are complete, but the result is not warning-free.
   Unused C++ helpers, Python packaging deprecations, and the R.css copy warning
   remain maintenance items.
2. Before release, refresh the full WES gate on the PRE-004/OPS-002 revision.
   Current fix evidence covers tiny end-to-end runs and the pinned WES parser
   subsets; do not relabel earlier full-WES evidence as a run of these changes.
3. Extend independent synthetic parser-to-CNV and failure coverage beyond the
   tested cases. Earlier full WES repeatability and bounded upstream comparisons
   passed; full original-BAM recomputation is not claimed.
   WES differences have been reviewed as a scoped regression reference, not
   biological truth. Large archival/fixture promotion requires a separate
   explicit decision and is not part of this requested step.
4. Establish scientific accuracy against independent truth-labelled data and
   evaluate purity, coverage, and subclonality sensitivity. Invariants and
   legacy comparisons do not establish clinical validity.
5. Later, perform chromosome-scoped and full WGS validation within resource
   limits. WGS is not part of the current requested WES work.
6. Resume actual Podman/Docker distro validation only as a separate task.
   Container work is paused; a dependency smoke test is not a correctness run.
7. Complete the maintenance backlog in [suggestions.md](suggestions.md) and
   keep status documents consistent.

## Safe validation procedure

Start with the local package/unit gate, then current-code WES correctness.
The legacy `test_redesign_equal.sh` remains a compatibility diagnostic, not
the sole acceptance test after intentional scientific fixes.

- Run `df -h .` before heavy stages and monitor output growth during them.
- Keep at least the chosen free-space reserve; stop before exhausting storage.
- Use the shared memory wrapper with a 64 GiB budget and bounded worker count
  (normally 8). If only per-process `ulimit` is available, report that weaker
  protection rather than claiming a process-tree cap.
- Reuse only verified input artifacts. A hash mismatch is a hard failure:
  report expected/actual hashes and an explicit manual cleanup command.
- Never repair mismatches automatically, wipe existing evidence, or modify
  `primary_testdata/`. Fresh run directories must be under
  `ephemeral_build_testdata/`.
- Distinguish cached-input analysis from BAM-to-results recomputation and
  measure their storage/runtime costs separately.
- Do not broaden this task into WGS or container testing.

See [bug_audit.md](bug_audit.md#production-readiness-exit-criteria) for release
exit criteria. Passing the local baseline and scoped WES checks is progress
toward those criteria, not completion of them.
