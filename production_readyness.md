# Production Readiness

## Current assessment (2026-10-06)

All 12 original primary findings in [bug_audit.md](bug_audit.md), including
critical CNV-001 and all high-severity findings, are implemented in the rewrite.
The three secondary hardening findings have also been addressed; HARD-002
covers the explicit R/C++ error boundary, not every possible R allocation
failure. The original Sequenza implementation remains a historical baseline.

The follow-up failure tests exposed two new **open medium-severity findings**:
PRE-004 (truncated base qualities are accepted) and OPS-002 (terminating only
the upstream pileup runner leaves workers alive). Neither was fixed during
this validation-only step. The failure-test gate is red: 9/11 tests passed.

This is not yet a production-release or biological-accuracy claim. The remaining
work includes those two defects, packaging, broader validation, and
independent truth-set assessment. Original/rewrite equality alone is not a
correctness criterion: intentional fixes must change some legacy results.

Application source at this status update: `1cb87d8` (the last application fix
is `196bd9e`, replacing parallel FASTA subprocess reads with HTSlib).

## Implemented fixes and improvements

- CNV-001: shared finite-uncertainty policy and rejection of unsupported or
  nonfinite CN model choices.
- CNV-002: canonical chromosome normalization, explicit sex model, and sex in
  result/cache provenance.
- CNV-003/004/006: paired validity masks for weighted statistics, explicit
  segment-boundary ownership, and deterministic sparse-window geometry.
- CNV-005: canonical chromosome labels work in fast segmentation.
- PRE-001/002/003: correct boundary-bin GC, normal/tumor/FASTA consistency and
  GRCh38 profile checks, and correct pileup reference-skip quality consumption.
- IO-001: manifest-driven chromosome subsets; `canonical24` requires all
  autosomes and includes X/Y only where present in both inputs.
- OPS-001: transactional seqz/pileup outputs, hash/provenance-backed caches,
  complete native source/build identities, and hard failure on corrupt caches.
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
| C++ CTest | 1/1 passed | Small chromosome-selection regression |
| R regressions | 51 blocks, 356 expectations passed | No failures, errors, skips, or test warnings |
| Focused Python regressions | 32/32 passed | Includes isolated-HTSlib parallel preflight; not the complete integration suite |
| CLI and pileup-cache contracts | Both passed again in follow-up | Includes corruption rejection and failed output commit |
| Real-tool preprocessing smoke | Passed | Real bgzip/tabix, eight synthetic contigs; 1 vs 8 workers byte-identical; 32 rows checked against explicit expected values |
| Fresh strict package check | Completed: 0 errors, 1 warning, 3 notes | Full `--as-cran`, PDF/HTML manuals OK; 356 expectations, no skips; not warning-free |
| WES correctness after all fixes | Passed scoped checks, 2026-10-06 | Fresh pileup-to-results run from hash-verified historical pileups; independent preprocessing samples, all segment calculations and the full fitting grid; weighted-density warnings recorded |
| WES repeatability and evidence review | Passed; reviewed as a scoped regression reference | All 24 seqz partitions plus partition metadata and nine scientific tables byte-identical; only timestamp/path provenance differs; no legacy fixture replaced |
| Upstream BAM-to-pileup | Passed bounded real-WES checks | 96 selected windows per sample, 192 original-BAM comparisons; parallel/subset/direct results agree; not a full BAM recomputation |
| New real-tool/failure regressions | **9 passed, 2 failed** | PRE-004 and OPS-002 remain open; worker/compressor failure, disk reserve, file-size limit, and whole-group termination checks passed |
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

## Remaining tasks, in priority order

1. Fix PRE-004 and OPS-002 against the new failing regressions, then rerun the
   affected local gates. Until OPS-002 is fixed, cancellation must terminate
   the entire owned process group, not just the runner PID.
2. Resolve the reviewed packaging/release decisions: submission identity and
   version, URL checks, and native `stderr` portability. The full manual check
   and active-test check are complete, but the result is not warning-free.
   Unused C++ helpers, Python packaging deprecations, and the R.css copy warning
   remain maintenance items.
3. Extend independent synthetic parser-to-CNV and failure coverage beyond the
   tested cases. Full WES pileup-to-results repeatability and bounded upstream
   comparisons are complete; full original-BAM recomputation is not claimed.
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
