# Production Readiness

## Current assessment (2026-10-06)

All 12 primary findings in [bug_audit.md](bug_audit.md), including the critical
CNV-001 and all high-severity findings, have been implemented in the rewrite.
The three secondary hardening findings have also been addressed; HARD-002
covers the explicit R/C++ error boundary, not every possible R allocation
failure. The original Sequenza implementation remains a historical baseline.

This is not yet a production-release or biological-accuracy claim. The remaining
work is validation of the corrected workflow, packaging, reproducibility, and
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
| CLI and pileup-cache contracts | Both passed | Includes corruption rejection and failed output commit |
| Real-tool preprocessing smoke | Passed | Real bgzip/tabix, eight synthetic contigs; 1 vs 8 workers byte-identical; 32 rows checked against explicit expected values |
| Strict package check | Historical pass recorded in the audit | Not rerun by the 2026-10-06 small baseline |
| WES correctness after all fixes | Passed scoped checks, 2026-10-06 | Fresh pileup-to-results run from hash-verified historical pileups; independent preprocessing samples, all segment calculations and the full fitting grid; weighted-density warnings recorded |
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

This was not a fresh BAM-to-pileup run, a container test, a biological truth-set
benchmark, or a repeat full pipeline. R 4.5.3 emitted 5,105 instances of
`Selecting bandwidth *not* using 'weights'` during extraction. A repeat
extraction reproduced the segment statistics and captured the warning set;
this is not a zero-warning pass. Decision (2026-10-06, user direction): retain
the original Sequenza bandwidth behavior as a documented statistical
limitation, with no estimator change or warning suppression. Changing the
bandwidth is not an active remediation task; biological accuracy is still not
established by these checks. See the
[bandwidth decision and concern](bug_audit.md#baf-bandwidth-policy-original-behavior-retained).
Historical evidence retains its original scope and revision.

## Remaining tasks, in priority order

1. Run a fresh strict package check, documenting exact flags and environment.
   Resolve/review packaging findings and perform the full manual check in a
   suitably provisioned environment. The local build still reported unused C++
   helpers, Python packaging deprecations, and missing R documentation CSS.
2. Review and archive the new WES evidence before promoting any corrected
   expected fixture. Small evidence is retained in the repository; large
   outputs remain scratch and need durable archival. Do not overwrite legacy
   evidence or automatically adopt new expected calls.
3. Extend independent synthetic parser-to-CNV, malformed-input, interruption,
   and resource-failure coverage where the current tests do not establish it.
   Check full-run repeatability and separately validate the upstream
   BAM-to-pileup step in a clean, resource-budgeted run.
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
