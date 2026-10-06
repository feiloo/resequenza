# PRE-004 and OPS-002 fixes — 2026-10-06

Both findings are fixed in the working-tree changes on base revision
`646820f`. The small acceptance gates pass. This is not a full post-fix WES,
WGS, container, truth-set, or production-release claim. The original BAF
bandwidth/model code and warnings are unchanged.

## Fixes

PRE-004: one native validator checks supported six-column mpileup base/quality
grammar before native coverage filtering or output commit. It is used by
streamed/text input, direct native seqz records, and the Python count binding.
It counts observations rather than characters: read-boundary and indel payload
characters consume no base quality, while skips, ambiguous bases, and deletion
placeholders do. Indel lengths are bounded before arithmetic; invalid markers,
payloads, truncation, and excess/invalid qualities raise errors. Valid zero-depth
placeholders and the Python API's terminal line ending remain accepted.
The rules follow the [samtools pileup format](https://www.htslib.org/doc/samtools-mpileup.html).

The preflight also reads/validates unmatched sample tails, so malformed rows
after the other sample's EOF cannot escape validation. `#` consumes quality
like `*`, without being counted as a nucleotide. Header depth is not equated
to the quality-filtered nucleotide count; older input conventions remain
compatible. Validation failures propagate through the existing native error
boundary and do not publish a partition manifest.

OPS-002: Bash job control isolates each upstream chromosome job in its own
process group; samtools, bgzip, and descendants stay in that group. Cleanup
snapshots Bash's owned job table, sends TERM, allows a bounded one-second grace
period, escalates to KILL, waits for child jobs, and then removes temporary
parts. INT/TERM preserve exit 130/143. A failed job aborts and cleans up sibling
jobs promptly. Merge and index operations now also use interruptible waits.
No caller-wide process-group signal or new runtime dependency is introduced.
SIGKILL of the runner itself cannot be trapped; the change does not claim
cleanup after uncatchable signals or tools that escape their assigned group.

## Verification

| Gate | Result |
|---|---|
| Fresh isolated C++ build / CTest | 2/2 passed; 39 grammar cases plus both direct native-entry checks |
| Fresh Python extensions / focused regressions | 37/37 passed; no failures/errors/skips |
| Fresh R bundle/install / full `R CMD check --as-cran` | 0 errors, 1 warning, 3 notes; PDF and HTML manuals OK |
| R tests within strict check | 51 blocks / 356 expectations; no failures, warnings, or skips |
| Expanded real-tool/failure suite | **21/21 passed in five consecutive runs** |
| CLI sex / manifest-backed pileup-cache contracts | Both passed |
| Real R/native bgzip/tabix smoke | 1 vs 8 workers byte-identical; all 32 rows match explicit expectations; no samtools FASTA calls |
| Pinned real-WES parser subsets, read-only | **177,004 rows passed**; 88,206 normal and 88,798 tumor; every A/C/G/T and forward-strand count matches the independent Python parser |

The failure suite covers normal/tumor truncation, excess qualities, malformed
indels, unmatched tails on both samples, positive grammar/zero-depth controls,
TERM and INT to only the runner, whole-group termination, TERM-ignoring workers
and grandchildren, compressors, sibling failure, indexer interruption, and
ordered output from 16 fast parallel jobs. Existing disk-reserve, injected
ENOSPC, file-size limit, worker-exit, real-BAM/direct, and valid-output controls
remain active. No tests were skipped or marked as expected failures.

The WES check reuses only the previously hash-pinned small upstream subsets.
It verifies their SHA-256 values before reading, writes only a small report,
and creates no BAM/pileup/seqz outputs. It imports the prior independent
`check-preprocessing.py` oracle; it does not compare the parser to itself.
This is not a new full WES pipeline or an independent CN truth-set benchmark.

Strict-check findings are unchanged: the inherited CRAN submission identity/
version/Date and inconclusive URL check yield one warning; clock verification,
Fedora compiler flags, and native `stderr` produce three notes. Existing unused
C++ helper, R.css-copy, and Python packaging warnings are retained in the logs.
No system dependencies were installed or changed in this fix step.

## Commands and environment

Local aarch64 Fedora-labelled environment, R 4.5.3, Python 3.13.13, GCC 15.2.1,
HTSlib/samtools 1.23.1. The final R check used the existing complete system test
dependencies, including `/usr/share/R/library`; it did not hide `crayon` or
silently skip assertions. This is not a newly provisioned container run.

Scratch was created with `mktemp -d` under `ephemeral_build_testdata/`:
`pre004-ops002.t5l4vI`, approximately 43 MiB including the 8 MiB synthetic smoke
FASTA, with about 306 GiB free at completion. Disk was checked before/during
work. Tests used 60–120 second timeouts; builds/checks used 180–300 seconds.
The 64 GiB memory wrapper reported its weaker per-process `ulimit` fallback
on R build/check/smoke, not an aggregate process-tree cap. Native compilation
used two workers. Only small logs/reports/source hashes are retained here.

Representative commands (use a fresh `$work` for another build):

```bash
cmake -S sequenza-utils_redesign -B "$work/core" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/core" --parallel 2
ctest --test-dir "$work/core" --output-on-failure

bash compose_sequenza_redesign_cran_bundle.sh \
  --workdir "$work/package" --install-lib "$work/r-library" --no-check

SEQUENZA_TEST_R_LIBRARY="$work/r-library" PYTHONDONTWRITEBYTECODE=1 \
  python3 tests/test-pipeline-failures.py
```

The full check ran from `$work` using:

```bash
R_LIBS_USER="$work/r-library" R_LIBS_SITE=/usr/share/R/library \
  _R_CHECK_FORCE_SUGGESTS_=true timeout 300s \
  bash /root/sequenza1/scripts/run_with_memory_limit.sh \
    --memory-max 64G --label pre004-check -- \
    R CMD check --as-cran "$work/package/dist/sequenza_3.0.0.tar.gz"
```

Python extensions were built with `python3 setup.py build --build-base
"$work/python-build"` from `sequenza-utils_redesign/`. The saved focused runner
checks that both extension paths belong to that fresh build. The real-tool
smoke runner checks the loaded R package path too. See the saved runner copies
and logs in `reports/`; `check-wes-parser.py --help` describes the read-only
subset check.

## Failure history and preservation

- The new shell script with the **old native package** passes the original
  cancellation test while still failing the truncated-quality test. This
  intentional negative control is `reports/old-r-new-shell.log`.
- The first expanded suite failed one subtest because the test helper reused
  its own tabix index while constructing the second sample-tail case. The
  helper now creates fresh owned fixture directories instead of overwriting
  indexes. That initial log is retained as `reports/failure-tests.log`.
- All 21 final tests then passed in five independent runs; see
  `reports/failure-tests-expanded-1.log` through `-5.log`.

No primary data, old result baselines, cache pins, or historical evidence files
were changed. The old failure-suite source pin describes revision `646820f`,
not the now-edited test file. It was not rewritten to conceal the fixes.
No large artifacts were copied or archived. Scratch is not durable storage.

From this directory, `sha256sum --check evidence.sha256` verifies the evidence
files. From the repository root, `sha256sum --check
verification/pre004-ops002-2026-10-06/reports/source-files.sha256` verifies the
application/test source state used here. A later intentional source edit will
of course change that source pin. See [production readiness](../../production_readyness.md)
for the remaining release decisions and full post-fix WES gate.
