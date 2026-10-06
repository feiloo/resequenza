# Sequenza and Resequenza Correctness Bug Audit

## Document Status

- Audit date: 2026-07-15
- Last status review: 2026-10-06
- Remediation history: 2026-07 through 2026-08; all original primary fixes implemented
- Repository branch at audit time: `production_readyness`
- Status: all original primary findings and follow-up findings PRE-004/OPS-002
  fixed in the rewrite; broader release/WGS validation remains
- Scope: functional and scientific correctness of the original Sequenza path and
  the rewrite/port currently represented by `sequenza_redesign` and
  `sequenza_core`
- Primary concern: correctness of CNV preprocessing, segmentation, purity/ploidy
  fitting, allele-specific copy-number assignment, and result reuse

Current local evidence (2026-10-06, application source `1cb87d8`): fresh native,
R, and Python builds; 1 CTest, 51 R blocks / 356 expectations, 32 focused Python
tests, and both CLI/cache contracts passed. A real bgzip/tabix synthetic run
matched explicit expected rows and serial/eight-worker outputs without FASTA
subprocess calls. No tests skipped on the final runs. That small baseline was
not a new strict package check, WES/WGS validation, or container-runtime result. See
`production_readyness.md` for current gates; older failure examples and dated
verification below remain historical evidence, not open-bug status.

Subsequent WES validation (2026-10-06): a fresh eight-worker pileup-to-results
run passed using hash-verified historical pileups and reference. Independent
checks covered 238 reconstructed bins, all 380 segment statistics/CN scores,
and all 5,551 fitting-grid points. All 4,767,204 seqz rows were inspected;
40,307 GC changes and two shifted chr15 intervals were explained by PRE-001,
and boundary-count changes on shared intervals by CNV-004. All current segment
scores are finite, versus nine nonfinite legacy scores. See the
[WES evidence and limitations](verification/wes-correctness-2026-10-06/README.md).
That initial run did not establish BAM-to-pileup correctness, independent
biological accuracy, full-run repeatability, or container/WGS behavior. Extraction emitted
5,105 identical weighted-density bandwidth warnings under R 4.5.3. By explicit
user decision on 2026-10-06, retain the original estimator and document the
concern; changing its bandwidth is not an active remediation task. See the
[bandwidth policy](#baf-bandwidth-policy-original-behavior-retained).
No legacy baseline was overwritten.

The [release/WES follow-up](verification/release-wes-2026-10-06/README.md)
completed a full strict package check (0 errors, 1 warning, 3 notes; 356 test
expectations with no skips; both manuals OK), exact WES repeatability, evidence
review, and upstream comparisons over 96 WES windows per sample. Only small
reports were retained; no large artifacts were archived. New real-tool/failure
tests passed 9/11 and exposed PRE-004 and OPS-002 below. Application code and the
bandwidth policy were unchanged. These new findings are not covered by the
historical statement that the original audit fixes are complete.

Subsequent requested fixes (2026-10-06, on base `646820f`) close both follow-up
findings. The expanded failure suite passes 21/21 in five consecutive runs;
2 CTests, 37 focused Python tests, and all 356 R expectations pass. The fresh
full strict check still reports 1 warning and 3 notes, with both manuals OK.
The new parser also matches independent base/strand counts on all 177,004
rows of the pinned WES subsets. See the
[fix evidence](verification/pre004-ops002-2026-10-06/README.md). The earlier
full-WES evidence has not been relabelled as a run of these latest changes.

This document is the defect register and remediation plan produced by a focused
source and behavior audit. It is not a claim that every possible statistical or
biological failure mode has been found.

## Terminology

The names below are used consistently in this document:

- **Original** means the historical R package in `sequenza/` and Python
  preprocessing implementation in `sequenza-utils/`.
- **Rewrite** or **resequenza** means the R package in `sequenza_redesign/`, its
  native C++ backend in `sequenza-utils_redesign/sequenza_core/`, and the
  `run_sequenza_redesign.sh` execution path.
- **Parity** means that the rewrite produces the same result as the original for
  a particular input and configuration.
- **Correctness** means that the result satisfies the intended input semantics,
  interval semantics, statistical model, and biological invariants. Parity is
  useful evidence for compatibility, but it is not by itself evidence of
  correctness.
- **Inherited bug** means incorrect original behavior that was retained in the
  rewrite. Such a bug is not an acceptable compatibility target for production
  behavior.

## Executive Conclusion

Historical verification showed that the rewrite reproduced the original on the
cached canonical WES fixture, but the original is not a safe correctness oracle.
Several defects in the original CNV path were initially retained in the
rewrite. The most serious verified defect allowed zero segment uncertainty to
produce arbitrary copy-number assignments and `LPP=-Inf`; CNV-001 is now fixed
in the rewrite with independently specified finite-uncertainty semantics.
CNV-002 is also fixed with one canonical chromosome-label contract and an
explicit sex-chromosome copy-number model throughout the production workflow.
PRE-001, PRE-002, and the remaining OPS-001 pileup-cache scope are now fixed:
boundary variants use their own window GC, matched pileups and FASTA are tied
to one validated reference profile before output commit, and pileup reuse is
atomic and manifest-backed.

The original audit identified (all implemented in the rewrite):

- 1 critical inherited CNV-calling defect
- 5 high-severity correctness or test-gate defects
- 6 medium-severity functional defects
- 3 lower-priority hardening issues

The October follow-up added two medium findings, now fixed and listed below.

The rewrite must not be called production-ready until all critical and high
findings are fixed, the affected medium findings are either fixed or removed
from the supported interface, and the package tests are proven to execute.

## Finding Summary

| ID | Severity | Origin | Summary | Status |
|---|---|---|---|---|
| CNV-001 | Critical | Inherited | Zero or invalid segment uncertainty can select arbitrary CN states | Fixed in rewrite |
| CNV-002 | High | Inherited/configuration | `chrX`/`chrY` are not recognized by `X`/`Y` defaults | Fixed in rewrite |
| PRE-001 | High | Inherited | Boundary variants receive the preceding bin's GC value | Fixed in rewrite |
| OPS-001 | High | Rewrite | Partial or stale outputs can be treated as valid cache entries | Fixed |
| PRE-002 | High | Inherited and rewrite-exposed | Tumor, normal, and FASTA reference consistency is not enforced | Fixed in rewrite |
| QA-001 | High | Rewrite test gate | The strict package path can silently skip all `testthat` tests | Fixed; fresh strict check executed all tests |
| CNV-003 | Medium | Inherited | Missing ratios remain in the weighted denominator | Fixed in rewrite |
| CNV-004 | Medium | Inherited | Segment-start observations can be dropped | Fixed in rewrite |
| CNV-005 | Medium | Inherited/vendored | Fast segmentation fails on canonical `chr...` names | Fixed |
| IO-001 | Medium | Rewrite | `intersection` partition output conflicts with a canonical-24 reader | Fixed |
| PRE-003 | Medium | Rewrite | Mpileup reference-skip tokens desynchronize base qualities | Fixed |
| CNV-006 | Medium | Inherited | Sparse chromosomes can produce malformed windows | Fixed in rewrite |

## Follow-up Findings: 2026-10-06

| ID | Severity | Scope | Summary | Status |
|---|---|---|---|---|
| PRE-004 | Medium | Native pileup parsing | Truncated quality strings are accepted and a partition manifest is published | Fixed; expanded regressions pass |
| OPS-002 | Medium | Upstream pileup orchestration | Parent-only SIGTERM leaves chromosome workers running | Fixed; cancellation/failure regressions pass |

### PRE-004: Truncated base qualities are accepted

**Fixed 2026-10-06.** A shared validator checks supported mpileup grammar and
exact base-quality consumption before coverage filtering or partition commit.
The preflight also validates unmatched tails after the other sample's EOF.
Native direct/streaming paths and the Python count binding reject truncation,
excess qualities, bad markers, and malformed/overflowing indels. Valid read
markers, indels, skips, ambiguous bases, deletion placeholders (including `#`),
and zero-depth placeholders remain supported. No bandwidth/model change.

Original reproduction: the real R/native preprocessing entry point accepted
a six-column row with depth 20, twenty reference-match bases, and only one
quality character. It
returned success and published a partition manifest instead of rejecting the
malformed input. The corresponding valid-input control passes.

Before the fix, `parse_pileup_row_text_native()` in
`sequenza-utils_redesign/sequenza_core/src/core.cpp` checked columns and parsed
scalar fields but did not validate base/quality consumption. The parser in
`src/parsers.cpp` assigned quality -1 after the quality string ended and silently
excluded subsequent bases. This could discard observations without reporting
input corruption. The pinned valid WES run has not been shown to be affected.

Implemented fix: validate pileup grammar and quality consumption, including
indels, start/end markers, deletion placeholders, and reference skips; reject
inconsistent input before output commit. Comparing raw string lengths is not
sufficient. Regression:
`tests/test-pipeline-failures.py::test_native_rejects_truncated_qualities`.

### OPS-002: Parent-only interruption leaves workers alive

**Fixed 2026-10-06.** Bash job control isolates each chromosome job; tools and
descendants stay in that job's group. EXIT cleanup snapshots the owned job
table, sends TERM, escalates to KILL after a bounded grace period, waits for
children, then removes temporary parts. INT/TERM and worker-failure exits share
that cleanup. Merge/index operations use interruptible waits as well. No new
runtime dependency was added and no caller-wide process group is signalled.

Original reproduction: with two chromosome workers active, SIGTERM sent only
to `compute_pileup.sh` made the runner exit 143 without a committed cache, but
both workers remained alive after the test's two-second shutdown deadline.
The same test targeting the whole isolated process group passed. The original
harness killed its entire owned group even after failure, leaving no active
test workers behind.

Before the fix, the shell traps called `cleanup()` to remove the temporary
directory, but did not terminate and reap the background worker pipelines.
Surviving workers could continue consuming CPU/I/O and writing already-open
files after apparent cancellation. This was an upstream lifecycle defect, not a recurrence of the
fixed in-process HTSlib FASTA deadlock.

Regressions now pass for parent-only TERM/INT, whole-group cancellation,
TERM-ignoring workers and grandchildren, sibling failure, indexer interruption,
and ordered output with fast parallel workers. The original parent-only and
whole-group tests both pass in `tests/test-pipeline-failures.py`.

Both findings are based on deterministic tiny fixtures, not WGS or large
fault-injection artifacts. Missing columns, nonnumeric depth, worker failure,
compressor ENOSPC, preflight disk reserve, and a kernel file-size limit were
also tested. See the [unmodified failure log](verification/release-wes-2026-10-06/reports/failure-tests-confirmed.log).

## BAF Bandwidth Policy: Original Behavior Retained

**Decision (2026-10-06):** at the user's direction, keep the original Sequenza
BAF estimator unchanged and retain this concern as a known statistical
limitation. Do not substitute a weighted bandwidth selector, change smoothing
parameters, suppress the warnings, or rebaseline outputs for this concern.
There is no active bandwidth-change task. This is not a finding that specific
WES calls are wrong, nor proof that the existing policy is optimal.

The original and rewrite implementations of `b_allele_freq()` use the same
calculation in [sequenza/R/model.R](sequenza/R/model.R) and
[sequenza_redesign/R/model.R](sequenza_redesign/R/model.R):

- Estimate a density from `c(Bf, Af)`, with normalized `good.reads` weights.
- Let R choose the default `bw = "nrd0"` smoothing bandwidth. This rule uses
  the unweighted observations' spread and count, not their read-depth weights.
- Select the strongest density peak and fold values above 0.5 onto the
  minor-allele side.

The weights are used in the density itself; they are not discarded. Bandwidth
controls the width of the smoothing kernels in allele-frequency units, not
genomic window/bin width or the separately calculated `sd.BAF` uncertainty.
R documents that its automatic bandwidth rules do not use observation weights:
[stats::density documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/density.html).

The concern is that uneven coverage and sparse or multimodal observations may
make this unweighted bandwidth choice unsuitable for a weighted density.
Too little smoothing can produce unstable peaks; too much can merge peaks
and shift the representative BAF toward balance. Segment BAF contributes to
purity/ploidy fitting and allele-specific CN calls, so those outputs could be
affected. The direction and magnitude of any effect on the validated WES run
have not been established. Read depth is not a count of independent SNP
observations, so a weighted alternative is not automatically more appropriate.

The WES extraction warning was `Selecting bandwidth *not* using 'weights'`.
A repeat extraction captured 5,105 occurrences and reproduced the segment
statistics; the independent segment audit recorded 380 occurrences. These
are repeated estimator calls, not counts of proven incorrect CN calls.
Reproducibility and agreement with the current model do not validate the
statistical choice, and retaining it does not remove the warning from the
record. The [WES evidence](verification/wes-correctness-2026-10-06/README.md)
remains an unchanged, hash-pinned snapshot of the validation before this
decision.

If this policy is explicitly reopened later, evaluate bandwidth sensitivity
and candidate alternatives on synthetic truth fixtures and real WES data,
including downstream BAF, purity/ploidy, and CN changes. That is deferred
scientific work, not a prerequisite to the next package check. The decision
does not defer any of the separately documented release-validation gates.

## Audit Scope

### Included

The audit followed data through these layers:

1. Tumor/normal pileup interpretation.
2. Reference-base and GC-context handling.
3. Seqz generation and binning.
4. Partition discovery and reuse.
5. Window construction and segmentation.
6. Purity/ploidy fitting inputs.
7. Segment-level allele-specific CN assignment.
8. Sex-chromosome handling.
9. Equality tests, package tests, and build/check behavior.
10. Cached WES result evidence already present in the repository workspace.

### Not Included

The original July audit did not establish clinical validity, compare calls
against an independent truth set, or perform a new full WES/WGS run. The later
October cached-input WES validation and bounded upstream comparisons are
recorded separately above. Independent truth-set, full original-BAM
recomputation, and WGS acceptance are not established.

The following areas need separate statistical or domain review:

- calibration of purity/ploidy likelihood thresholds
- expected CN accuracy against truth-labelled tumors
- sensitivity to tumor purity, subclonality, coverage, and mapping artifacts
- expected behavior in highly rearranged or aneuploid genomes
- clinical reporting and interpretation

## Method and Evidence

The audit used four kinds of evidence:

1. Differential source review between `sequenza/` and `sequenza_redesign/`, and
   between `sequenza-utils/` and `sequenza_core`.
2. Focused, small R and parser probes for boundary and invalid-value behavior.
3. Existing unit and command tests, including inspection of what the tests do
   and do not generate.
4. Cached WES outputs from the original and rewrite paths.

At audit time, the four files compared by the equality harness had identical
SHA-256 values:

| Output | SHA-256 in both paths |
|---|---|
| `tumor_vs_normal_segments.txt` | `2f76004151e2d0729bb6af1924cddde2e93941e6d3f8466d6b370641a8455204` |
| `tumor_vs_normal_mutations.txt` | `b886fa4a63e90c09a1ff1a4b1e31e11ee09737b16c13991085981d96491acc37` |
| `tumor_vs_normal_alternative_solutions.txt` | `49b95a15d3777b32856888984efba84e91299c77e2a0bc0cd278acda77b6881e` |
| `tumor_vs_normal_confints_CP.txt` | `52cad41a446690999b3dd3e2e66209fa87a20f53e99e5dfff1b87dce38a16a08` |

This exact match is important compatibility evidence. It also demonstrates the
central audit warning: both paths can agree exactly while both contain the same
incorrect CN calls.

The underlying run metadata, independently recomputed input and result hashes,
dependency inventories, logs, and external-archive manifest are preserved in
`verification/legacy-wes-parity-2026-07-03/`. The associated large reproducible
payload is staged outside Git as documented by `external_archive/README.md`.
That evidence is historical and does not replace a fresh equality gate for the
later audit fixes.

Focused C++/Python seqz tests passed in the available environment. The broader
Python discovery run reported 33 tests: 25 passed, six command-level tests
failed because `tabix` was unavailable in the host environment, and two were
skipped for the same environment limitation. The package check log showed that
the R `testthat` suite was skipped entirely.

## Severity Definitions

- **Critical**: can directly produce scientifically incorrect primary CNV calls
  on plausible input without a hard failure.
- **High**: can materially corrupt CNV inputs/results, apply the wrong biological
  model, reuse invalid results, or create false confidence in the release gate.
- **Medium**: breaks an advertised mode or a realistic edge case, or introduces
  a localized but meaningful numerical/functional error.
- **Low**: hardening or packaging issue with limited immediate effect on the
  main tested path.

## Detailed Findings

### CNV-001: Zero Uncertainty Can Produce Arbitrary Copy Number

- **Severity:** Critical
- **Origin:** Inherited from the original R implementation
- **Affected stage:** Segment-level allele-specific CN assignment

#### Remediation status (2026-08-25)

**Status: fixed in the rewrite.** All BAF-based fitting and final segment
assignment now pass through one `normalize.baf.evidence()` policy. For each
observed signal independently, it uses the median of strictly positive finite
segment SDs as the robust fallback, replaces zero, negative, missing, and
nonfinite SDs with that value, and bounds usable SDs below by `0.001`. The floor
is one part per thousand on the dimensionless BAF and depth-ratio scales and
matches the three-decimal adjusted-ratio precision used during extraction.

Observed components require finite strictly positive weights. A component with
no defensible SD is omitted; BAF omission also makes allele-specific `A` and `B`
explicitly missing. A row with neither component fails instead of receiving a
CN state. Only finite candidate posteriors may be selected, `baf.model.fit()`
rejects nonfinite grid scores, result preparation rejects nonfinite segment
scores, and the writer refuses to serialize them. The earlier fitting-only
maximum-SD substitution was removed, so fitting and final assignment cannot
drift onto different uncertainty policies. The original package remains
unchanged as a legacy compatibility baseline.

Focused `CNV-001` tests cover independent median pooling, the `0.001` floor,
zero, negative, `NA`, `NaN`, and infinite SDs, both-zero and all-zero inputs,
zero, negative, missing, and infinite weights, ratio-only and BAF-only calls,
ratio-priority behavior, global fitting, final assignment, and the write guard.
All eight focused blocks and 75 assertions pass. The composed-package suite
passes all 45 blocks and 325 assertions. `R CMD check --as-cran --no-manual`
completes with no errors or warnings; its five NOTEs are environmental or
pre-existing portability findings.

A read-only rescore of all 381 cached rewrite WES segments at their recorded
cellularity `1`, ploidy `3.2`, and average depth ratio eliminated all nine
nonfinite scores: the recomputed table has zero nonfinite `LPP` values. Eight of
those nine rows changed total CN, as expected for removal of an arbitrary
legacy selection. No WES output was overwritten or rebaselined, and the
release-scale WES/WGS gates remain pending independent review.

#### Affected and fixed code

- `sequenza/R/bayes.R:65`
- `sequenza/R/results.R:124`
- `sequenza_redesign/R/bayes.R:41`
- `sequenza_redesign/R/fit.R:23`
- `sequenza_redesign/R/results.R:143`
- `sequenza_redesign/R/results.R:233`

#### Observed behavior

`baf.bayes()` calculates likelihood scales as:

```r
sd.ratio / sqrt(weight.ratio)
sd.Bf / sqrt(weight.Bf)
```

It checks whether values are `NA`, but it does not require the standard
deviations and weights to be finite and strictly positive. When a segment has
`sd.ratio == 0` or `sd.BAF == 0`, the Student-t likelihood calculation can
produce nonfinite scores. `which.max()` then selects a model row despite the
likelihood vector no longer representing a valid comparison.

A focused probe with diploid-looking input (`depth.ratio=1`, `Bf=0.5`) and zero
uncertainties returned `CNt=1`, `A=1`, `B=0`, and `LPP=-Inf`. That result is an
implementation artifact rather than a supported statistical conclusion.

The cached original and rewrite WES segment files each contain nine rows with
`LPP=-Inf`. A concrete rewrite example is:

- `ephemeral_build_testdata/out_wes_redesign300/results/tumor_vs_normal_segments.txt:266`
- chromosome `chr14`
- `sd.BAF=0`
- `depth.ratio=2.95548496348871`
- selected `CNt=1`
- `LPP=-Inf`

The original calculates average segment uncertainties in
`sequenza/R/results.R:124`, but those values are not used to repair or replace
invalid per-segment values. The rewrite locally replaces zero values while
fitting in `sequenza_redesign/R/fit.R:29`, but that local copy does not repair
the segment values later passed by `sequenza.prepare.results()`. It also fails
when every observed standard deviation is zero because the maximum remains
zero.

#### Correctness impact

This defect changes the primary result: total and allele-specific copy number.
It can also contaminate downstream LOH interpretation and mutation copy-number
assignment. Since the output is syntactically valid, users and pipelines may
accept the call without noticing that the likelihood was nonfinite.

#### Required correction

Implement one shared uncertainty-normalization function and use it before both
global fitting and final segment assignment.

The function must:

1. Reject nonfinite or nonpositive weights.
2. Separate valid positive finite uncertainties from zero, missing, and
   nonfinite values.
3. Derive a documented pooled fallback independently for depth ratio and BAF
   from valid segments.
4. Apply a defensible lower uncertainty floor so a numerically exact segment
   does not imply infinite statistical certainty.
5. Omit a likelihood component when there is no defensible uncertainty estimate
   for that component, or fail explicitly if no model remains evaluable.
6. Reject any result containing a nonfinite posterior score before writing it.

The preferred initial policy is a robust pooled estimate from strictly positive
finite segment SDs, with a separately documented minimum floor. If no positive
SD exists for one signal, do not silently substitute zero; either use the other
signal alone or stop with a diagnostic. The exact floor is a statistical design
decision and must be recorded in code documentation and tests.

#### Required tests

- A diploid synthetic segment with zero BAF SD returns a finite score and the
  expected diploid state.
- Zero ratio SD, zero BAF SD, both zero, `NA`, `NaN`, and `Inf` are tested
  separately.
- Zero or negative weights fail clearly.
- An all-zero-SD chromosome does not select an arbitrary first model row.
- Every written segment has finite `LPP`, or an explicit documented missing
  state if the model intentionally declines to call it.
- The cached nine nonfinite WES rows are eliminated or explicitly marked
  uncallable after recomputation.

#### Definition of done

No CN state may be selected from an all-nonfinite likelihood vector. The WES and
WGS gates must report zero nonfinite likelihoods and zero silently arbitrary CN
calls.

### CNV-002: Sex-Chromosome Labels Do Not Match Pipeline Output

- **Severity:** High
- **Origin:** Inherited R defaults combined with current GRCh38 naming
- **Affected stage:** Fitting, CN assignment, mutation CN assignment

#### Remediation status (2026-08-24)

**Status: fixed in the rewrite.** `canonicalChrom()` is now the single label
contract for numeric IDs, prefix-free aliases, and the internal `chr1` through
`chrY` representation. Partition lookup and extraction use it directly;
segmentation and cytoband paths use it through `numericChrom()`; fitting and
result construction canonicalize the complete extraction object before any
sex-chromosome comparison. A single input that mixes prefixed and prefix-free
labels fails instead of being partially normalized.

The R fitting and result APIs now require `sex="female"` or `sex="male"`.
There is no implicit female model. An explicitly supplied legacy `female=`
logical remains accepted, but an omitted model, invalid value, or conflict
fails. Fitted cellularity/ploidy tables retain sex provenance, and result
construction rejects a table fitted under the other model.

Female results exclude Y while retaining diploid X. Male X and Y use the
haploid normal model for both segments and mutations. Every emitted segment
now carries an explicit `CNn` column, matching the existing mutation `CNn`
provenance. Results retain `sex`, canonical X/Y labels, and the compatibility
`female` value; written metadata includes the selected sex.

Both production runners require `--sex female|male` and pass the same value to
fitting and result construction. The WGS wrapper and WES equality harness
propagate it as well. Each runner writes a run manifest containing sex, and sex
is part of the versioned equality-result cache key and its hashed manifest, so
results from one model cannot be reused under the other.

Six focused CNV-002 blocks and 31 assertions cover explicit configuration,
female Y exclusion, male X/Y segment and mutation `CNn=1`, alias equivalence,
mixed-label rejection, fit/result provenance consistency, and written
metadata. The complete composed-package suite passes all 51 blocks and 356
assertions. The lightweight runner contract test passes, all affected shell
files pass `bash -n`, and `R CMD check --as-cran` completes with no errors or
warnings; its five NOTEs are environmental or pre-existing portability
findings. No cached WES output was overwritten or rebaselined, and the
release-scale WES/WGS gates remain pending independent review.

#### Affected code

- `sequenza-utils_redesign/sequenza_core/src/core.cpp:38`
- `sequenza/R/fit.R:1`
- `sequenza/R/results.R:115`
- `sequenza_redesign/R/fit.R:1`
- `sequenza_redesign/R/results.R:98`
- `run_sequenza_redesign.sh:439`
- `run_sequenza_cnv.sh:590`

#### Observed behavior

The native preprocessing path emits canonical chromosome names `chr1` through
`chr22`, `chrX`, and `chrY`. The R API defaults use:

```r
XY = c(X = "X", Y = "Y")
```

No normalization occurs before comparisons. Therefore:

- a female run does not recognize `chrY` as Y and does not exclude it;
- a male run does not recognize `chrX` or `chrY` as haploid normal chromosomes;
- mutation calls on male X/Y use `CNn=2` rather than `CNn=1`;
- the command-line runners do not expose sex and silently use `female=TRUE`.

The cached result contains a `chrY` segment even though the default female path
was used:

- `ephemeral_build_testdata/out_wes_redesign300/results/tumor_vs_normal_segments.txt:382`
- selected `CNt=3`, `A=2`, `B=1`

#### Correctness impact

The wrong normal copy-number model changes X/Y likelihoods and allele-specific
CN calls. Female Y output is also biologically inconsistent with the configured
model unless the input has a specifically documented Y-like mapping artifact
policy.

#### Required correction

1. Add one chromosome canonicalization function used by extraction,
   segmentation, fitting, results, cytobands, and partition discovery.
2. Choose one internal convention. For the current GRCh38 pipeline, use
   `chr1`...`chrY` internally.
3. Replace hardcoded `X`/`Y` comparisons with normalized labels.
4. Add a required or prominently explicit CLI option such as
   `--sex female|male`. Avoid an invisible default in production execution.
5. Pass the same sex configuration to `sequenza.fit()` and
   `sequenza.results()`.
6. Define how unknown or unreported sex is handled. It must not silently select
   the female model.

#### Required tests

- Female fixture: Y is excluded according to the documented policy.
- Male fixture: X/Y use `CNn=1` in segment and mutation calculations.
- `X`, `Y`, `chrX`, and `chrY` normalize identically.
- Mixed naming in one input is rejected rather than partially normalized.
- CLI sex reaches both fitting and result construction.

#### Definition of done

Every X/Y result must carry the intended normal-copy-number model, and the
selected sex must be present in the run manifest and result metadata.

### PRE-001: Boundary Variants Receive the Previous Bin's GC

- **Severity:** High
- **Origin:** Inherited from Python and deliberately preserved in C++
- **Affected stage:** Seqz binning and GC normalization input

#### Remediation status (2026-08-24)

Fixed in both the native production binner and the Python reference binner.
Window rollover is evaluated before the current row is appended or buffered,
so a boundary variant is emitted only with its new window's GC. Independent
fixtures cover both distance-based and chromosome-transition boundaries.

#### Affected code

- `sequenza-utils/sequenza/seqz.py:177`
- `sequenza-utils_redesign/sequenza_core/src/core.cpp:1697`
- `sequenza-utils_redesign/test/test_seqz.py:135`

#### Observed behavior

The original binner appends a variant row to `buffer_line` before deciding that
the row starts a new window. It then flushes the previous window and replaces
the GC value of every buffered variant, including the new-window variant, with
the previous window's average GC.

The C++ implementation reproduces the same ordering: it adds the current
variant to `buffered_variant_lines` before calling
`should_start_new_window()`. The existing test explicitly names and preserves
the behavior. In its fixture, a variant at position 160 with source GC 50 is
written with GC 60 from the preceding window.

#### Correctness impact

The first retained variant after each crossed window or chromosome boundary can
receive the wrong GC covariate. That value feeds GC correction and can alter
adjusted depth ratios, segmentation, mutation rows, and ultimately CN calls.
The number of affected rows scales with genome size and bin boundaries.

#### Required correction

Reorder the binner:

1. Parse the current row.
2. If it begins a new window, flush only the previous window and its variants.
3. Reset and initialize the new window.
4. Add the current row to the new window.
5. Buffer the current variant for the new window.

The original implementation may retain a separately named legacy mode only for
reproducibility. Correct behavior must be the production default.

#### Required tests

- A variant exactly at the first position beyond a window receives the new
  window GC.
- A variant at a chromosome transition receives the new chromosome/window GC.
- Nonvariant boundary rows are assigned once and only once.
- Empty, single-row, exact-boundary, and multi-window fixtures are covered.
- Tests assert independently calculated expected values, not merely Python/C++
  equality.

#### Definition of done

Each variant's binned GC must be derived from the window containing that
variant. Corrected C++ and corrected reference behavior must agree.

### OPS-001: Cache Validation Can Accept Partial or Stale Results

- **Severity:** High
- **Origin:** Rewrite orchestration
- **Affected stage:** Preprocessing, package installation, equality testing

#### Remediation status (2026-08-24)

The seqz partition, native-package installation, and equality-result cache
failures are fixed:

- partitions are written to unique same-directory temporary files and renamed
  only after output and tabix readers close successfully;
- partition reuse requires the exact manifest-selected files, exact headers
  and sizes, a matching input/options/native-source key, and a verified
  SHA-256 manifest;
- package installation and the CMake archive cache use content hashes that
  include C++ sources, headers, CMake definitions, R/package files, and data;
- equality reuse requires all four compared outputs, a source/input/R-library
  key, and a verified SHA-256 result manifest;
- mismatched existing artifacts fail with a manual cleanup command rather than
  being silently repaired.

The remaining pileup cache is now fixed. `compute_pileup.sh` writes merged
output and its index through a unique same-filesystem temporary directory,
publishes a SHA-256 artifact manifest, and commits an input/options/tool/source
key last as the completion marker. Reuse validates BAM, BAI, FASTA, FAI,
chromosome scope, fixed quality thresholds, executable identities, source, and
both output hashes. Incomplete, stale, or corrupt caches fail hard with a
manual cleanup command, including under `--force`; key and artifact mismatches
also report expected and actual SHA-256 values.
The equality harness no longer bypasses this validation.

#### Affected code

- `sequenza-utils_redesign/sequenza_core/src/core.cpp:1864`
- `run_sequenza_redesign.sh:201`
- `run_sequenza_redesign.sh:352`
- `compute_pileup.sh:228`
- `test_redesign_equal.sh:1282`

#### Failure mode A: interrupted partition generation

Each worker opens its final partition path and immediately writes a header. If
the process is killed, runs out of memory, loses disk space, or fails while
reading tabix data, nonempty final files can remain. The runner treats all 24
nonempty files as a complete cache. A set of header-only or truncated files can
therefore bypass preprocessing on the next run.

#### Failure mode B: semantic cache staleness

Partition reuse does not bind outputs to:

- normal and tumor pileup identity
- pileup index identity
- reference FASTA and FAI identity
- assembly
- region selection
- bin and GC window sizes
- depth and allele thresholds
- core build/source identity
- expected row counts or final status

Changing one of those inputs while retaining the same output prefix can reuse a
scientifically unrelated result.

`compute_pileup.sh` similarly reuses a nonempty indexed output without proving
which BAM, reference, chromosome list, or command options produced it.

#### Failure mode C: stale installed native package

Before remediation, the redesign package-install cache watched R files, `DESCRIPTION`, and
`NAMESPACE`, but not all C++ sources, headers, `Makevars`, packaged data, or
bundled core files. A C++-only change can leave an older installed shared object
active.

#### Failure mode D: false equality reuse

The equality harness reuses a result tree when only the segment output exists.
It does not prove that the mutations, confidence intervals, alternative
solutions, inputs, code version, or configuration belong to the same run.

#### Correctness impact

These failures can produce a successful command or equality result from stale,
truncated, or mismatched data. This is more dangerous than a clean failure
because the output appears current.

#### Required correction

1. Write every partition to a unique temporary path in the destination
   filesystem.
2. Close and validate the file before an atomic rename to its final path.
3. Remove temporary files after failure, but do not silently repair an existing
   final artifact whose recorded hash does not match.
4. Write one atomic completion manifest only after all partitions validate.
5. Validate the manifest before reuse.
6. Hash the full package source set for install reuse, including R, C++, headers,
   `Makevars`, metadata, and generated package data.
7. Give the equality result tree its own manifest and require all compared
   outputs.

A partition manifest should include at least:

- manifest schema version
- program/package version and source/build identifier
- hashes or immutable content identifiers for normal pileup, tumor pileup,
  indices, FASTA, and FAI
- assembly and sex model
- normalized region list
- all preprocessing thresholds and window sizes
- expected and actual partition set
- header/schema version and row count per partition
- hash and byte size per completed partition
- successful completion marker and timestamp

Thread count may be recorded for provenance but should not affect semantic
cache validity if serial and parallel execution is guaranteed deterministic.

#### Required tests

- Kill generation after headers are written; the next run must not reuse it.
- Truncate one partition; validation must fail before R analysis.
- Change one input hash or option while keeping the prefix; reuse must fail.
- Modify only a C++ source file; package installation must rebuild.
- Remove one equality output while keeping segments; the harness must rerun or
  fail according to policy.
- Existing mismatched cache artifacts must fail with expected hash, actual hash,
  path, and a manual cleanup command. They must not be overwritten automatically.

#### Definition of done

No cache entry is reusable without a matching completion manifest and validated
artifacts. Interrupted runs cannot leave final-looking output.

### PRE-002: Cross-Input and FASTA Reference Consistency Is Not Enforced

- **Severity:** High
- **Origin:** The original assumes a shared BAM/FASTA path; the pileup-first
  rewrite exposes the assumption as a public-input risk
- **Affected stage:** Pileup parsing and GC calculation

#### Remediation status (2026-08-24)

Fixed in the native preprocessing boundary. Before any final partition is
cleaned or committed, a parallel streaming preflight requires equal coordinates
and reference bases for matched normal/tumor rows and compares those bases to
the selected FASTA through thread-isolated HTSlib faidx handles. The FAI must
contain every selected contig; production `hg38` runs require the canonical
`chr1`-`chr22`, `chrX`, and `chrY` lengths shared by supported GRCh38 patch
releases. Reference, FAI,
assembly/profile, pileup, index, and seqz-cache identities are recorded in
cache and run provenance. Focused tests cover both mismatch classes, rejected
and accepted GRCh38 lengths, and prove validation precedes partition commit.

#### Affected code

- `run_sequenza_redesign.sh:258`
- `sequenza-utils_redesign/sequenza_core/src/core.cpp:1745`
- `sequenza-utils/sequenza/seqz.py:30`

#### Observed behavior

The runner checks only that pileups, indices, and FASTA exist. For matched
normal/tumor rows, C++ parses the tumor pileup using `normal_row.ref`; it does not
first require `tumor_row.ref == normal_row.ref`. Mpileup `.` and `,` tokens are
therefore interpreted against the normal base even if the tumor file reports a
different reference.

The supplied FASTA is used for GC windows, but the pipeline does not establish
that pileup reference bases and contig lengths came from that FASTA. The
`--assembly hg38` value selects cytobands but does not prove that the FASTA is a
supported GRCh38 sequence or naming profile.

#### Correctness impact

A normal/tumor reference mismatch corrupts allele counts at affected loci. A
pileup/FASTA mismatch combines alleles from one reference with GC correction
and cytobands from another. Both can alter primary CNV results without an
obvious parser error.

#### Required correction

1. Require equal chromosome, position, and reference base for every paired row.
2. Report the first mismatch with file names and locus.
3. Compare pileup reference bases against the supplied FASTA at matched loci,
   preferably while the FASTA sequence is already available to the native core.
4. Validate canonical GRCh38 contig names and lengths against an allowlist that
   supports the explicitly accepted GRCh38 patch variants.
5. Record FASTA, FAI, and assembly provenance in the run manifest.
6. Reject mixed naming and unsupported contigs unless a documented filtering
   policy handles them before the CNV stage.

#### Required tests

- Normal and tumor reference bases differ at one coordinate: hard failure.
- Pileup and FASTA reference bases differ: hard failure.
- FAI contig length differs from an accepted GRCh38 profile: hard failure.
- Each supported GRCh38 patch profile passes.
- Failure occurs before any final partition is committed.

#### Definition of done

Every allele count, GC value, and cytoband lookup in a run must be tied to one
validated reference assembly identity.

### QA-001: Strict Package Checking Can Skip the R Test Suite

- **Severity:** High
- **Origin:** Rewrite build/test infrastructure
- **Affected stage:** Release confidence

#### Remediation status (2026-07-15)

The skip defect is fixed. `tests/testthat.R` now fails when `testthat` is
unavailable, the strict composition path installs it as a build/test-only
dependency, and `_R_CHECK_FORCE_SUGGESTS_` is enabled. A verification check ran
the suite and initially exposed five unsuccessful tests, all of which are now
fixed. The 2026-08-24 strict `R CMD check --as-cran` run executed 51 test blocks
and 356 assertions with zero failures, warnings, or skips; only five
environmental or package-portability NOTEs remain.

#### Affected code

- `compose_sequenza_redesign_cran_bundle.sh:248`
- `sequenza_redesign/tests/testthat.R:1`
- `sequenza_redesign/tests/testthat/test.cytobands.R:17`
- `sequenza_redesign/tests/testthat/test.read.R:91`
- `test_redesign_equal.sh:1494`

#### Observed behavior

The bundle script labels its operation a strict `R CMD check --as-cran`, but
sets `_R_CHECK_FORCE_SUGGESTS_=false`. The test entry point silently prints a
message and succeeds when `testthat` is absent. The cached check log confirms
that all `testthat` tests were skipped at
`ephemeral_build_testdata/sequenza_redesign_cran_bundle/check/sequenza.Rcheck/tests/testthat.Rout:18`.

This skip hides at least two current contradictions:

1. The cytoband test expects `getArms()` to accept `chr1`, `chrX`, and `chrY`,
   while `numericChrom()` converts those strings to `NA`.
2. Before IO-001 was fixed, the partition test expected
   `is.seqz.partition.prefix()` to reject an incomplete prefix while the
   implementation accepted any one partition. Manifest-backed discovery now
   rejects missing, malformed, changed, or scope-inconsistent sets.

The WES equality harness compares four final files. It does not independently
assert biological invariants, all intermediate seqz values, finite model
scores, sex-chromosome behavior, or supported edge cases. Shared defects pass
the equality gate by construction.

#### Correctness impact

The release gate can report success without executing its unit tests. Equality
can also promote an inherited defect into the rewrite because the original is
treated as the expected result.

#### Required correction

1. Make the internal strict build environment install all test dependencies.
2. Make the strict gate fail if `testthat` is unavailable or if zero tests run.
3. Keep `testthat` as a build/test dependency only; it need not become a runtime
   dependency.
4. Fix currently contradictory tests before enabling the gate.
5. Add an explicit test-count assertion to CI output.
6. Split testing into compatibility tests and independent correctness tests.

#### Required test categories

- unit tests with hand-calculated expected values
- property tests for finite outputs, count conservation, interval assignment,
  and deterministic parallel behavior
- parser grammar tests covering all legal mpileup tokens
- synthetic end-to-end tests with known CN states
- original/rewrite differential tests that classify expected bug-fix differences
- WES and WGS integration tests with manifests and resource guards

#### Definition of done

A strict check must fail when tests are missing, skipped, or unexpectedly zero.
Passing parity alone must never be described as proof of CNV correctness.

### CNV-003: Missing Ratios Remain in the Weighted Denominator

- **Severity:** Medium
- **Origin:** Inherited
- **Affected stage:** Segment summary statistics

#### Remediation status (2026-08-24)

**Status: fixed in the rewrite.** `sequenza_redesign::segment.breaks()` now
constructs independent paired-validity masks for ratio and BAF summaries. Ratio
values, weights, counts, and standard deviations use exactly the same finite
observations; weighted ratios additionally require finite positive normal-depth
weights. BAF summaries require finite `Af`, `Bf`, and positive finite
`good.reads`. Empty valid sets produce explicit `NA` statistics with count zero
instead of zero or a nonfinite result. The original package remains unchanged as
a legacy compatibility baseline.

Focused `CNV-003` tests cover the original `NA, 2` reproducer, `NaN`, `Inf`,
nonpositive and nonfinite weights, weighted/unweighted consistency, all-missing
ratios, and independent BAF validity. These tests remain green in the current
composed-package suite.

#### Affected code

- `sequenza/R/segments.R:119`
- `sequenza/R/segments.R:152`
- `sequenza_redesign/R/segments.R:117`
- `sequenza_redesign/R/segments.R:150`

#### Observed behavior

For weighted segment means, the implementation calculates:

```r
rw <- adjusted.ratio * weight
sum(rw, na.rm = TRUE) / sum(weight, na.rm = TRUE)
```

If `adjusted.ratio` is missing but its weight is finite, the numerator omits the
row and the denominator retains its weight. A focused two-row example with
equal weights and ratios `NA, 2` returns 1 instead of 2.

#### Correctness impact

The segment depth ratio is biased toward zero whenever invalid ratios coexist
with valid positive weights. That ratio is a direct input to purity/ploidy and
segment CN inference.

#### Required correction

Construct one paired validity mask for ratio and weight. Use exactly that mask
for numerator, denominator, count, and SD. Apply the same rule independently to
BAF values and BAF weights. If no valid observation remains, return an explicit
missing segment statistic rather than zero.

#### Required tests

- `NA, 2` with equal weights returns 2 and count 1.
- `NaN`, `Inf`, nonpositive weights, and all-missing input are covered.
- Weighted and unweighted paths use consistent valid-row definitions.
- Segment counts equal the number of observations actually used.

### CNV-004: Segment-Start Observations Can Be Dropped

- **Severity:** Medium
- **Origin:** Inherited
- **Affected stage:** Mapping loci into segmented intervals

#### Remediation status (2026-08-24)

**Status: fixed in the rewrite.** `sequenza_redesign::segment.breaks()` no
longer flattens starts and ends into alternating `cut()` bins. Each chromosome's
segments are validated as ordered, finite, nonoverlapping closed intervals, and
every finite locus is mapped directly to at most one `[start, end]` interval.
Loci in gaps or outside all intervals remain intentionally unassigned. One-base
intervals are preserved, while intervals that share a coordinate or otherwise
overlap fail before summary statistics are produced. The original package
remains unchanged as a legacy compatibility baseline.

Focused `CNV-004` tests cover first and later starts, interval ends, contiguous
and gapped intervals, outside loci, one-base intervals, overlap rejection, and
assignment conservation. All 18 focused assertions pass. The current composed
package suite passes all 31 test blocks and 123 assertions. The strict
`R CMD check --as-cran --no-manual` passes code, examples, and tests with no
errors or warnings; its five NOTEs are environmental or pre-existing
package-portability findings.

#### Affected code

- `sequenza/R/segments.R:144`
- `sequenza/R/segments.R:195`
- `sequenza_redesign/R/segments.R:134`
- `sequenza_redesign/R/segments.R:143`
- `sequenza_redesign/R/segments.R:193`

#### Observed behavior

The code flattens segment starts and ends into one break vector, applies
`cut()` with default boundary semantics, and then retains alternating rows.
`cut()` excludes the lowest endpoint unless `include.lowest=TRUE`; later segment
starts can also be assigned to artificial gap intervals that are subsequently
discarded.

A focused segment with positions 1, 2, and 3 over interval `[1,3]` reports only
two ratio and BAF observations.

#### Correctness impact

Counts, weighted means, BAF estimates, and SDs can change at every segment
boundary. Small segments are disproportionately affected.

#### Required correction

Do not encode segments as alternating `cut()` intervals. Map each locus
directly to explicit nonoverlapping intervals with documented closed-boundary
semantics, preferably `[start, end]` for genomic coordinates. Validate that:

- every retained locus belongs to exactly one segment;
- no locus in a gap is assigned;
- overlapping segments fail;
- segment starts and ends are both handled intentionally.

#### Required tests

- Loci exactly at first start, every later start, every end, and just outside.
- Contiguous, gapped, one-base, and overlapping intervals.
- Conservation: assigned plus intentionally unassigned loci equals input loci.
- The three-position example reports count 3.

### CNV-005: Fast Segmentation Fails on Canonical Chromosome Names

- **Severity:** Medium
- **Origin:** Vendored behavior exposed by rewrite naming
- **Affected stage:** Optional `breaks.method="fast"` segmentation

#### Remediation status (2026-07-15)

Fixed. The vendored chromosome normalizer now accepts numeric, prefix-free,
and anchored `chr`-prefixed canonical chromosomes, maps X/Y consistently, and
rejects missing, non-canonical, or accidental embedded-prefix labels. Cytoband
arm assignment and both segmentation boundaries use this same normalizer.

Fast segmentation now normalizes before entering the vendored algorithms,
preserves canonical input naming on output (including `chrX` and `chrY`), and
does not print its former row-count debug line. Regression tests cover all 24
canonical labels, prefix-free equivalence, p/q arm assignment, unsupported
contigs, mixed naming conventions, and the fast segmentation path. Focused
`aspcf` and `pcf` tests cover the other two segmentation implementations.

Current-head verification rebuilt the composed package, ran all 22 `testthat`
blocks, and ran full-WES `breaks.method="fast"` extraction across all 24
chromosomes. The fast path returned 194 segments with nonempty results for
every chromosome. A fresh WES baseline-versus-redesign run also matched all
four compatibility outputs: segments, mutations, alternative solutions, and
cellularity/ploidy confidence intervals.

#### Affected code

- `sequenza_redesign/R/segments.R:58`
- `sequenza_redesign/R/numericChrom.r:38`
- `sequenza_redesign/man/workflow.Rd:60`

#### Observed behavior

`breaks_fast()` passes `chr1`-style names into vendored copynumber functions.
`numericChrom()` recognizes only numeric names and exact `X`/`Y`, so
`as.numeric("chr1")` becomes `NA`. A focused `breaks_fast()` probe with `chr1`
failed with incompatible row counts. Direct calls with `chr1`, `chrX`, and
`chrY` all normalize to missing values.

The default segmentation path strips the prefix before calling the vendored
code, which is why the main WES fixture does not expose this defect.

#### Required correction

Normalize chromosome labels once at the package boundary using an anchored
`^chr` rule. Accept only documented canonical values after normalization and
reject unknown labels. Remove debug output from `breaks_fast()` and ensure its
result is normalized back to the package's internal convention exactly once.

#### Required tests

- All segmentation modes accept canonical `chr1`...`chrY` input.
- Prefix-free and prefixed input produce equivalent results.
- Unknown contigs fail with a useful error.
- Cytoband arm assignment and segmentation use the same normalization function.

### IO-001: Intersection Output Conflicts With Canonical-24 Reading

- **Severity:** Medium
- **Origin:** Rewrite interface contradiction
- **Affected stage:** Transition from native preprocessing to R analysis

#### Remediation status (2026-07-15)

Fixed with the subset-aware option. The native API returns the resolved
selection, canonical presence in both pileups, ignored contigs, and output
row/byte counts. The R wrapper publishes a versioned
`<prefix>.partitions.tsv` only after every native worker succeeds.

The package reader, GC statistics, extraction, runner cache, and equality
harness now consume that manifest. They require exactly its selected files and
reject stale unselected canonical files. Header-only selected partitions remain
visible in provenance but are skipped by analysis. Cache hashes cover both the
scope manifest and every selected partition.

#### Affected code

- `sequenza_redesign/R/sequenza_core_bindings.R:10`
- `sequenza-utils_redesign/sequenza_core/src/core.cpp:683`
- `run_sequenza_redesign.sh:26`
- `run_sequenza_redesign.sh:201`
- `sequenza_redesign/R/read.R:18`
- `sequenza_redesign/R/gcstats.R:12`

#### Previous behavior

Both the R wrapper and CLI default to `chromosome_selection="intersection"`.
The native core correctly emits only canonical chromosomes present in both
pileups. Downstream shell and R code nevertheless require all 24 partition
files. Therefore the advertised intersection mode succeeds only when the
intersection happens to contain all canonical chromosomes.

Targeted inputs, intentionally restricted inputs, and data without Y can finish
native preprocessing and then fail before analysis.

#### Implemented contract

`intersection` is the default and is subset-aware end to end. It selects only
canonical chromosomes represented in both tabix indexes. `canonical24` is an
explicit strict-autosome mode: it requires `chr1` through `chr22` in both
inputs, then includes `chrX` and `chrY` only when present in both. Female inputs
without Y and male inputs with Y therefore use the same mode. Noncanonical
contigs are never silently promoted into the CNV scope.

This resolves preprocessing scope only. The downstream normal-copy-number sex
model was subsequently made explicit in production execution by the CNV-002
remediation above.

The scope sidecar records all 24 canonical presence/selection states plus
ignored-contig records. `data_rows=0` distinguishes a selected chromosome that
produced no usable seqz rows from a chromosome that was not selected.

#### Required tests

- Canonical 24 inputs complete end to end.
- Missing Y is accepted by `canonical24`; sex chromosomes use the two-input
  intersection while all autosomes remain mandatory.
- A three-chromosome intersection either completes end to end or is rejected at
  argument validation, depending on the selected contract.
- No mode creates a successful native result that the R layer cannot consume.

### PRE-003: Reference-Skip Tokens Desynchronize Mpileup Qualities

- **Severity:** Medium
- **Origin:** Rewrite parser divergence
- **Affected stage:** Allele counting

#### Remediation status (2026-07-15)

Fixed in the C++ parser. `<` and `>` now consume exactly one quality character,
reset rollback state, and contribute no nucleotide count. Focused regression
tests cover both tokens followed by a low-quality nucleotide.

#### Affected code

- `sequenza-utils_redesign/sequenza_core/src/parsers.cpp:100`
- `sequenza-utils/sequenza/pileup.py:135`
- `sequenza-utils_redesign/test/test_seqz.py:20`

#### Observed behavior

Valid mpileup reference-skip tokens `<` and `>` consume a quality position but
are not nucleotide observations. The C++ parser handles them as unknown tokens:
it advances the pileup index but not the quality index. The next base is then
tested against the wrong quality character.

A focused input with pileup `<A`, qualities `I!`, and quality threshold 53
counts `A` in C++ because it receives the skip token's high quality. The Python
reference consumes the quality position and rejects the low-quality `A`. The
same divergence occurs with `>A`.

The current fuzz generator creates only A/C/G/T and reference matches, so it
cannot discover this grammar error.

#### Correctness impact

Allele counts can be wrong for valid pileups containing reference skips. This is
less common in ordinary short-read DNA WGS than in spliced data, but the parser
accepts the input and must implement the grammar correctly.

#### Required correction

Add explicit `<` and `>` handling that consumes one quality character, records
no nucleotide count, and resets any end-of-read rollback state as required by
the chosen mpileup semantics. Document every supported token class.

#### Required tests

- `<` and `>` before high- and low-quality bases.
- Starts, ends, insertions, deletions, deletion placeholders, `N`, and malformed
  sequences.
- Property: quality index consumption equals the number of quality-bearing
  pileup observations.
- Grammar-aware fuzzing, not only nucleotide-count fuzzing.

### CNV-006: Sparse Chromosomes Can Produce Malformed Windows

- **Severity:** Medium
- **Origin:** Inherited
- **Affected stage:** Windowed ratio and BAF summaries

#### Remediation status (2026-08-24)

**Status: fixed in the rewrite.** `windowValues()` and `windowBf()` now share
one validated window-layout implementation. Completely empty inputs return an
empty list, chromosomes without finite positions return typed zero-row summary
tables, and every nonempty chromosome span no larger than the requested window
produces exactly one bounded summary. Longer spans preserve the established
overlap geometry while including the first coordinate. Window bounds are always
finite, and invalid overlap settings fail before coordinate construction. The
original package remains unchanged as a legacy compatibility baseline.

Focused `CNV-006` tests cover empty chromosomes, one locus at and beyond the
start coordinate, two-locus short spans, exact spans, natural start coordinates,
multiple-chromosome order, longer spans, overlap 0, 1, and 2, deterministic
counts and bounds, and invalid overlap geometry. All six focused blocks and 127
assertions pass. The current composed package suite passes all 37 test blocks
and 250 assertions. The strict
`R CMD check --as-cran --no-manual` passes code, documentation, examples, and
tests with no errors or warnings; its five NOTEs are environmental or
pre-existing package-portability findings.

#### Affected code

- `sequenza_redesign/R/extract.R:1`
- `sequenza_redesign/R/windows.R:17`
- `sequenza_redesign/R/windows.R:57`

#### Observed behavior

`sequenza.extract()` defaults to overlap 1. For a chromosome span shorter than
the requested window, the number of constructed windows can become zero.
The code then uses `1:nWindows`; in R, `1:0` is `c(1, 0)`, not an empty index.
This can produce an extra malformed window with an `NA` endpoint.

A focused two-position chromosome reproduced two output windows, one with an
`NA` end, instead of one valid summary or an explicit no-window result.

#### Correctness impact

Sparse WES chromosomes, targeted panels, or restricted test inputs can produce
malformed segmentation input rather than a clear result.

#### Required correction

Use `seq_len(nWindows)` only after explicitly defining behavior for
`nWindows <= 0`. Prefer producing one bounded window for a nonempty short span
when that is statistically meaningful; otherwise return a typed empty result
with a diagnostic. Apply identical behavior to `windowValues()` and
`windowBf()`.

#### Required tests

- Empty chromosome, one locus, two loci, span below window, exact window, and
  span above window.
- Overlap 0, 1, and larger valid values.
- No result may contain an `NA` start or end.
- Window counts and bounds are deterministic.

## Secondary Hardening Findings

These are not currently ranked as primary CNV correctness blockers, but should
be resolved before release.

### HARD-001: Cleanup Matches an Overbroad Filename Prefix

**Status: fixed 2026-07-15.** Cleanup now recognizes only the 24 exact
canonical partition names and native temporary files with the owned
`.tmp.<pid>.<counter>` shape. Regression tests prove similarly prefixed files
are preserved.

Before remediation, `cleanup_partition_outputs_checked()` deleted every regular file beginning with
`<prefix>_chr`, not only exact canonical partition names. An unrelated file such
as `<prefix>_chr_notes` can be removed. See
`sequenza-utils_redesign/sequenza_core/src/core.cpp:858`. Restrict deletion to
the exact normalized output set or files listed in the previous manifest.

### HARD-002: R Termination Entry Points Are Called Across C++ Frames

**Status: fixed 2026-07-15 for the explicit R error boundary.** Validation and
native failures now propagate as C++ exceptions. They are converted to
`Rf_error()` only after all non-trivial C++ objects in the protected operation
have left scope. An R regression test exercises this path.

Before remediation, the native binding called `Rf_error()` from helper functions and catch blocks in
`sequenza_redesign/src/core_bindings.cpp:12`. `R CMD check` warns about compiled
code calling terminating R entry points. A long jump can skip C++ destructors.
Convert validation failures to C++ exceptions or error values, leave C++ object
scopes normally, and call the R error boundary only from a safe outer layer or
use the appropriate R unwind-protection mechanism.

### HARD-003: Cytoband Preparation Is Not Uniformly Enforced

**Status: fixed 2026-07-15.** Both package-producing wrappers call the same
atomic preparation helper. It verifies the committed UCSC source checksum,
regenerates the minimized artifact, requires a byte-identical SHA-256 match to
the committed generated source, and only then stages it with provenance
metadata.

Before remediation, the dedicated build wrapper verified and regenerated
minimized cytobands, but the CRAN composition path copied the generated package artifact directly in
`compose_sequenza_redesign_cran_bundle.sh:201`. The current committed artifact
and checksum matched during earlier work, but every package-producing path
should perform the same source checksum validation and deterministic generation
step. The full committed cytoband source must remain the provenance root.

## Root Causes Across Findings

The findings are not independent accidents. They reveal recurring engineering
patterns:

1. **The original is treated as an oracle.** Differential tests preserve
   behavior without first deciding whether that behavior is correct.
2. **Implicit conventions cross layer boundaries.** Chromosome naming, sex,
   reference identity, interval bounds, and partition scope are not represented
   by one explicit contract.
3. **Nonfinite numeric states are allowed to flow.** Model code checks missing
   values but does not enforce finite positive uncertainty and weight domains.
4. **Artifact existence substitutes for provenance.** Nonempty files are used as
   evidence of completion without atomic commits or manifests.
5. **Advertised optional paths are not exercised.** Fast segmentation,
   intersection mode, sparse data, and full mpileup grammar lack end-to-end
   coverage.
6. **The strict gate is not self-verifying.** It does not prove that its tests
   were installed or executed.

## Correctness Policy for Original-vs-Rewrite Differences

Every observed difference must be classified as one of:

1. **Regression:** original behavior is correct and the rewrite differs.
2. **Intentional bug fix:** original behavior is demonstrably wrong and the
   rewrite implements independently specified behavior.
3. **Undefined legacy behavior:** the original has no stable or documented
   contract; the new contract must be specified and tested.
4. **Numerical drift:** the mathematical operation is equivalent but platform or
   ordering changes produce bounded floating-point differences.

The classification must be recorded in the test or change documentation. Do
not silently widen tolerances to make a difference pass. In particular:

- CNV-001, PRE-001, CNV-003, CNV-004, and CNV-006 should create expected
  differences from the current original.
- Those differences must be reviewed against hand-calculated or synthetic truth,
  not suppressed to restore byte equality.
- Equality should remain for unaffected fields and fixtures.
- A legacy-compatibility mode may be retained only when explicitly named and
  isolated. It must not be the production default for known incorrect behavior.

## Remediation Plan

### Phase 0: Make the Test Gate Trustworthy

Goal: ensure every later change is evaluated by tests that actually run.

1. Add the build/test-only `testthat` dependency to the strict environment.
2. Make internal strict checks fail if `testthat` is unavailable.
3. Report the number of tests executed.
4. Fix the two currently contradictory package tests.
5. Add small failing tests for each finding before changing implementation.
6. Add a machine-readable finding ID to each regression-test name or comment.

Exit criteria:

- a deliberately failing test fails CI;
- removing `testthat` fails the strict internal gate;
- zero tests executed is a hard failure;
- all current tests pass for reasons visible in logs.

### Phase 1: Fix Direct CNV Mathematics

Goal: eliminate known wrong segment summaries and arbitrary model choices.

Recommended implementation order:

1. CNV-003 paired validity masks for weighted summaries.
2. CNV-004 explicit interval assignment.
3. CNV-006 sparse-window semantics.
4. CNV-001 finite uncertainty and posterior handling.

This order rebuilds trustworthy segment statistics before changing the final
Bayesian call policy.

Exit criteria:

- every segment statistic records the count actually used;
- boundary observations are conserved;
- no malformed windows exist;
- no selected model has a nonfinite score;
- synthetic diploid, deletion, gain, LOH, and no-call fixtures behave as
  specified.

### Phase 2: Fix Biological and Reference Semantics

Goal: bind each run to one explicit genome and sex model.

Recommended implementation order:

1. Introduce centralized chromosome normalization. **Completed by CNV-002.**
2. Fix CNV-002 and require/record sex. **Completed.**
3. Add normal/tumor reference-base equality checks. **Completed by PRE-002.**
4. Add pileup/FASTA and GRCh38 profile validation. **Completed.**
5. Record assembly, reference, and sex in results and manifests. **Completed.**

Exit criteria:

- sex-chromosome tests pass for male and female fixtures;
- reference mismatches fail before final output;
- supported GRCh38 patch profiles are explicit and tested;
- all layers use one chromosome naming convention.

### Phase 3: Fix Preprocessing Semantics

Goal: make seqz generation independently correct rather than only legacy-equal.

1. Correct PRE-001 boundary buffering order in C++. **Completed.**
2. Correct the reference implementation or create a small independent oracle.
   **Completed.**
3. Implement PRE-003 full mpileup token handling. **Completed.**
4. Expand deterministic and property-based parser tests.
5. Confirm serial and parallel output equality.

Exit criteria:

- hand-calculated binning fixtures pass;
- all supported mpileup token classes are covered;
- malformed input fails deterministically;
- corrected preprocessing differences are documented.

### Phase 4: Make Artifacts Transactional and Reproducible

Goal: prevent stale or partial data from masquerading as current output.

1. Add atomic temporary output and rename per partition. **Completed.**
2. Add partition completion manifests. **Completed.**
3. Add equivalent provenance manifests for pileups and final result trees.
   **Completed.**
4. Replace timestamp/source-path installation reuse with a complete source hash.
   **Completed.**
5. Restrict cleanup to manifest-owned artifacts. **Completed.**
6. Add interruption, disk-full, stale-input, and changed-option tests.

Exit criteria:

- no interrupted run leaves reusable final output;
- every reuse decision explains which manifest matched;
- any mismatch fails hard and provides a manual cleanup command;
- C++-only changes rebuild the installed package.

### Phase 5: Resolve Supported Interface Scope

Goal: remove modes that are advertised but not executable end to end.

1. Keep the completed subset-aware partition contract for IO-001 covered by
   focused package and end-to-end equality tests.
2. Fix or remove `breaks.method="fast"` for CNV-005.
3. Document accepted chromosome names, contigs, assemblies, sex models, and
   sparse-input limits.
4. Reject unsupported combinations at CLI validation, before expensive work.

Exit criteria:

- every documented mode has an end-to-end test;
- every unsupported mode fails at argument validation;
- package documentation and CLI help describe the same contract.

### Phase 6: Revalidate at Increasing Scale

Run gates from smallest to largest. Stop at the first failure.

1. Static checks and unit tests without external data.
2. Synthetic parser-to-CNV end-to-end fixtures.
3. Package build and strict `R CMD check --as-cran` with tests proven active.
4. Cached WES analysis with manifests validated.
5. Clean WES recomputation.
6. Small chromosome-scoped WGS smoke test.
7. Cached full WGS analysis.
8. Clean full WGS smoke test.

For heavy gates:

- check `df -h .` before starting;
- monitor `ephemeral_build_testdata/` growth;
- use the repository's 64 GB process-tree memory limit;
- avoid all-CPU WGS defaults on shared machines;
- stop on rapid disk growth, low free space, or unexpected process fan-out;
- never modify or wipe `primary_testdata/`;
- never auto-repair a hash-mismatched cached artifact.

## Test Design Plan

### Independent Synthetic Truth Fixtures

Create small fixtures whose expected answer is calculated without calling the
original implementation:

1. Diploid autosome: ratio 1, BAF 0.5, expected total CN 2.
2. Single-copy deletion: expected total CN 1.
3. Balanced gain: expected total CN and allele split specified explicitly.
4. Copy-neutral LOH: expected total CN 2 with minor allele CN 0.
5. Male X/Y and female X/Y fixtures.
6. Zero/missing uncertainty fixtures with a documented no-call/fallback policy.
7. Segment intervals with loci on every boundary.
8. Bin transitions with variants immediately before and after transitions.

These fixtures should be small enough to run in seconds and should test the
native-to-R boundary where practical.

### Invariants

Add assertions that apply to every integration output:

- `CNt`, `A`, and `B` are finite integers when a call is present.
- `CNt == A + B`.
- `A >= B >= 0` where that is the package convention.
- posterior scores are finite for called rows.
- segment starts and ends are finite, ordered, and nonoverlapping per chromosome.
- `N.ratio` and `N.BAF` equal the number of observations used.
- no input observation is silently assigned to multiple segments.
- every mutation maps to at most one segment.
- sex chromosomes use the configured normal CN.
- every output chromosome belongs to the validated run scope.
- every output artifact belongs to the active manifest.

### Differential Tests

Keep original/rewrite comparisons, but make them diagnostic:

- compare preprocessing rows before R modeling;
- compare segment boundaries and aggregate inputs separately from final calls;
- identify differences by finding ID;
- require exact equality for unaffected integer/string fields;
- use explicit, justified tolerances only for floating-point calculations;
- produce a compact difference summary before large full-file diffs;
- reject unclassified differences.

### Fault-Injection Tests

Add tests for operational correctness:

- kill a worker during partition writing;
- fail tabix after output open;
- simulate disk-full or short writes;
- leave a header-only partition;
- change FASTA, pileup, options, and core build under the same output prefix;
- corrupt one byte of a cached partition;
- remove a result file while retaining the segment file;
- run with fewer partitions than promised by the selected mode.

## Expected Compatibility Changes

Fixing inherited bugs will intentionally change some results:

- Correcting PRE-001 changes GC values for boundary variants and may propagate
  into adjusted ratios, segments, mutations, and CN calls.
- Correcting CNV-003 and CNV-004 changes segment counts and summary statistics.
- Correcting CNV-001 changes current `-Inf` rows and potentially their CN states.
- Correcting CNV-002 changes X/Y results.

Therefore, the current byte-for-byte WES baseline must not be blindly promoted
to the new expected output. For each changed row:

1. Attribute the difference to a finding.
2. Verify the corrected intermediate value against an independent expectation.
3. Review the downstream CN change.
4. Regenerate a versioned expected fixture only after review.
5. Preserve the old fixture as legacy evidence rather than deleting history.

## Proposed Change Breakdown

Keep fixes reviewable and avoid combining unrelated scientific changes:

1. `test: make package correctness tests mandatory`
2. `test: add CNV numerical and interval truth fixtures`
3. `fix: pair valid values and weights in segment summaries`
4. `fix: assign loci to explicit segment intervals`
5. `fix: define sparse chromosome window behavior`
6. `fix: handle zero and invalid CN likelihood uncertainty`
7. `fix: normalize chromosomes and propagate sex model`
8. `fix: validate pileup and FASTA reference identity`
9. `fix: assign boundary variants to the correct GC bin`
10. `fix: implement complete mpileup quality consumption`
11. `fix: make partition output atomic and manifest-backed`
12. `fix: hash complete package sources for install reuse`
13. `fix: align partition selection with R reader contract`
14. `fix: normalize fast segmentation chromosome input`
15. `test: rebaseline reviewed WES correctness outputs`

Each implementation change should include its failing regression test in the
same commit unless the preceding test-only commit is intentionally used to make
the failure visible.

## Production Readiness Exit Criteria

The rewrite is ready for a production-release decision only when:

1. No critical or high finding in this document remains open.
2. Every medium finding is fixed or its feature is removed from the supported
   interface.
3. Strict package checks prove that all tests execute.
4. Synthetic truth fixtures and invariants pass.
5. Corrected WES differences are classified and reviewed.
6. A chromosome-scoped WGS test and a full WGS smoke test pass under the memory
   and disk safeguards.
7. Repeated clean runs are deterministic within explicitly documented numeric
   tolerances.
8. Output manifests make input, reference, sex, options, and code provenance
   inspectable.
9. Interrupted and corrupted-cache tests fail safely.
10. User documentation no longer implies that baseline equality alone proves
    CNV correctness.

## Immediate Next Action

The `add_scarhrd` feature is tracked separately in the HRD intake section below;
its segment-only tests do not refresh the older full-pipeline CNV evidence.

PRE-004 and OPS-002 are fixed and their expanded regressions pass. The fresh
strict package check and its review are complete, with one warning and three
notes still recorded; release identity/version and portability decisions remain.
The original BAF bandwidth policy is retained, not awaiting implementation.

WES differences are reviewed as a scoped regression reference; the earlier
pileup-to-results repeatability and bounded upstream BAM comparisons passed.
Refresh the full WES gate on the new fixes before release; current fix evidence
includes only tiny end-to-end runs and read-only WES parser-subset checks.
No legacy fixture was replaced and no large artifacts were archived, per user
direction. Broader synthetic/truth-set validation, WGS, containers, and
maintenance remain separate steps. Do not weaken cache validation or storage
safeguards, or resume paused container work implicitly.

## HRD intake audit (2026-10-06)

Pinned `sztup/scarHRD` revision: `c98f8bc42ed0810393a98677d415114360616725`.
These findings concern the newly added, decoupled segment scorer, not the 12
original CNV/preprocessing findings above.

| Finding | Local handling and evidence |
|---|---|
| HRD-001: generic wrapper leaves A_cn where TAI expects total CN | Fixed by named-field mapping. Triploid regression: correctly populated upstream internals and new scorer yield TAI 2, buggy wrapper yields 0. |
| HRD-002: public wrapper uses first sample's TAI/result assembly | Fixed by per-sample scoring and explicit sample IDs. Mixed affected/balanced cohort gives independent 93/0 sums. |
| HRD-003: invalid intervals and undefined sparse/empty-arm cases | Strict rejection, no silent input repair; zero contributions for empty arms/no eligible TAI segments. Original example's reversed interval/shared endpoint remain unchanged in the oracle fixture and must fail validation. |

Debloating removes seqz refitting, Sequenza/data.table dependencies, large/duplicate
example data and rendering dependencies. Allele-specific generic input and a
Sequenza-table adapter share a base-R core. Unknown contigs, inconsistent/missing
autosomal CN calls and partial genomes without explicit opt-in fail. HRD scoring
is optional in the main pipeline and does not change BAF bandwidth or CNV fitting.

Inherited scientific assumptions are retained and documented, not marked fixed:
equal-state merging across gaps, LST centromere extension, first/last observed
segment telomeric proxies, and chromosome-modal-CN TAI classification. Presence
of all autosomes is not coverage/clinical QC. Independent HRD truth validation
and a full current-code WES run including the new optional stage remain open.
See [contract/provenance](src/hrd/README.md) and
[small integration evidence](verification/hrd-integration-2026-10-06/README.md).
