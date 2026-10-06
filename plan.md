# Sequenza Modernization Plan

## Current status (2026-10-06)

This is the original roadmap, not a list of wholly unimplemented features.
The shared C++ backend, direct R binding, pileup-first production workflow,
vendored segmentation, composed source package, reference/sex validation, and
manifest-backed caches are implemented. All original primary audit findings
are fixed; follow-up findings PRE-004 and OPS-002 are now fixed too, with
21/21 failure tests passing in five runs.
The fresh local baseline, scoped cached-input WES correctness, and exact WES
repeatability checks passed. The original BAF bandwidth policy is retained as a
[documented limitation](bug_audit.md#baf-bandwidth-policy-original-behavior-retained),
with no estimator or warning-suppression change planned. The fresh full strict
package check completed with 0 errors, 1 warning, 3 notes, and 356 expectations
without skips. WES evidence review and bounded upstream validation are complete;
no large artifacts were archived. Current fixes pass local regressions and a
read-only check of 177,004 WES parser rows. Release decisions and a full
post-fix WES refresh remain. See `production_readyness.md` for priorities and
[latest fix evidence](verification/pre004-ops002-2026-10-06/README.md).

Some original cleanup aspirations remain partial: Python unit fixtures still
use tiny bwa/samtools-generated BAMs, and the Python reference worker retains
tuple payloads. Do not confuse these with BAM support in the production
pileup-first API. Container/distro work is paused; no WGS is currently requested.

## Objective

Current feature work on `add_scarhrd`: the [standalone HRD component](src/hrd/README.md)
now ships as the pure-R `scarHRDcore` package and standalone `hrd-score` CLI,
with source-tarball and prefix-install helpers. Generic and Sequenza adapters
share the unchanged core; the production `--hrd` flag is optional and uses the
installed package. Clean R package checks (including PDF manual), installed
upstream/CLI/installer regressions outside the checkout, and unchanged cached-WES
scores are recorded in [package evidence](verification/hrd-package-2026-10-06/README.md).
Earlier [HRD integration evidence](verification/hrd-integration-2026-10-06/README.md)
remains revision-scoped. Independent
HRD truth validation and a fresh full pipeline run with the optional stage remain;
no container/WGS gate or clinical readiness is inferred from these checks.

Get Sequenza running reliably on a demo/test case, then progressively simplify and harden the stack, improve packaging, optimize performance, and finally evaluate a partial/full port to Python or C++.

## Foundational Input Decision
- Production redesign will use **pileup files only** as input to `sequenza-utils`.
- BAM input support is out of scope for the redesigned execution path.
- Pileup generation is treated as an explicit upstream prerequisite step.
- This decision is fixed unless a later formal design review reopens it.

## Pileup-Only Scope Cuts (sequenza-utils_redesign)
- Remove BAM-only CLI surfaces in `mpile2seqz`: `--fasta`, `--samtools`, and the mode switch behavior around `--pileup`.
- Delete BAM execution branches in `sequenza/programs/mpile2seqz.py` and keep one direct pileup path.
- Remove `sequenza/samtools.py` BAM mpileup subprocess path (`bam_mpileup` and related process cleanup code).
- Simplify pileup opening logic to file/indexed pileup readers only; drop BAM conversion plumbing.
- Remove BAM/FASTQ synthesis test helpers that exist only to exercise BAM->mpileup conversion.
- Keep and harden pileup-region code paths (`tabix`-indexed access), GC wiggle merge, and seqz binning.

## Dependency Impact from Pileup-Only Design
- Redesign runtime no longer requires BAM-to-pileup orchestration via `sequenza-utils`; pileup is now an external prerequisite artifact.
- Redesign tests can avoid `bwa`/BAM-construction scaffolding and focus on deterministic pileup fixtures.
- Keep `tabix`/`bgzip` requirements for indexed pileup and seqz handling.

## Phase 1: Baseline Demo Success
- Define one canonical demo dataset and fixed expected outputs.
- Make a single command that runs end-to-end and produces CNV segments.
- Record environment, exact tool versions, and runtime/memory baseline.
- Exit criterion: reproducible successful run on a clean machine/container.

## Phase 2: Simplify Pipeline
- Remove duplicate steps, dead scripts, and ad-hoc flags.
- Standardize naming, paths, and configuration parameters.
- Keep one default path for common users and one advanced path for power users.
- Exit criterion: fewer steps, fewer manual decisions, same biological output.

## Phase 3: Dependency Consolidation
- Audit all runtime/build dependencies (R, Python, system tools).
- Minimize optional dependencies and pin required versions.
- Replace fragile/archived dependencies where practical.
- Exit criterion: dependency list is minimal, explicit, and installable in one flow.

## Phase 4: Packaging and Distribution
- Provide a clean install story (script + container + docs).
- Add reproducible environment definitions (Dockerfile/lockfile).
- Make CLI UX consistent (help text, defaults, error messages).
- Exit criterion: new user can install and run demo without manual debugging.

## Phase 5: Robustness and Reliability
- Add validation at each stage (input checks, reference checks, output sanity checks).
- Add retries/fail-fast behavior and clearer diagnostics.
- Add smoke tests and integration tests for the demo case.
- Exit criterion: predictable failure modes with actionable errors.

## Phase 6: Performance Optimization
- Profile bottlenecks (I/O, alignment, seqz generation, R fit stage).
- Parallelize safely, improve streaming/compression usage, reduce redundant work.
- Track speed and memory regressions in CI.
- Exit criterion: measurable runtime and memory improvements vs baseline.

## Phase 7: Porting Strategy (Python, then C++)
- First isolate algorithmic cores behind stable interfaces.
- Evaluate incremental Python reimplementation for orchestration and testing.
- Evaluate C++ for compute-heavy kernels and long-term maintainability.
- Start with hybrid model before full rewrite.
- Exit criterion: decision document with ROI, risk, timeline, and migration path.

## Guiding Rules
- Preserve scientific equivalence while refactoring.
- Change one axis at a time (correctness, then maintainability, then speed).
- Every phase must end with a reproducible artifact and acceptance checklist.
