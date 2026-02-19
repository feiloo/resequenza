# Sequenza Modernization Plan

## Objective
Get Sequenza running reliably on a demo/test case, then progressively simplify and harden the stack, improve packaging, optimize performance, and finally evaluate a partial/full port to Python or C++.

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
