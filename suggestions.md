# Redesign Simplification Status and Backlog

Last reviewed: 2026-10-06. These are maintenance items, not open findings in the
primary correctness audit. Several original suggestions were already
implemented or superseded by the native C++ production backend.

## Original suggestions reconciled with current source

| Suggestion | Current state |
|---|---|
| Remove unused production `iter_fasta_windows` | Done; it is absent from the production module. A separate test-fixture helper remains intentionally. |
| Drop empty-region fallback in `open_pileup` | Done; empty region lists fail explicitly. |
| Unify separate serial/parallel writers | Done/superseded; native production dispatch shares one path. The Python reference writer also shares task creation. |
| Replace positional Python worker tuples | Partly superseded: native production uses typed `RegionTask`, but the Python reference worker still uses positional tuples. |
| Remove old command-token and `gc_wiggle` shims | Done; one default preprocessing command remains. The newer deprecated `--samtools` option is a separate compatibility decision. |
| Document whole-chromosome CLI scope | Done; help explicitly rejects coordinate ranges. |
| Deduplicate tabix error handling | Native indexing/listing use shared helpers; Python wrappers delegate to them. Tabix remains an external subprocess dependency. |
| Simplify `misc.py` compatibility plumbing | Done; context-managed `indexed_pileup` replaces the old class, and the legacy `kill_subproc`/future-import patterns are absent there. |

## Remaining maintenance tasks

1. Convert Python reference-worker tuple payloads to named fields if that
   reference path is retained; keep it clearly separate from production.
2. Review removal of the deprecated no-op `--samtools` preprocessing option
   as an explicit compatibility change.
3. Resolve the reviewed full-check findings: inherited CRAN identity/version
   and URL checks; native `stderr`; compiler portability/time notes. Also track
   unused C++ helpers, legacy Python setup metadata, and the R.css copy warning.
   Supply a complete check library: hiding the system R library can hide
   optional test helpers and produce skips even when `testthat` is installed.
4. Keep one accurate status index and distinguish historical verification
   snapshots from current acceptance evidence.
5. Expand focused native/error/resource-failure coverage where needed. The new
   small failure suite now passes 21/21 in five runs; PRE-004 and OPS-002 are
   fixed. Preserve those regressions when refactoring parser/worker code.
6. Reconcile the older pileup-only plan with test fixtures: some tests still
   bootstrap tiny BAM/pileup inputs using bwa/samtools. Deterministic committed
   pileup fixtures could simplify this without changing the production design.

Correctness validation takes priority over cosmetic cleanup. See
[production_readyness.md](production_readyness.md) for the active release
backlog; do not reintroduce legacy defects to make equality tests green.
