# Redesign Simplification Suggestions

## 1) Remove Unused Functions
- Remove `iter_fasta_windows` from `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py` (currently unused).

## 2) Remove Dead Branches
- Simplify `open_pileup(...)` in `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py` by dropping the empty-region fallback path.
- Upstream logic already resolves non-empty regions or raises.

## 3) Unify Serial and Parallel Paths
- Merge `write_parallel_binned_seqz(...)` and `write_serial_binned_seqz(...)` into one execution path that only switches executor mode.
- This reduces duplicate control flow and lowers maintenance burden.

## 4) Replace Tuple Task Payloads
- Replace positional tuple task payloads in worker dispatch with a typed `dataclass`.
- Removes brittle unpacking and improves readability and safety.

## 5) Remove CLI Compatibility Shims
- In `sequenza-utils_redesign/sequenza/main.py`, drop backward-compat behavior:
  - no-op stripping of `mpile2seqz_binning` token
  - custom `gc_wiggle` compatibility error path
- Keep a single clean default CLI.

## 6) Align CLI Contract with Actual Behavior
- Parser currently documents chromosome regions like `chr:start-end`, but code rejects coordinate regions.
- Restrict CLI help/validation to whole chromosomes only, and enforce canonical naming in one place.

## 7) Deduplicate Tabix Subprocess Error Handling
- Consolidate common subprocess error wrapping used by:
  - `tabix_index_pileup(...)`
  - `tabix_list_chromosomes(...)`
- Use one helper for consistent, shorter code.

## 8) Simplify `misc.py` Runtime Compatibility Code
- Remove legacy compatibility patterns that are no longer needed:
  - `from __future__ import division`
  - fallback logic in `kill_subproc(...)`
- Replace `indexed_pileup` class with a contextmanager-style generator to reduce boilerplate.

## Recommended First Cleanup Pass
- Start with items: **1, 2, 3, 6**.
- These are high-impact, low-risk simplifications.
