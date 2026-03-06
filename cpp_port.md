# C++ Port Notes (Called from R)

## Recommended Build + Binding Approach

For a C++ port that is called from R (not CLI-first), use an **R package** as the primary build/deployment unit.

- Build system: `R CMD INSTALL` (with `src/Makevars` for C++ flags/libs)
- Binding layer: **Rcpp** (pragmatic default) or `.Call` (lower-level)
- Native backend libs: `htslib` (+ `zlib` transitively)

### Why this setup

- Integrates with existing R workflows and package management.
- Keeps ABI/load semantics aligned with R.
- Easier to expose C++ functions as R functions.
- Lets you keep performance-critical logic in C++ while preserving R UX.

## Minimal Packaging Layout

- `DESCRIPTION`
  - `LinkingTo: Rcpp`
  - `Imports: Rcpp`
  - `SystemRequirements: htslib`
- `NAMESPACE`
  - `useDynLib(<pkgname>, .registration = TRUE)`
  - `importFrom(Rcpp, evalCpp)`
- `src/`
  - C++ implementation files
  - `RcppExports.cpp` (generated if using Rcpp attributes)
- `src/Makevars`
  - `CXX_STD = CXX17`
  - `PKG_CPPFLAGS += $(shell pkg-config --cflags htslib)`
  - `PKG_LIBS += $(shell pkg-config --libs htslib)`

## Binding Strategy

1. Keep core algorithms in plain C++ classes/functions (no R types).
2. Add thin Rcpp wrappers that:
   - convert R inputs -> C++ types
   - call core
   - convert outputs/errors back to R
3. Register routines and test from R unit tests.

## Porting Risk Hotspots in Current `sequenza-utils_redesign`

Most problematic functions to port correctly (behavior parity risk):

- `zip_coordinates(...)` in `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py`
  - Stateful 3-stream merge with chromosome ordering and interval edge semantics.
- `build_gc_windows_for_regions(...)` + `flush_windows(...)`
  - Streaming FASTA/window logic; off-by-one and filtering parity are easy to break.
- `binned_seqz(...)` in `sequenza-utils_redesign/sequenza/seqz.py`
  - Window aggregation + retained line behavior in one state machine.
- `do_seqz(...)` / `acgt2seqz(...)` in `sequenza-utils_redesign/sequenza/seqz.py`
  - Domain thresholds/rounding and genotype branching must match exactly.
- `write_binned_seqz(...)` + worker task path
  - Parallel scheduling and deterministic output handling across chromosomes.

Lower-risk/easier ports:

- CLI parsing (`main.py`)
- simple validators (`validate_canonical_chromosomes`, naming checks)
- small utility wrappers (`xopen`-equivalents, tabix command wrappers if retained)

## Suggested Port Order

1. Port pure calculation kernels (`do_seqz`/`acgt2seqz`) with golden tests.
2. Port `zip_coordinates` and validate against fixture-based equality tests.
3. Port GC window generation and binner.
4. Add parallel worker orchestration.
5. Expose R wrappers and swap pipeline incrementally behind test gates.

## Current Recommended Port Sequence

The current `sequenza-utils_redesign` code is now in a reasonable shape to port.
Use this implementation order:

1. Port the seqz compute kernel from `sequenza-utils_redesign/sequenza/seqz.py`
   - `do_seqz`
   - `acgt2seqz`
   - `acgt_genotype`
   - `parse_homoz`
   - `parse_heteroz`
   - This is the most self-contained pure logic and already consumes a fixed record shape.

2. Port the pileup joiner from `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py`
   - `parse_pileup_record`
   - `split_coordinates`
   - `interval_relation`
   - `zip_coordinates`
   - This is the core streaming alignment stage and the next natural native boundary.

3. Port the binning stage from `sequenza-utils_redesign/sequenza/seqz.py`
   - `WindowState`
   - `parse_seqz_row`
   - `append_row`
   - `format_window`
   - `binned_seqz`
   - This is now a coherent reducer with explicit state and maps well to C++ structs.

4. Port GC window generation from `sequenza-utils_redesign/sequenza/mpile2seqz_binning.py`
   - `build_gc_windows_for_regions`
   - `flush_windows`
   - This can stay in Python until the first native end-to-end path works.

5. Port orchestration last
   - Keep `sequenza-utils_redesign/sequenza/main.py`, multiprocessing setup,
     and the `tabix` subprocess wrapper in Python initially.
   - Replace those only after the native core is stable.

### Suggested Native Types

- `PileupRecord`
- `JoinedLocus`
- `SeqzRow`
- `WindowState`
- `RegionSpec`

### First Milestone

Keep Python responsible for:
- tabix I/O
- worker setup
- CLI parsing

Move native first:
- parse/join
- seqz compute
- binning

That gets most of the runtime-critical path into C++ without taking on process-management and CLI complexity too early.
