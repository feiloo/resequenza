# Rewrite Correctness and Reproducibility Fixes

## Status

- Implementation date: 2026-07-15
- Status reconciled with current source: 2026-10-06
- Scope: `sequenza_core`, `sequenza_redesign`, package composition, and the
  original-versus-redesign equality harness
- Related defect register: `bug_audit.md`

This document records the implementation changes made to prevent parser
incorrectness, partial-output reuse, stale native installations, false equality
cache hits, skipped R tests, unsafe cleanup, unsafe R/C++ error propagation, and
non-reproducible cytoband packaging.

The original fixes are implemented. The October follow-up exposed two
additional findings, now also fixed: malformed base-quality acceptance
(PRE-004) and parent-only upstream cancellation leaving workers alive (OPS-002). See
[bug_audit.md](bug_audit.md#follow-up-findings-2026-10-06); the historical
implementation descriptions below do not imply all failure modes are covered.

## Follow-up Parser and Cancellation Fixes

PRE-004 adds one shared mpileup grammar/quality validator to native row parsing,
direct native seqz calls, and the Python count binding. It runs before coverage
filtering; preflight also validates unmatched tails. Read/indel markers do not
consume qualities, while skips, deletion placeholders, and ambiguous bases do.
Malformed lengths, markers, payloads, and short/extra qualities fail explicitly.

OPS-002 gives asynchronous upstream jobs separate process groups using Bash
job control. Cleanup uses the live job table, sends TERM then bounded KILL,
waits for children, and only then removes temporary files. Worker failure
stops siblings; parent-only INT/TERM also interrupt merge/index waits. It does
not signal the caller's process group or add a runtime dependency.

See [fix evidence](verification/pre004-ops002-2026-10-06/README.md): 21 failure
tests passed in five runs, 2 CTests and 37 Python tests passed, all 356 R
expectations passed, and 177,004 pinned WES-subset rows matched independent
counts. The full strict check retains its 1 warning / 3 notes. No full WES,
WGS, or container rerun is claimed for these fixes.

## Mpileup Reference-Skip Parsing

### Previous behavior

Valid mpileup reference-skip tokens `<` and `>` were ignored as nucleotide
calls, but the C++ parser did not consume their associated quality character.
The following nucleotide was consequently evaluated using the wrong quality.

For example, with bases `<A`, qualities `I!`, and a quality threshold of 53,
the parser could incorrectly count `A` using the skip token's high quality.

### Current behavior

`sequenza-utils_redesign/sequenza_core/src/parsers.cpp` now treats `<` and `>`
as quality-bearing, non-nucleotide observations:

- consume one pileup character;
- consume one quality character when available;
- count no A/C/G/T nucleotide;
- reset the parser's previous-base rollback state.

Focused tests cover both skip tokens followed by a low-quality nucleotide.

## Transactional Partition Output

### Previous behavior

A worker opened the final partition name and wrote its header immediately. An
interrupted, failed, out-of-memory, or disk-full worker could therefore leave a
nonempty, final-looking partition that a later run treated as complete.

### Current behavior

`sequenza-utils_redesign/sequenza_core/src/core.cpp` now writes each partition
to a unique same-directory path with this owned form:

```text
<final-partition>.tmp.<pid>.<counter>
```

The worker then:

1. writes the complete partition;
2. closes the output stream;
3. closes and validates both tabix readers;
4. atomically renames the temporary file to the final name.

A C++ guard removes the temporary file on normal error unwinding. The final
path is never exposed before successful completion.

## Exact Output Cleanup

### Previous behavior

Native cleanup matched every file beginning with `<prefix>_chr`. This could
delete unrelated files such as `<prefix>_chr_notes`.

### Current behavior

Cleanup recognizes only:

- the exact canonical partition names `<prefix>_chr1` through
  `<prefix>_chr22`, `<prefix>_chrX`, and `<prefix>_chrY`;
- native-owned temporary names matching
  `<exact-partition>.tmp.<pid>.<counter>`.

Similarly prefixed logs, notes, and files belonging to another prefix are
preserved. The equality harness also removes canonical partition names
explicitly instead of using the broad `_chr*` glob.

## Seqz Partition Cache

`run_sequenza_redesign.sh` no longer treats 24 nonempty files as a valid cache.
A reusable partition cache now requires all of the following:

- a valid versioned `<prefix>.partitions.tsv` scope manifest;
- exactly the partition files selected by that manifest, with no stale
  unselected canonical files;
- the exact expected seqz header and recorded byte size in every selected
  partition;
- a completion key committed after partition generation;
- a SHA-256 manifest covering the scope manifest and every selected partition;
- successful content verification of every manifest entry;
- a key matching the current inputs, configuration, code, and tool identity.

The cache key records:

- normal and tumor pileup identity;
- normal and tumor index identity;
- reference FASTA identity;
- tabix executable identity;
- installed package/native source hash;
- runner script hash;
- assembly;
- chromosome-selection mode;
- non-chromosome filtering mode;
- bin width and allele/depth thresholds.

The SHA-256 manifest is written before the key. The key is the final completion
marker, so an interrupted metadata commit cannot produce a reusable cache.

The native result reports the resolved canonical set, canonical chromosomes
present in each pileup, ignored contigs, and per-partition row/byte counts. The
R wrapper atomically publishes those values as the scope manifest only after
all native workers succeed. `intersection` can therefore produce a legitimate
subset end to end. `canonical24` strictly requires `chr1` through `chr22` in
both inputs and adds `chrX`/`chrY` from their intersection, so it supports both
sexes without relaxing autosomal scope. Selected header-only partitions are
recorded but excluded from GC statistics and extraction.

Existing legacy, partial, stale, malformed, or corrupted cache artifacts are
not overwritten automatically. The run fails and prints an explicit cleanup
command. Hash mismatches report:

- artifact path;
- expected SHA-256;
- actual SHA-256.

This follows the repository policy that a hash mismatch is evidence to
investigate, not permission to silently regenerate data.

## Native Build and Package Installation Cache

Timestamp checks that only watched R files were replaced with deterministic
content hashes.

### Source-tree hash

`scripts/hash_source_tree.sh` hashes sorted relative paths and file content. It
includes R sources, C++ sources, headers, package metadata, Makevars, tests, and
packaged data while excluding generated native objects and shared libraries.

### CMake build hash

`scripts/sequenza_core_build_hash.sh` combines:

- the complete `sequenza_core` source-tree hash;
- `CMakeLists.txt`;
- `CMakePresets.json`.

`scripts/build_sequenza_core.sh` records this hash beside the static archive.
When the hash changes or the archive/marker is absent, it runs a clean native
rebuild. With a matching hash, it permits the normal incremental CMake build.
The marker is committed only after the expected static archive exists.

### R package installation hash

For an external core build, the installation key combines the R package source
hash and native core build hash. For a CRAN-style package with bundled core
sources, the package source hash already includes the native implementation.

The installed package is reused only when its source path and exact content
hash match. A C++-only edit therefore triggers a rebuild and reinstall instead
of leaving an older `sequenza.so` active.

The equality harness also hashes the package source, native source, composition
script, and cytoband packaging helper before reusing a staged CRAN bundle.

## Equality-Result Cache

### Previous behavior

The equality harness reused a result tree when only the segments file was
nonempty. Mutations, alternative solutions, confidence intervals, code, inputs,
and R dependencies could belong to another or incomplete run.

### Current behavior

Baseline and redesign caches independently require these four nonempty files:

```text
<sample>_segments.txt
<sample>_mutations.txt
<sample>_alternative_solutions.txt
<sample>_confints_CP.txt
```

Each result cache has:

- a completion key describing inputs, source code, configuration, and R
  environment;
- a SHA-256 manifest for all four compared outputs.

The cache also requires and hashes the runner manifest, including the explicit
sample sex model. Sex is part of the completion key, so a female result cannot
be reused for a male run or vice versa.

The key includes BAMs, BAM indices, FASTA, FAI, source hashes, runner hash,
assembly, bin width, sample ID, and a fingerprint of installed R package
versions. The redesign key additionally identifies both pileups and their
indices. The baseline key includes the local `copynumber` source hash.

As with partition caches, the completion key is committed last. Legacy,
partial, stale, or corrupted equality output fails hard. The manual cleanup
command is:

```bash
bash test_redesign_equal.sh --sex female --wipe-cache
```

## SHA-256 Manifest Validation

`scripts/verify_sha256_manifest.sh` is shared by partition and equality cache
validation. It rejects:

- missing manifests;
- malformed records;
- unexpected or duplicate paths;
- missing expected records;
- missing artifacts;
- content hash mismatches;
- unsafe relative paths.

It reports expected and actual hashes for each mismatching artifact and does
not repair or replace it.

## R Test Execution

### Previous behavior

The package test entry point printed a message and succeeded when `testthat`
was absent. The nominally strict composition path also set
`_R_CHECK_FORCE_SUGGESTS_=false`, allowing every package test to be skipped.

### Current behavior

- `sequenza_redesign/tests/testthat.R` stops if `testthat` is unavailable.
- It stops if `test_check()` reports zero executed test blocks.
- It reports the number of executed test blocks on success.
- The composition script installs `testthat` into the configured check library
  as a build/test-only dependency. That library is isolated only if the caller
  supplies an isolated path; the October follow-up used a system library first.
- Strict checks run with `_R_CHECK_FORCE_SUGGESTS_=true`.
- `testthat` remains a `Suggests` dependency, not a runtime dependency.

This initially made the package gate honestly red. The exposed reader and
cytoband failures have since been fixed. The fresh 2026-10-06 local package
suite executed 51 blocks and 356 expectations with no failures, errors,
warnings, or skips. This was a direct installed-package test run, not a new
strict `R CMD check --as-cran` result.

The subsequent [full strict check](verification/release-wes-2026-10-06/README.md)
executed the same 51 blocks / 356 expectations without skips, and both manuals
passed. It completed with 0 errors, 1 warning, and 3 notes. An initial incomplete
environment lacked TeX and hid `crayon`, causing a manual error and four skipped
expectations; that failed attempt is retained, not reported as a pass.

## Safe R/C++ Error Boundary

### Previous behavior

Argument conversion helpers and native failure handling called `Rf_error()`
while C++ strings, vectors, configuration objects, and loggers were alive.
Because `Rf_error()` performs an R non-local jump, it could skip C++
destructors.

### Current behavior

`sequenza_redesign/src/core_bindings.cpp` now:

1. reports validation problems with C++ exceptions;
2. converts native error values to C++ exceptions;
3. catches exceptions at the outer `.Call` boundary;
4. copies the message into fixed storage;
5. leaves all non-trivial C++ scopes;
6. calls `Rf_error()` only from the outer boundary.

An R regression test passes an invalid `NA` path and verifies the expected
error crosses this boundary safely.

## Reproducible Cytoband Packaging

Both package-producing workflows now call the same helper:

```text
scripts/prepare_packaged_cytobands.sh
```

The helper:

1. verifies the committed UCSC `hg38` `cytoBand.txt.gz` against its committed
   SHA-256 file;
2. regenerates the minimized R source with
   `sequenza_redesign/data-raw/prepare-cytobands.R`;
3. compares the generated artifact with the committed
   `R/hg38-cytobands-minimal.R` by SHA-256;
4. fails with generated and committed hashes if they differ;
5. writes through a temporary file and commits the output only after all
   validation passes.

Both `build_sequenza_redesign.sh` and
`compose_sequenza_redesign_cran_bundle.sh` use this path. The staged package
also contains the source checksum and provenance README under
`inst/cytobands/metadata/`.

The verified minimized artifact contains 862 rows and is byte-reproducible from
the committed source artifact.

## Clean-Clone Container Testing

`container_envs/run_test_redesign_equal_fedora_42.sh` now overlays the new
helpers, native sources, bindings, and regression tests when it creates a clean
clone from a dirty host working tree. This prevents a container run from
silently exercising the previously committed C++ implementation while showing
the current top-level scripts.

## Verification Performed

The following focused verification completed successfully:

- shell syntax checks for all changed shell scripts;
- Python syntax checks for the changed native tests;
- `git diff --check`;
- fresh compilation of the Python `c_pileup` and `c_seqz` extensions;
- three focused native tests for reference skips, exact cleanup, and failed
  partition commit behavior;
- fresh CRAN-style package composition, native compilation, installation, and
  load test;
- direct R/C++ invalid-argument error test;
- deterministic source-hash test showing a C++-only edit changes the hash;
- simulated CMake cache test showing clean rebuilds on initial build and source
  change, but incremental reuse for an unchanged source hash;
- valid and corrupted SHA-256 manifest tests;
- valid cytoband reproduction and deliberate mismatch rejection;
- missing-`testthat` negative test.

No full WES or WGS recomputation was run as part of these fixes. The repository
test policy requires the smaller package/unit gates to pass before progressing
to expensive integration gates.

## Remaining Work

All primary audit fixes and the formerly outstanding pileup-cache provenance
work are implemented. `compute_pileup.sh` now has atomic output/index commit,
an input/tool/options-bound key, and a SHA-256 manifest; corrupt or stale
artifacts are rejected without automatic replacement.

The parallel FASTA-read deadlock was separately fixed in `196bd9e` using
thread-isolated HTSlib handles. The local baseline passed the regression and
a real bgzip/tabix serial-versus-eight-worker smoke. Tabix still uses native
subprocess code; the change did not remove all external processes.

The [2026-10-06 WES correctness run](verification/wes-correctness-2026-10-06/README.md)
subsequently passed scoped checks from hash-verified historical pileups, with
fresh preprocessing and results. It did not recompute pileups from BAMs.
The independent checks covered all segment scores and the full fitting grid;
5,105 extraction bandwidth warnings were captured. The original estimator is
explicitly retained, with no warning suppression, as a
[documented statistical limitation](bug_audit.md#baf-bandwidth-policy-original-behavior-retained).

The follow-up completed the full strict check and review, exact WES repeatability,
independent result recheck, and 192 original-BAM window comparisons. It retained
only small evidence, not large artifacts. That failure suite initially passed
9/11; PRE-004 and OPS-002 have since been fixed with the evidence above.
Strict package findings still include a CRAN
incoming warning and notes for clock verification, compiler flags, and `stderr`;
the historical `_exit` finding was not present in this fresh result.
Broader synthetic/truth-set validation and WGS/platform gates remain separate
steps. Container work is paused.
See [production_readyness.md](production_readyness.md) for the current priority
order. Legacy byte equality is not the acceptance oracle for intentional fixes.
