# scarHRD provenance and scope cuts

Source: <https://github.com/sztup/scarHRD>

Pinned revision: `c98f8bc42ed0810393a98677d415114360616725`, fetched 2026-10-06.
Upstream DESCRIPTION version: 0.1.1. Authors: Zsofia Sztupinszki and Nicolai
Birkbak. The full upstream MIT notice is retained in [UPSTREAM-LICENSE](UPSTREAM-LICENSE).
`R/hrd.R` is a locally modified derivative, not an upstream release or drop-in
replacement for `library(scarHRD)`.

Algorithm sources: `R/preprocess.hrd.R`, `R/calc.hrd.R`, `R/calc.ai_new.R`,
`R/calc.lst.R`, `R/shrink.seg.ai.R`, `R/shrink.seg.ai.wrapper.R`. Human
autosomal centromeres were transcribed without numerical changes from
`R/sysdata.rda`; tests compare every value to that original binary dataset.
The scorer deliberately preserves the documented thresholds and gap/arm
assumptions. No new biological model or positivity classifier is introduced.

## Removed from the runtime component

- seqz reading, Sequenza extraction/segmentation/fitting, ploidy search and
  calling private Sequenza functions. Existing final CN calls are authoritative.
- The `sequenza` and `data.table` imports (and their transitive dependencies).
- Ploidy-adjusted score scratch calculations that upstream did not return,
  unused arguments, intermediate AI/LOH summaries not part of these four scores,
  placeholder probes/purity columns, implicit writes from the scoring function.
- Mouse data, duplicated 12.7 MB seqz examples, rendered HTML, illustrations,
  vignette-building dependencies, and obsolete installation instructions.

Runtime is the pure-R package `scarHRDcore` with a small CLI and no third-party
R dependencies. The tiny reference tables are embedded. Tests retain only a
small, separately pinned upstream oracle, reference object, license and 10.9 KB
generic example; no large source clone or seqz fixture is vendored. Package
version 0.1.0 preserves the pre-packaging scoring source byte for byte
(MD5 `365f400c17490f2b365f28478e55b53b`). Version 0.2.0 adds the named-column
ASCAT adapter and reader dispatch in that same file, changing its MD5 to
`e8ca2468bce1f1ea6ea83b64f1c884b3`; the scoring functions, validation rules,
reference tables and method identifier are unchanged. Its maintainer is the repository's
flowpoint identity, not the upstream authors. No upstream maintainer is
represented as responsible for these local changes. This file and the complete
upstream license are included in installed packages.

## Intentional differences from upstream

1. **Generic total-CN mapping:** upstream `scar_score(seqz=FALSE)` shifts allele
   columns but leaves input `A_cn` in internal column 6, where TAI expects total
   CN. This scorer maps by name and uses `total_cn`. An explicit triploid
   regression has TAI 2 here and in upstream's correctly populated internal
   function, versus TAI 0 through the buggy wrapper. The published example's
   25/35/33/93 happens not to expose that defect.
2. **Multiple samples:** scores are computed independently by sample. The
   upstream public wrapper indexes `res_ai[1]` and assembles/names a single-sample
   result; it is not a reliable multi-sample oracle.
3. **Strict input validation:** no implicit positional columns, unknown-build
   fallback, silently dropped invalid autosomal calls, overlaps, fractional CN,
   or fabricated totals. The supported CN domain is 0..200, covering upstream's
   even-CN modal rule through 200. Genome-wide scores require all 22 autosomes;
   partial results need explicit opt-in and are labelled.
4. **Deterministic normalization:** normalize chromosome aliases, unordered
   alleles and input row order. Modal-CN ties use canonical numeric chromosome
   order instead of potentially caller-dependent input order.
5. **Sparse/degenerate cases:** empty arms, no >=1 Mb TAI segments and an entirely
   CN-0 chromosome yield defined zero contributions rather than undefined
   indexing/NA results. A sample with no autosomal rows still fails.
6. **Explicit I/O:** no writes in the R scoring API; CLI writes one atomic TSV
   with scope, algorithm and input identities. No clinical interpretation.

## Upstream example defects (retained, never automatically repaired)

Original `examples/test2.txt` is retained unchanged in the test fixture directory.
Row numbers below count data rows, not the header:

- Row 167, chr4: start `190974542` > end `188919678`.
- Rows 198/199, chr7: shared closed endpoint `95971510`.

Production validation rejects both. Only the tests construct an explicitly
documented derivative: omit row 167 and change row 199's start to `95971511`.
That derivative still yields LOH 25, TAI 35, LST 33, sum 93 in both the new core
and correctly populated upstream internals. This is not a claim that the bad
row's biological coordinates have been recovered.

## Source identities

Original download SHA-256s before CRLF-to-LF normalization:

| Original path | SHA-256 |
|---|---|
| R/calc.ai_new.R | c10debbddd9b25e2978849b773996941a931377c9d51d40d912d7432179d7c56 |
| R/calc.hrd.R | 05d27f58bd7ca403eee48bd535afa0f8af25c1c332c148b7d6a6ad1fcd75e7d0 |
| R/calc.lst.R | 79add505c6c84451cf4fe11aa750c7e2e901cea19c7da6529098c50c43e43117 |
| R/preprocess.hrd.R | 67d672a07e8c4e6ab9bf6b49490fc6fb08dedb24032461cee5ee7c4c1412ab3f |
| R/scar_score.R | c24bf4ac2c3379933a01d2fb8880c19dff5708536ee3294cbef2b2168614be1f |
| R/shrink.seg.ai.R | 6eed82a1f0148e1da8056db66bc614c53624db7509d15887fc3df5f4fcea377f |
| R/shrink.seg.ai.wrapper.R | 92499fd6984f3d0c130accf5cd959f0566a49e5592c47b16c1634c1963c0a278 |
| R/sysdata.rda | 0ddf24e864753d547c7816826e5ef381f76c1658a41a97d40c98dff34a5a4a76 |
| examples/test2.txt | 360f8feac08d2c2d7e2211e3e335ce29af39a7f8595d4944fa9d4dd37ed79047 |

The checked-in oracle R files differ only in line endings.
`tests/fixtures/scarhrd-upstream/SHA256SUMS` in the source package pins the
actual vendored bytes. `MD5SUMS` provides the same checks for the base-R tests.
Normal installations omit these test fixtures; install with `--install-tests`
to include them. See the fixture README for the test-only coordinate derivative.
