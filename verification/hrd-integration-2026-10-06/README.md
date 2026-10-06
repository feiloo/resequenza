# HRD integration evidence — 2026-10-06

Local worktree on branch `add_scarhrd`, based on commit `08a9622`; exact new
source identities are recorded in `source-files.sha256`. Upstream scarHRD is
pinned to `c98f8bc42ed0810393a98677d415114360616725`.

## Results

- `./run_hrd_tests.sh`: **17 base-R blocks / 122 assertions and 17 Python
  standard-library CLI tests passed**, no skipped tests or add-on R packages.
- Every embedded GRCh37/38 centromere coordinate matches the pinned upstream
  reference object. Twenty-four seeded synthetic genomes agree with the
  independently retained upstream scoring functions (12 per reference).
- Hand-calculated LOH/LST/TAI boundaries, allele swaps, total-CN mapping,
  multi-sample isolation, modal ties, malformed/overlapping input, sparse/empty
  arms, sex exclusions and explicitly labelled partial scores pass.
- CLI checks include an R environment with only `base` in the default package
  list, cross-directory paths, quoted sample IDs, no-overwrite/forced output,
  preservation on failed replacement, concurrent writers, input/symlink safety,
  and execution of the actual pipeline's new prefit autosome-presence check.
- `bash -n` on the three changed/new shell runners passed; the existing
  `tests/test-cnv002-cli.sh` passed. `codetools::checkUsage` of the HRD library
  reported no issues. No CNV model or native source was changed.
- Existing pinned WES results: **LOH 33, TAI 30, LST 25, sum 88**, matching
  upstream's internal routines supplied the correct total-CN column. 380 input
  segments: 376 autosomal, 4 sex-chromosome segments excluded, 22 autosomes.

Logs: `reports/tests.log`, `reports/existing-cli.log`,
`reports/wes-comparison.log`; CLI output: `reports/wes-hrd.tsv`.
`reports/wes-input.sha256` matches the older WES evidence's `results.sha256`:

```text
8f3d6f2f155c59335a5af676d3edd98048b334d4f0052245df81b146c72126f4
```

That input was read at
`ephemeral_build_testdata/wes-correctness.aPU8SC/run/results/tumor_vs_normal_segments.txt`.
Its independent upstream comparison is reproducible with:

```bash
Rscript --vanilla verification/hrd-integration-2026-10-06/check-wes-hrd.R \
  "$PWD" \
  ephemeral_build_testdata/wes-correctness.aPU8SC/run/results/tumor_vs_normal_segments.txt
```

The script refuses a different input hash and never repairs it. The older WES
source/output evidence is unchanged; this check scores its final segments only.

## Intentional upstream differences

The public upstream wrapper's generic total-CN column mapping and multi-sample
handling are not used as correctness oracles. Tests build its documented internal
layout explicitly. The original published example reproduces 25/35/33/93 upstream
but contains one reversed interval and one shared closed endpoint. New validation
rejects both. Tests separately and explicitly omit the reversed row and move the
shared start by one base; that test-only derivative still scores 25/35/33/93.
Production inputs are never silently repaired. See [full provenance](../../src/hrd/UPSTREAM.md).

## Scope and resource limits

This is **not** a new full WES pipeline run, not WGS, not a real-container test,
not validation against biological HRD truth, and not a clinical classification.
The optional production flag is wired, its actual prefit check is exercised,
and its scoring command runs on real saved WES segments; a fresh complete
pipeline invocation with `--hrd` remains an acceptance step.

Scoring preserves upstream's gap-merging, centromere-extension and telomeric-proxy
assumptions. All-autosome presence does not certify sufficient genome coverage.
No cutoff/positivity decision is supplied. Existing production-readiness tasks
and the unchanged BAF bandwidth policy are unaffected.

No dependencies were installed, no full upstream clone/large seqz fixtures were
downloaded, and no BAM/pileup/FASTA was regenerated or copied. New scratch at
`ephemeral_build_testdata/hrd-integration.otNz27` is about 76 KiB. New runtime R
source plus CLI/shell wrapper is about 19 KB; checked-in oracle files/reference
data are small. Free space remained about 304 GiB. No large artifacts were archived.

During implementation an initial shell test-runner syntax error (missing `done`)
was fixed before the recorded complete passing runs. An optional UCSC chromosome
size lookup failed DNS resolution; no downloaded size data is used or claimed.
Reference centromeres come solely from the pinned, verified upstream object.

`source-files.sha256` pins the implementation/test/docs snapshot relative to the
repository root. `evidence.sha256` pins this directory's small evidence files
relative to this directory. These reports establish their stated scope only.
