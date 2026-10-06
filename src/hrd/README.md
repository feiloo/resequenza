# Standalone segment-based HRD scoring

Small, offline, base-R derivative of [scarHRD](https://github.com/sztup/scarHRD),
pinned to `c98f8bc42ed0810393a98677d415114360616725` (upstream version 0.1.1).
Computes HRD-LOH, telomeric allelic imbalance (TAI), large-scale transitions
(LST), and their unadjusted sum. This is **not a clinical HRD classifier**.
No positivity cutoff, treatment recommendation, or clinical validation is implied.

The boundary is an allele-specific **segment table**, not seqz, BAM, pileup,
BAF, or an R Sequenza object. There is no dependency on Sequenza, copynumber,
data.table, Python, a compiler, or network access at scoring time. Only Rscript
and the packages shipped with R (`utils`, `tools`) are used by the CLI. The R
library itself is the single sourceable file `hrd.R`; it is not an installed
`scarHRD` R package and does not mask upstream's API.

## Run

From the repository root, on already-computed resequenza or Sequenza results:

```bash
./run_hrd.sh --input out/results/case_segments.txt \
  --format sequenza --sample-id case --assembly hg38 \
  --output out/results/case_hrd.tsv
```

For another caller, map its allele-specific segment columns to the generic
schema below (the caller need not use Sequenza at all):

```bash
./run_hrd.sh --input allele_specific_segments.tsv \
  --format generic --assembly grch37 --output hrd.tsv
```

Omit `--output` for TSV on stdout. The parent directory must already exist;
replacing an existing output requires `--force`. Validation happens before
writing, and a complete same-directory temporary file is atomically published
(a no-overwrite hard link; `--force` uses rename). The output filesystem must
support that operation; racing non-force writers cannot overwrite each other. A failed
replacement leaves the previous output intact; check exit status and its input
hash rather than treating an older file as a successful new result.

Append `--hrd` to a normal `run_sequenza_redesign.sh` invocation to run this same
CLI after final copy-number calling. `--chromosome-selection canonical24` is
recommended. HRD is off by default and changes neither CNV fitting nor caches.
With `--hrd`, the manifest must contain 22 selected, analyzable autosomes before
CNV fitting starts; final segments must also contain all 22. The result is
`results/<sample>_hrd.tsv`, deliberately regenerated (`--force`) from that run's
segments. An HRD failure fails the overall command; CNV outputs remain available.
No partial-score switch is exposed through the production CNV pipeline.

## Input contract

Generic TSV header (named columns, not positional; extra columns are ignored):

```text
SampleID	Chromosome	Start_position	End_position	total_cn	A_cn	B_cn
```

- One or multiple samples; no missing sample IDs, control characters or
  surrounding whitespace. Quoted TSV fields are supported, multiline fields are
  not. A `ploidy` column from scarHRD input may remain but is not used: these
  three unadjusted metrics use segment calls and the TAI chromosome-modal CN.
- Human GRCh38 (`hg38`, `grch38`) or GRCh37 (`hg19`, `hg37`, `grch37`), explicitly
  selected, case-insensitive. No build inference/liftover. GRCh37 support here
  does not broaden the production resequenza pipeline's hg38-only contract.
- Chromosomes `1..22`, `X/Y` or `23/24`, with or without `chr`. Labels are
  normalized; unknown contigs are errors. X/Y are explicitly excluded from all
  three metrics and their excluded row count is reported. Missing X/Y allele
  calls are allowed (e.g. male Sequenza output); missing autosomal calls are not.
- Coordinates are in base pairs, default **1-based closed**. For a BED-like table explicitly
  specify `--coordinates 0-based-half-open`; start is converted to start + 1.
  Coordinates must be finite integers, positive after conversion, and ordered
  within each interval. Duplicate/overlapping intervals within a sample and
  chromosome fail, including a shared endpoint in closed coordinates.
- Autosomal copy numbers must be finite integers in `0..200` with
  `total_cn == A_cn + B_cn`. A/B are treated as unordered and normalized to
  major/minor. No rounding, missing-value imputation, segmentation, CN inference,
  or guessing subclonal/fractional calls. Convert another caller's schema, not
  its scientific estimates, to satisfy this interface.
- Input rows may be shuffled; scoring uses deterministic sample, numeric
  chromosome and start order. Missing autosomes fail by default. Explicit
  `--allow-partial` is for restricted-scope exploration/tests: it warns and labels
  each affected result `partial_autosomes` with its missing chromosomes.

The Sequenza adapter requires `chromosome`, `start.pos`, `end.pos`, `CNt`, `A`,
`B` plus an explicit `--sample-id`. It does not load Sequenza or refit anything.

## Preserved scoring rules and limitations

The human centromere coordinates are the exact small tables shipped upstream.
No cytoband or reference downloads occur at runtime. The core follows upstream's
internal allele-specific algorithms, not every bug in its public file wrapper;
see [provenance and intentional differences](UPSTREAM.md).

- Length is **end - start**, not inclusive base count, to retain scarHRD's
  threshold behavior after coordinate conversion.
- LOH: merge loss states across changes in positive major CN, count spans
  **>15 Mb**, exclude homozygous deletions and chromosomes whose observed
  segments all have zero minor CN.
- TAI: after merging, retain spans **>=1 Mb**. Infer length-weighted modal
  **total** CN per chromosome (excluding CN 0), then apply upstream's even/odd
  modal-CN imbalance rule. Count imbalanced first/last retained segments only
  when confined beyond their respective centromere boundaries. Whole-chromosome
  imbalance is not a telomeric event. Modal ties use first occurrence in the
  deterministic sample-wide chromosome/position order.
- LST: split at centromeres, iteratively remove spans **<3 Mb** and remerge,
  then count adjacent spans each **>=10 Mb** with separation **<3 Mb**. The
  exact 3 Mb gap is excluded, matching the implementation rather than loosely
  worded descriptions of the method.

Important inherited assumptions: equal successive allele states are merged
across gaps; LST extends innermost observed arm segments to centromere edges;
TAI uses the first/last observed segments as telomeric proxies, not measured
distance to the actual telomeres. No chromosome-end coverage/assembly detection
or clinical QC is performed. Thus `all_autosomes` certifies chromosome presence,
**not** adequate genome coverage. Use genome-wide allele-specific segmentation
(WES/WGS), not sparse panel/gene segments; do not invent neutral calls to fill
missing regions. Partial scores are not comparable to a genome-wide HRD sum.
Segmentation, coverage, purity, ploidy and subclonality can affect these scores.

## R API and outputs

```r
hrd <- new.env(parent = baseenv())
sys.source("src/hrd/hrd.R", envir = hrd)
segments <- hrd$hrd_read_segments("segments.tsv", format = "generic")
scores <- hrd$hrd_score(segments, assembly = "grch38")
# Or adapt an in-memory Sequenza result without loading its package:
# segments <- hrd$hrd_from_sequenza(result_table, sample_id = "case")
```

One output row per sample: `HRD_LOH`, `TAI`, `LST`, `HRD_sum`, assembly, scope,
autosome/missing/excluded-row counts, method version and upstream commit.
CLI output adds input format/coordinate convention and input/engine MD5 hashes
(content identities, not security signatures). R API scoring performs no file
writes. Keep these fields with the scores; identical numbers alone do not show
that two runs used the same segmentation or algorithm.

## Tests and current validation

```bash
./run_hrd_tests.sh
```

Offline, small tests require Rscript, Python 3 (standard-library `unittest`) and
`sha256sum`. They cover hand-calculated thresholds, validation, adapters,
multi-sample behavior, upstream parity on 24 seeded genomes across both builds,
upstream-wrapper regression cases, the actual pipeline prefit presence check,
and CLI output/error/concurrent-writer contracts. Checked-in
upstream test sources/data are checksum-pinned; none are used at runtime.

See [integration evidence](../../verification/hrd-integration-2026-10-06/README.md).
Current evidence includes scoring the existing 380-row WES segment table and
agreement with upstream internals, **not** a fresh WES CNV run or biological
HRD truth-set validation. WGS, containers and diagnostic cutoffs remain separate.
