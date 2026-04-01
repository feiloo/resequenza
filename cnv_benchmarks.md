# CNV Benchmarks

## Recommended Primary Choice

### 1. HCC1395 / HCC1395BL (SEQC2)

This is the best primary whole-genome CNV benchmark for `sequenza_redesign`.

Why it fits this repo well:
- matched tumor / normal design
- whole-genome sequencing, not exome-only
- heavily reused as a public cancer benchmarking sample pair
- known broad copy-number changes in the tumor
- public companion resources exist for purity mixtures, SV truth work, and orthogonal validation
- practical fit for `sequenza`-style purity/ploidy and segmentation workflows

Useful properties:
- breast cancer cell line tumor (`HCC1395`) with matched normal (`HCC1395BL`)
- multiple Illumina WGS libraries are available
- SEQC2 also published mixed-purity WGS libraries, which are useful after the first baseline robustness run

What it is best for:
- first full-WGS robustness test
- primary regression benchmark for the `GRCh38` / `hg38` workflow
- stress-testing purity sensitivity using published tumor/normal mixtures

Why it is better than the alternatives for the first pass:
- cleaner benchmark framing than broad patient cohorts
- stronger public benchmarking context than ad hoc local samples
- more directly useful for somatic CNV validation than an SV-only benchmark

Recommended usage order:
1. one matched Illumina WGS tumor/normal pair
2. a WGS chromosome subset parity run against the old baseline while the baseline still exists
3. a full redesign-only WGS run
4. purity-mixture stress runs

Useful source links:
- SEQC2 WGS dataset description and benchmark context:
  - https://www.nature.com/articles/s41597-021-01077-5
- SEQC2 companion SV benchmark and data availability:
  - https://genomebiology.biomedcentral.com/articles/10.1186/s13059-022-02816-6
- SRA study for the SEQC2 HCC1395/HCC1395BL data:
  - https://www.ncbi.nlm.nih.gov/sra?term=SRP162370
- SEQC2 analysis/data portal:
  - https://sites.google.com/view/seqc2/home/data-analysis

## Strong Secondary Choice

### 2. COLO829 / COLO829BL

This is a good secondary benchmark, but not the best first one for CNV.

Why it is useful:
- classic matched tumor / normal cell-line pair
- widely used in cancer benchmarking
- strong multi-technology and SV benchmarking literature exists
- can be useful for robustness testing across a very rearranged genome

Why it is not the best first CNV benchmark here:
- COLO829 has well-known subclonal complexity
- published work highlights copy-number ambiguity and conflicting interpretations across studies
- that makes it less clean as a first CNV correctness benchmark

Best use for this repo:
- secondary stress test after HCC1395 is stable
- checking behavior on a more structurally messy cancer genome
- validating that redesign behaves sensibly outside the main reference sample pair

Useful source links:
- early somatic reference-standard context:
  - https://pmc.ncbi.nlm.nih.gov/articles/PMC4837349/
- multi-platform COLO829 benchmark context:
  - https://pubmed.ncbi.nlm.nih.gov/36778136/
- evidence of copy-number/subclonal complexity in COLO829:
  - https://pmc.ncbi.nlm.nih.gov/articles/PMC7316972/
  - https://pmc.ncbi.nlm.nih.gov/articles/PMC10984048/

## Realism / Scale Choice

### 3. PCAWG cohorts

PCAWG is valuable, but not as the first benchmark.

Why it is useful:
- large matched tumor/normal WGS cohort collection
- real-world cancer heterogeneity
- useful for testing whether `sequenza_redesign` behaves sensibly across many tumor types and genome states

Why it is not the first benchmark:
- it is a cohort resource, not a clean single benchmark pair
- harder to use as a tight regression oracle
- much better for later large-scale validation than for first-pass tool bring-up

Best use for this repo:
- after HCC1395 and COLO829 look stable
- scalability testing across multiple tumor types
- checking for distributional failures rather than exact one-sample truth matching

Useful source links:
- PCAWG overview:
  - https://www.nature.com/articles/s41586-020-1969-6

## Recommendation For This Repo

Use this order:

1. `HCC1395 / HCC1395BL` as the primary WGS CNV benchmark
2. `COLO829 / COLO829BL` as the secondary stress benchmark
3. `PCAWG` only after the redesign is already stable on benchmark pairs

## Practical Benchmark Strategy

For `sequenza_redesign`, the benchmark stages should be:

1. `HCC1395 / HCC1395BL` chromosome subset
- use this while the old baseline still exists
- compare redesign vs old baseline on a small WGS subset

2. `HCC1395 / HCC1395BL` full WGS redesign run
- this is the main robustness gate

3. `HCC1395 / HCC1395BL` purity-mixture runs
- use SEQC2 mixture data to test sensitivity and stability

4. `COLO829 / COLO829BL` full redesign run
- use as a harsher structural-complexity stress test

5. cohort-scale realism runs later
- PCAWG or similar matched WGS cohorts

## Bottom Line

If only one benchmark family is chosen first, it should be:
- `HCC1395 / HCC1395BL`

That is the best balance of:
- matched tumor/normal design
- public benchmark credibility
- CNV relevance
- WGS availability
- practical usefulness for validating `sequenza_redesign`
