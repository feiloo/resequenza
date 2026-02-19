# Input and Output Formats

## Required Inputs by Workflow

- `gc_wiggle`: FASTA (`.fa`, `.fasta`, optionally gzipped)
- `bam2seqz` (BAM mode): tumor BAM + normal BAM + FASTA + GC wiggle
- `bam2seqz` (pileup mode): tumor pileup + normal pileup + GC wiggle
- `snp2seqz`: VCF + GC wiggle
- `pileup2acgt`: mpileup text stream/file

## GC Wiggle Format

Generated as UCSC variable-step wiggle blocks, for example:

```text
variableStep chrom=chr1 span=50
1	42
51	38
```

Each value is an integer GC percentage for the window.

## seqz Column Layout

`seqz` rows use this header:

```text
chromosome	position	base.ref	depth.normal	depth.tumor	depth.ratio	Af	Bf	zygosity.normal	GC.percent	good.reads	AB.normal	AB.tumor	tumor.strand
```

Field notes:

- `depth.ratio`: tumor depth / normal depth
- `Af`, `Bf`: major/minor tumor allele fractions at informative sites
- `zygosity.normal`: `hom` or `het`
- `AB.normal` and `AB.tumor`: allele summaries used by downstream `sequenza`

## Compression and Indexing

When output file names end with `.gz`, commands generally:

- write BGZF-compatible compressed data
- create `.tbi` indexes via `tabix`

This applies to outputs from `bam2seqz`, `seqz_binning`, `seqz_merge`, and `snp2seqz`.

## Coordinate Semantics

Internal stream joins rely on genomic coordinate tuples:

- chromosome
- start position
- end position

Join behavior is position-aware and assumes coordinate-sorted upstream data for correctness and performance.
