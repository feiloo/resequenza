# `bam2seqz`

## Purpose

Convert matched tumor/normal alignment evidence into `seqz` format used by the `sequenza` R package.

## Usage

```bash
sequenza-utils bam2seqz [-p] -n NORMAL -t TUMOR -gc GC [-F FASTA] [-o OUT] \
                        [-n2 NORMAL2] [-C CHR [CHR ...]] [--parallel NPROC] \
                        [-S SAMTOOLS] [-T TABIX] [-q QLIMIT] [-f QFORMAT] \
                        [-N N] [--hom HOM] [--het HET] [--het_f HET_F]
```

Required:

- `-n/--normal`: normal BAM or pileup
- `-t/--tumor`: tumor BAM or pileup
- `-gc`: GC wiggle file

Conditionally required:

- `-F/--fasta`: required for BAM mode (not needed for `--pileup` mode)

## Input Modes

### BAM mode (default)

- Uses `samtools view` + `samtools mpileup` under the hood.
- Requires `samtools` and reference FASTA.

### Pileup mode (`--pileup`)

- Reads precomputed indexed pileups via `tabix`.
- Requires `tabix` and position-sorted/indexed pileup data.

## Core Algorithmic Behavior

1. Parse aligned pileup evidence for normal and tumor.
2. Join streams by genomic position plus GC wiggle windows.
3. Compute per-site depth, ratio, allele fractions, zygosity.
4. Emit seqz rows.
5. If output ends with `.gz`, generate tabix index (`.tbi`).

## Important Flags

- `--parallel NPROC`: parallelize by region list supplied with `-C`.
- `-C/--chromosome`: region restriction (`chr17` or `chr17:7565097-7590856`).
- `-N`: minimum combined tumor+normal depth filter (default `20`).
- `-q` + `-f`: base-quality cutoff and encoding (`sanger` or `illumina`).
- `--hom`, `--het`, `--het_f`: genotype thresholds.
- `-n2/--normal2`: alternate depth-normalization sample.

## Parallel Output Semantics

When `--parallel` is used:

- output is split into one file per requested region/chromosome
- filenames are derived from output prefix + region suffix
- caller is responsible for post-merge if a single seqz is needed

## Examples

Single-output BAM mode:

```bash
sequenza-utils bam2seqz \
  -n normal.bam \
  -t tumor.bam \
  -F ref.fa \
  -gc ref.gc50.wig.gz \
  -o sample.seqz.gz
```

Parallel by chromosome:

```bash
sequenza-utils bam2seqz \
  -n normal.bam -t tumor.bam -F ref.fa -gc ref.gc50.wig.gz \
  --parallel 8 -C chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 \
  -o sample.parallel.seqz.gz
```
