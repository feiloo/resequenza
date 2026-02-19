# `pileup2acgt`

## Purpose

Parse SAMtools mpileup records into per-position base counts (`A/C/G/T`) and strand summary.

## Usage

```bash
sequenza-utils pileup2acgt -p MPILEUP [-o OUTPUT] [-n N] [-q QLIMIT] \
                           [--no-end] [--no-start] [-f QFORMAT]
```

Required:

- `-p/--mpileup`: mpileup input file (`-` for STDIN)

Optional:

- `-o/--output`: output path (`-` for STDOUT)
- `-n`: minimum read depth per position
- `-q/--qlimit`: minimum base quality (adjusted by encoding)
- `-f/--qformat`: `sanger` or `illumina`
- `--no-end`: remove end-of-read base contribution
- `--no-start`: remove start-of-read base contribution

## Behavior Details

- Reads mpileup text and extracts base-call events.
- Applies quality filtering per base.
- Produces table columns:
  - `chr`, `n_base`, `ref_base`, `read.depth`, `A`, `C`, `G`, `T`, `strand`
- `strand` is encoded as four colon-separated counts corresponding to A/C/G/T forward-strand evidence.

## Example

```bash
sequenza-utils pileup2acgt \
  --mpileup sample.mpileup.gz \
  -o sample.acgt.tsv.gz \
  -n 10 \
  -q 20 \
  -f sanger
```

## Notes

- This command is useful for debugging pileup parsing and quality thresholds.
- It is not required for the standard `gc_wiggle -> bam2seqz -> seqz_binning` path.
