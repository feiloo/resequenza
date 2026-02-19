# Sequenza-utils Documentation

This folder documents the behavior of `sequenza-utils` as it exists in this repository.

`sequenza-utils` is a preprocessing toolkit for the `sequenza` R package. It converts FASTA/BAM/pileup/VCF inputs into `seqz` files, and provides utilities to bin and merge `seqz` outputs.

## Scope

This documentation covers:

- command behavior and important flags
- data flow and architecture
- input/output formats
- dependencies and environment requirements
- performance and troubleshooting guidance

## Quick Start

Generate GC wiggle, then build seqz from matched tumor/normal BAMs:

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands gc_wiggle \
  -f reference/Homo_sapiens_assembly38.fasta \
  -w 50 \
  -o out_wes/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz

PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands bam2seqz \
  -n WES_EA_N_1.bwa.dedup.bam \
  -t WES_EA_T_1.bwa.dedup.bam \
  -F reference/Homo_sapiens_assembly38.fasta \
  -gc out_wes/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz \
  -o out_wes/seqz/tumor_vs_normal.seqz.gz
```

## Document Map

- `architecture.md`: internal structure and streaming model
- `dependencies.md`: Python/system/toolchain dependencies
- `formats.md`: wiggle, pileup, VCF, and seqz expectations
- `performance.md`: parallelization and bottlenecks
- `troubleshooting.md`: common failures and fixes
- `commands/*.md`: command-by-command behavior

## Command List

Available CLI subcommands:

- `gc_wiggle`
- `bam2seqz`
- `pileup2acgt`
- `seqz_binning`
- `seqz_merge`
- `snp2seqz`

Entry point options:

- `-h/--help`
- `-v/--verbose`
