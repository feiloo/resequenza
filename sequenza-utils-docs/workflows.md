# Workflows

## Standard BAM Workflow

1. Generate GC wiggle from reference.
2. Generate raw seqz from normal/tumor BAM.
3. Bin seqz for downstream R analysis.

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands gc_wiggle \
  -f reference/Homo_sapiens_assembly38.fasta -w 50 \
  -o out_wes/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz

PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands bam2seqz \
  -n WES_EA_N_1.bwa.dedup.bam \
  -t WES_EA_T_1.bwa.dedup.bam \
  -F reference/Homo_sapiens_assembly38.fasta \
  -gc out_wes/seqz/Homo_sapiens_assembly38.fasta.gc50.wig.gz \
  -o out_wes/seqz/tumor_vs_normal.seqz.gz

PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands seqz_binning \
  -s out_wes/seqz/tumor_vs_normal.seqz.gz -w 50 \
  -o out_wes/seqz/tumor_vs_normal.small.seqz.gz
```

## Parallel BAM Workflow

When using `--parallel`, `bam2seqz` emits region-specific outputs. Typical pattern:

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands bam2seqz \
  -n normal.bam -t tumor.bam -F ref.fa -gc ref.gc50.wig.gz \
  --parallel 20 \
  -C chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
     chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY \
  -o sample.parallel.seqz.gz
```

Then merge per-chromosome outputs into one seqz before binning.

## VCF-Driven Workflow

For variant-caller outputs where BAM reprocessing is not desired:

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands snp2seqz \
  -v sample.vcf.gz -gc ref.gc50.wig.gz -o sample.vcf.seqz.gz
```

Optionally run `seqz_binning` on that output.

## Integration with Sequenza R

`sequenza-utils` ends at `.seqz` / `.small.seqz`. CNV fitting and purity/ploidy inference are done in R (`sequenza.extract`, `sequenza.fit`, `sequenza.results`).
