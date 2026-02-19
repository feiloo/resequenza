# Performance and Scaling

## Where Time Is Spent

Typical hotspots:

- BAM mpileup generation (`samtools view | samtools mpileup`) in `bam2seqz`
- per-position pileup parsing/counting
- full-genome GC wiggle generation on large references

## Built-In Parallelism

Only `bam2seqz` has built-in multiprocessing:

- flag: `--parallel N`
- requires explicit regions/chromosomes via `-C ...`
- writes separate region output files (suffix derived from output prefix)

Example:

```bash
PYTHONPATH=/root/sequenza1/sequenza-utils python3 -m sequenza.commands bam2seqz \
  -n normal.bam -t tumor.bam -F ref.fa -gc ref.gc50.wig.gz \
  --parallel 20 -C chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 \
  chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY \
  -o sample.parallel.seqz.gz
```

## Practical Speed Tips

- Use indexed BAMs (`.bai`) and keep reference `.fai` available.
- Prefer chromosome-level parallelization for large WES/WGS.
- Keep outputs compressed/indexed to avoid repeated conversion.
- Cache expensive preprocessing artifacts (`*.wig.gz`, raw `*.seqz.gz`, binned `*.small.seqz.gz`) in workflow wrappers.

## Memory Characteristics

`sequenza-utils` is stream-oriented and generally CPU/IO bound. Memory usage is modest relative to downstream R analysis, except when large buffering occurs outside core commands.

## Quality Threshold Tradeoffs

`-q/--qlimit` and `-f/--qformat` affect both:

- number of positions retained
- compute cost of downstream parsing

Higher quality thresholds reduce data volume but may lower sensitivity for low-depth/low-quality loci.
