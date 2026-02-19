# How Sequenza Works

Sequenza is a two-layer tumor-normal CNV pipeline:

1. `sequenza-utils` for preprocessing
2. `sequenza` (R package) for modeling and CNV calling

It is a statistical allele-specific copy-number method (not a deep-learning model).

## General CNV-Calling Algorithm

1. **Extract per-locus tumor/normal signals**
- Build a `.seqz` table from matched BAMs.
- Include tumor depth, normal depth, allele counts, and context features (for bias correction).

2. **Normalize and optionally bin**
- Correct depth-ratio signal for GC/mappability biases.
- Optionally bin loci to reduce noise and runtime (`seqz_binning`).

3. **Segment the genome**
- Split chromosomes into regions with consistent depth-ratio and B-allele-fraction (BAF) patterns.

4. **Fit global purity and ploidy**
- Search a grid of `(cellularity, ploidy)` values.
- Score each candidate by likelihood of observed depth + BAF under integer copy-number states.

5. **Assign allele-specific copy number per segment**
- Infer major/minor copy numbers, total copy number, and events such as LOH.

6. **Produce outputs**
- Purity/ploidy fit surfaces, segment-level CNV calls, summary tables, and plots.

## Broad Command Flow

```bash
sequenza-utils bam2seqz ... > sample.seqz.gz
sequenza-utils seqz_binning ...
# R steps
sequenza.extract -> sequenza.fit -> sequenza.results
```

## Architecture Summary

- **Preprocessing (`sequenza-utils`)**: data extraction and transformation.
- **Inference (`sequenza` in R)**: segmentation, purity/ploidy fitting, allele-specific CN assignment, reporting.

