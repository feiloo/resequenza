## OSS WES tumor–normal example (SEQC2 / MAQC-IV HCC1395)

A widely used open benchmark for somatic variant calling is the SEQC2 tumor–normal pair:

* **Tumor:** HCC1395
* **Normal:** HCC1395BL
* **WES + WGS** data are public; raw **FASTQ** are in **NCBI SRA: SRP162370**, and curated benchmark artifacts (truth sets, per-run VCFs, pipelines) are on the **NCBI ftp-trace** site. ([Nature][1])

### Practical “give me files” (public WES tumor+normal, then create `fastq.gz`)

The NCBI ftp-trace site publishes **matched WES tumor/normal BAMs** (aligned, deduped) for multiple replicates/sites; one concrete pair is:

* `WES_EA_T_1.bwa.dedup.bam` (tumor)
* `WES_EA_N_1.bwa.dedup.bam` (normal) ([GitHub][2])

You can download and convert them to paired-end **FASTQ.GZ** like this:

```bash
# Download matched WES tumor/normal (aligned BAMs + indexes)
wget https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_T_1.bwa.dedup.bam
wget https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_T_1.bwa.dedup.bai
wget https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_N_1.bwa.dedup.bam
wget https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_N_1.bwa.dedup.bai

# Convert BAM -> paired FASTQ, then gzip
# (Note: these FASTQs are reconstructed from deduped alignments, not the original raw instrument FASTQs.)
samtools fastq -@ 8 -n \
  -1 WES_EA_T_1_R1.fastq -2 WES_EA_T_1_R2.fastq \
  -0 /dev/null -s /dev/null WES_EA_T_1.bwa.dedup.bam
gzip -f WES_EA_T_1_R1.fastq WES_EA_T_1_R2.fastq

samtools fastq -@ 8 -n \
  -1 WES_EA_N_1_R1.fastq -2 WES_EA_N_1_R2.fastq \
  -0 /dev/null -s /dev/null WES_EA_N_1.bwa.dedup.bam
gzip -f WES_EA_N_1_R1.fastq WES_EA_N_1_R2.fastq
```

### If you need the **original raw WES FASTQ** (recommended)

Use **SRA SRP162370** and download runs with SRA Toolkit (you’ll pick the WES tumor run and matching normal run, then `fasterq-dump --split-files --gzip`). NCBI’s SRA download guide documents this workflow. ([NCBI][3])

---

## What the SEQC2 benchmark provides/outputs (VCF, CNV, …)

### Primary data

* **FASTQ** (raw reads) on **SRA SRP162370** ([Nature][1])
* **Aligned BAM/BAI** for WES/WGS replicates on ftp-trace (e.g., `WES_*/*.bam`, `*.bai`) ([GitHub][2])
* **QC tables/metrics** for runs (coverage, mapping, duplication, etc.) referenced in the data descriptor ([Nature][1])

### Benchmark “truth” artifacts

* **High-confidence somatic SNV truth VCF (.vcf.gz)** and **high-confidence regions BED (.bed)** ([Zenodo][4])
* **High-confidence somatic INDEL truth VCF (.vcf.gz)** ([NVIDIA Docs][5])

### Per-run / per-caller outputs (for benchmarking callers)

* **VCFs from individual WES and WGS runs** (caller outputs used in reproducibility/accuracy comparisons) ([Nature][1])
* **Source code / preprocessing pipelines** used to generate alignments and callsets ([Nature][1])

### CNV / copy-number benchmarking outputs (what you typically see)

Depending on the CNV benchmark package/paper/workflow using SEQC2, you’ll usually encounter:

* **Segmented copy-number files** (commonly `.seg`, `.tsv`, or tool-specific tables)
* **Copy-number calls per region/gene** (tool-specific formats)
* **Purity/ploidy summaries** (tool-specific)

SEQC2 CNV benchmarking efforts reference downloading data from ftp-trace and provide CNV benchmark sets/scripts via Zenodo alongside the CNV evaluation study. ([PMC][6])

[1]: https://www.nature.com/articles/s41597-021-01077-5 "Whole genome and exome sequencing reference datasets from a multi-center and cross-platform benchmark study | Scientific Data"
[2]: https://github.com/NVIDIA-Genomics-Research/NVIDIA-Clara-Parabricks-Somatic-Variant-Calling-AWS-Blog?utm_source=chatgpt.com "NVIDIA-Clara-Parabricks-Somatic-Variant-Calling-on-AWS"
[3]: https://www.ncbi.nlm.nih.gov/sra/docs/sradownload/?utm_source=chatgpt.com "Download SRA sequences from Entrez search results - NCBI"
[4]: https://zenodo.org/records/18376872?utm_source=chatgpt.com "High Confidence truth without NeuDiscovered for SEQC2 ..."
[5]: https://docs.nvidia.com/clara/parabricks/4.0.1/How-Tos/SomaticCalling.html "Whole-Genome Somatic Small Variant Calling - NVIDIA Docs"
[6]: https://pmc.ncbi.nlm.nih.gov/articles/PMC11188507/?utm_source=chatgpt.com "Evaluation of somatic copy number variation detection by NGS ..."

