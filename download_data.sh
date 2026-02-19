#!/bin/bash
set -euo pipefail
# Download matched WES tumor/normal (aligned BAMs + indexes)
wget -c https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_T_1.bwa.dedup.bam
wget -c https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_T_1.bwa.dedup.bai
wget -c https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_N_1.bwa.dedup.bam
wget -c https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/WES_EA_N_1.bwa.dedup.bai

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

