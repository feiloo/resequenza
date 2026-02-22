###############################
#
# Prepare test files:
#  - Use bwa to build BAM files
#  - Use samtools to build pileups
#  - build GC wiggle if missing
#
###############################

# External program requirements:
# BWA mem
# samtools
# tabix
# bgzip

import os
from shutil import rmtree
import shutil
import shlex
import subprocess
from sequenza.misc import xopen, countN
from sequenza.fasta import Fasta
from sequenza.wig import Wiggle

# Set path and file names
test_data = 'test/data'
tmp_dir = os.path.join(test_data, 'tmp')
fastq_dir = os.path.join(test_data, 'fastq')
fasta_dir = os.path.join(test_data, 'fasta')
bam_dir = os.path.join(test_data, 'bam')
pup_dir = os.path.join(test_data, 'mpileup')
gc_dir = os.path.join(test_data, 'gc')

ref_fasta = os.path.join(fasta_dir, 'subset.fa.gz')
bam_tumor = os.path.join(bam_dir, 'testtum.bam')
bam_normal = os.path.join(bam_dir, 'testnorm.bam')
pup_tumor = os.path.join(pup_dir, 'testtum.pileup')
pup_normal = os.path.join(pup_dir, 'testnorm.pileup')
gc_wig = os.path.join(gc_dir, 'summary_gc50.wig.gz')

has_bwa = shutil.which('bwa') is not None
has_samtools = shutil.which('samtools') is not None
has_bgzip = shutil.which('bgzip') is not None
has_tabix = shutil.which('tabix') is not None


def fastq_bam(f1, f2, fasta, bam_out, head_id, bwa_bin='bwa',
              samtools_bin='samtools'):
    bwa_idx = "%s index %s" % (bwa_bin, fasta)
    bwa_mem = "%s mem -r '@RG\\tID:%s\\tSM:%s' %s %s %s" % (
        bwa_bin, head_id, head_id, fasta, f1, f2)
    bam_srt = "%s sort -l 9 -O bam --reference %s" % (
        samtools_bin, fasta)
    bam_idx = "%s index %s" % (
        samtools_bin, bam_out)
    bwa_idx = shlex.split(bwa_idx)
    bwa_mem = shlex.split(bwa_mem)
    bam_srt = shlex.split(bam_srt)
    bam_idx = shlex.split(bam_idx)
    proc1 = subprocess.Popen(bwa_idx)
    proc1.communicate()
    with open(bam_out, 'wb') as out:
        proc2 = subprocess.Popen(bwa_mem, stdout=subprocess.PIPE)
        proc3 = subprocess.Popen(bam_srt, stdin=proc2.stdout, stdout=out)
        proc3.communicate()
    proc4 = subprocess.Popen(bam_idx)
    proc4.communicate()


def fasta_idx(fasta, samtools_bin='samtools'):
    idx = "%s faidx %s" % (samtools_bin, fasta)
    idx = shlex.split(idx)
    proc1 = subprocess.Popen(idx)
    proc1.communicate()


def bgzip_file(file, bgzip_bin='bgzip', tabix_bin='tabix'):
    bgz = "%s %s" % (bgzip_bin, file)
    tbx = "%s -s 1 -b 2 -e 2 %s" % (tabix_bin, file + '.gz')
    bgz = shlex.split(bgz)
    tbx = shlex.split(tbx)
    proc1 = subprocess.Popen(bgz)
    proc1.communicate()
    proc2 = subprocess.Popen(tbx)
    proc2.communicate()


def bam_to_pileup(bam_file, fasta, output, samtools_bin='samtools'):
    cmd = [
        samtools_bin, 'mpileup', '-f', fasta, '-q', '20', '-Q', '20', bam_file
    ]
    with open(output, 'wt') as out:
        proc = subprocess.Popen(cmd, stdout=out)
        proc.communicate()


try:
    rmtree(tmp_dir)
    os.mkdir(tmp_dir)
except OSError:
    os.mkdir(tmp_dir)

# fasta index
if has_samtools:
    fasta_idx(ref_fasta)

# BAM files
if not os.path.isdir(bam_dir):
    os.makedirs(bam_dir)
    if has_bwa and has_samtools:
        fastq_bam(os.path.join(fastq_dir, 'testn_1.fq.gz'),
                  os.path.join(fastq_dir, 'testn_2.fq.gz'),
                  ref_fasta, bam_normal, 'sequenza_test_normal')
        fastq_bam(os.path.join(fastq_dir, 'testt_1.fq.gz'),
                  os.path.join(fastq_dir, 'testt_2.fq.gz'),
                  ref_fasta, bam_tumor, 'sequenza_test_tumor')

# mpileup files
if not os.path.isdir(pup_dir):
    os.makedirs(pup_dir)
    if has_samtools and has_bgzip and has_tabix and \
            os.path.isfile(bam_normal) and os.path.isfile(bam_tumor):
        bam_to_pileup(bam_normal, ref_fasta, pup_normal)
        bgzip_file(pup_normal)
        bam_to_pileup(bam_tumor, ref_fasta, pup_tumor)
        bgzip_file(pup_tumor)

# gc files
if not os.path.isdir(gc_dir):
    os.makedirs(gc_dir)
    with xopen(ref_fasta, 'rt') as fa_file, xopen(gc_wig, 'wt') as wig_out:
        stream_fasta = Fasta(fa_file, 50)
        wiggle = Wiggle(wig_out)
        for seq in stream_fasta:
            if seq:
                nucleotides = seq[3]
                Ns = countN(nucleotides, 'N')
                if Ns < 50 and (seq[2] - seq[1] + 1) == 50:
                    gc = int(round(countN(nucleotides, 'G'), 0) +
                             round(countN(nucleotides, 'C'), 0))
                    wiggle.write((seq[0], seq[1], (seq[2] + 1), gc))
