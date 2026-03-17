"""Test-data bootstrap for sequenza-utils redesign tests.

Seed inputs remain under ``test/data`` in the repo (FASTA + FASTQ).
Regenerable artifacts are cached under:
  ``<workspace>/ephemeral_build_testdata/sequenza_utils_redesign_testdata``
or ``$SEQUENZA_UTILS_TESTDATA_DIR`` if set.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from typing import Iterable

from sequenza.misc import countN, xopen


def _abspath(path: str) -> str:
    return os.path.abspath(path)


TEST_DIR = _abspath(os.path.dirname(__file__))
SEQUTILS_DIR = _abspath(os.path.join(TEST_DIR, ".."))
WORKSPACE_DIR = _abspath(os.path.join(SEQUTILS_DIR, ".."))
SEED_DATA_DIR = _abspath(os.path.join(TEST_DIR, "data"))
TEST_DATA_DIR = _abspath(os.environ.get(
    "SEQUENZA_UTILS_TESTDATA_DIR",
    os.path.join(
        WORKSPACE_DIR, "ephemeral_build_testdata",
        "sequenza_utils_redesign_testdata",
    ),
))


def test_data_path(*parts: str) -> str:
    return os.path.join(TEST_DATA_DIR, *parts)


def seed_data_path(*parts: str) -> str:
    return os.path.join(SEED_DATA_DIR, *parts)


def _ensure_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)


def _copy_if_missing(src: str, dst: str) -> None:
    if os.path.isfile(dst):
        return
    if not os.path.isfile(src):
        return
    _ensure_dir(os.path.dirname(dst))
    shutil.copy2(src, dst)


def _cmd_exists(cmd: str) -> bool:
    return shutil.which(cmd) is not None


def _run(cmd: Iterable[str]) -> None:
    proc = subprocess.run(list(cmd), check=False)
    if proc.returncode != 0:
        raise RuntimeError("Command failed: %s" % " ".join(cmd))


def iter_fasta_windows(fa_file, window):
    window = int(window)
    chromosome = None
    start = 1
    buffer = ""

    for raw_line in fa_file:
        line = raw_line.strip()
        if line == "":
            continue
        if line.startswith(">"):
            if chromosome is not None:
                while len(buffer) >= window:
                    yield (
                        chromosome, start, start + window - 1, buffer[:window]
                    )
                    buffer = buffer[window:]
                    start += window
                if buffer != "":
                    yield (
                        chromosome, start, start + len(buffer) - 1, buffer
                    )
            chromosome = line.lstrip(">").split()[0]
            start = 1
            buffer = ""
            continue

        buffer += line.upper()
        while len(buffer) >= window:
            yield (
                chromosome, start, start + window - 1, buffer[:window]
            )
            buffer = buffer[window:]
            start += window

    if chromosome is not None and buffer != "":
        yield (
            chromosome, start, start + len(buffer) - 1, buffer
        )


def _ensure_seed_inputs() -> None:
    # Seed FASTA
    _copy_if_missing(
        seed_data_path("fasta", "subset.fa.gz"),
        test_data_path("fasta", "subset.fa.gz"),
    )
    # Seed FASTQs
    for fq in ("testn_1.fq.gz", "testn_2.fq.gz", "testt_1.fq.gz", "testt_2.fq.gz"):
        _copy_if_missing(
            seed_data_path("fastq", fq),
            test_data_path("fastq", fq),
        )
    # If an old in-repo cached GC exists, migrate once.
    _copy_if_missing(
        seed_data_path("gc", "summary_gc50.wig.gz"),
        test_data_path("gc", "summary_gc50.wig.gz"),
    )
    _copy_if_missing(
        seed_data_path("fasta", "subset.gc50.gz"),
        test_data_path("fasta", "subset.gc50.gz"),
    )
    # One-time migration of previously generated in-repo fixtures (if still present).
    for rel in (
        ("bam", "testnorm.bam"),
        ("bam", "testnorm.bam.bai"),
        ("bam", "testtum.bam"),
        ("bam", "testtum.bam.bai"),
        ("mpileup", "testnorm.pileup.gz"),
        ("mpileup", "testnorm.pileup.gz.tbi"),
        ("mpileup", "testtum.pileup.gz"),
        ("mpileup", "testtum.pileup.gz.tbi"),
    ):
        _copy_if_missing(seed_data_path(*rel), test_data_path(*rel))


def _ensure_gc_wiggle() -> None:
    gc_wig = test_data_path("gc", "summary_gc50.wig.gz")
    fasta_gc = test_data_path("fasta", "subset.gc50.gz")
    if os.path.isfile(gc_wig) and os.path.getsize(gc_wig) > 0:
        if not (os.path.isfile(fasta_gc) and os.path.getsize(fasta_gc) > 0):
            _ensure_dir(os.path.dirname(fasta_gc))
            shutil.copy2(gc_wig, fasta_gc)
        return
    ref_fasta = test_data_path("fasta", "subset.fa.gz")
    if not os.path.isfile(ref_fasta):
        return
    _ensure_dir(os.path.dirname(gc_wig))
    with xopen(ref_fasta, "rt") as fa_file, xopen(gc_wig, "wt") as wig_out:
        current_chrom = None
        for chromosome, start, end, nucleotides in iter_fasta_windows(
                fa_file, 50):
            ns_pct = countN(nucleotides, "N")
            if ns_pct < 50 and (end - start + 1) == 50:
                gc = int(round(countN(nucleotides, "G"), 0) +
                         round(countN(nucleotides, "C"), 0))
                if chromosome != current_chrom:
                    current_chrom = chromosome
                    wig_out.write(
                        "variableStep chrom=%s span=50\n" % current_chrom
                    )
                wig_out.write("%s\t%s\n" % (start, gc))
    _ensure_dir(os.path.dirname(fasta_gc))
    shutil.copy2(gc_wig, fasta_gc)


def _ensure_bams() -> None:
    normal_bam = test_data_path("bam", "testnorm.bam")
    tumor_bam = test_data_path("bam", "testtum.bam")
    if os.path.isfile(normal_bam) and os.path.isfile(tumor_bam):
        return

    if not (_cmd_exists("bwa") and _cmd_exists("samtools")):
        return

    ref_fasta = test_data_path("fasta", "subset.fa.gz")
    normal_r1 = test_data_path("fastq", "testn_1.fq.gz")
    normal_r2 = test_data_path("fastq", "testn_2.fq.gz")
    tumor_r1 = test_data_path("fastq", "testt_1.fq.gz")
    tumor_r2 = test_data_path("fastq", "testt_2.fq.gz")
    if not all(os.path.isfile(p) for p in (
            ref_fasta, normal_r1, normal_r2, tumor_r1, tumor_r2)):
        return

    _ensure_dir(test_data_path("bam"))
    _run(["samtools", "faidx", ref_fasta])
    if not os.path.isfile(ref_fasta + ".bwt"):
        _run(["bwa", "index", ref_fasta])

    if not os.path.isfile(normal_bam):
        p1 = subprocess.Popen(
            ["bwa", "mem", "-R", "@RG\\tID:sequenza_test_normal\\tSM:sequenza_test_normal",
             ref_fasta, normal_r1, normal_r2],
            stdout=subprocess.PIPE,
        )
        try:
            p2 = subprocess.Popen(
                ["samtools", "sort", "-l", "9", "-O", "bam", "--reference", ref_fasta, "-o", normal_bam],
                stdin=p1.stdout,
                stdout=subprocess.DEVNULL,
            )
            p2.communicate()
        finally:
            if p1.stdout:
                p1.stdout.close()
        p1.wait()
        if p1.returncode != 0 or p2.returncode != 0:
            raise RuntimeError("Failed to build normal BAM fixture")
        _run(["samtools", "index", normal_bam])

    if not os.path.isfile(tumor_bam):
        p1 = subprocess.Popen(
            ["bwa", "mem", "-R", "@RG\\tID:sequenza_test_tumor\\tSM:sequenza_test_tumor",
             ref_fasta, tumor_r1, tumor_r2],
            stdout=subprocess.PIPE,
        )
        try:
            p2 = subprocess.Popen(
                ["samtools", "sort", "-l", "9", "-O", "bam", "--reference", ref_fasta, "-o", tumor_bam],
                stdin=p1.stdout,
                stdout=subprocess.DEVNULL,
            )
            p2.communicate()
        finally:
            if p1.stdout:
                p1.stdout.close()
        p1.wait()
        if p1.returncode != 0 or p2.returncode != 0:
            raise RuntimeError("Failed to build tumor BAM fixture")
        _run(["samtools", "index", tumor_bam])


def _ensure_mpileups() -> None:
    normal_pileup = test_data_path("mpileup", "testnorm.pileup.gz")
    tumor_pileup = test_data_path("mpileup", "testtum.pileup.gz")
    if os.path.isfile(normal_pileup) and os.path.isfile(tumor_pileup):
        return

    if not (_cmd_exists("samtools") and _cmd_exists("bgzip") and _cmd_exists("tabix")):
        return

    ref_fasta = test_data_path("fasta", "subset.fa.gz")
    normal_bam = test_data_path("bam", "testnorm.bam")
    tumor_bam = test_data_path("bam", "testtum.bam")
    if not all(os.path.isfile(p) for p in (ref_fasta, normal_bam, tumor_bam)):
        return

    _ensure_dir(test_data_path("mpileup"))
    if not os.path.isfile(normal_pileup):
        with open(normal_pileup, "wb") as out:
            p1 = subprocess.Popen(
                ["samtools", "mpileup", "-f", ref_fasta, "-q", "20", "-Q", "20", normal_bam],
                stdout=subprocess.PIPE,
            )
            try:
                p2 = subprocess.Popen(["bgzip", "-c"], stdin=p1.stdout, stdout=out)
                p2.communicate()
            finally:
                if p1.stdout:
                    p1.stdout.close()
            p1.wait()
            if p1.returncode != 0 or p2.returncode != 0:
                raise RuntimeError("Failed to build normal mpileup fixture")
        _run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", normal_pileup])

    if not os.path.isfile(tumor_pileup):
        with open(tumor_pileup, "wb") as out:
            p1 = subprocess.Popen(
                ["samtools", "mpileup", "-f", ref_fasta, "-q", "20", "-Q", "20", tumor_bam],
                stdout=subprocess.PIPE,
            )
            try:
                p2 = subprocess.Popen(["bgzip", "-c"], stdin=p1.stdout, stdout=out)
                p2.communicate()
            finally:
                if p1.stdout:
                    p1.stdout.close()
            p1.wait()
            if p1.returncode != 0 or p2.returncode != 0:
                raise RuntimeError("Failed to build tumor mpileup fixture")
        _run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", tumor_pileup])


def ensure_test_data_cache() -> None:
    """Ensure cached test-data layout exists; regenerate artifacts when possible."""
    _ensure_dir(TEST_DATA_DIR)
    for name in ("tmp", "fastq", "fasta", "bam", "mpileup", "gc"):
        _ensure_dir(test_data_path(name))
    _ensure_seed_inputs()
    _ensure_gc_wiggle()
    _ensure_bams()
    _ensure_mpileups()


def file_required_for_tests(*parts: str) -> str:
    return test_data_path(*parts)


# Best-effort bootstrap at import time for unittest discover.
try:
    ensure_test_data_cache()
except Exception:
    # Keep import resilient; individual tests will skip if required files are absent.
    pass
