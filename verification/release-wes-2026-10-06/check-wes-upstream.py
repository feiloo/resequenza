#!/usr/bin/env python3
"""Validate the upstream wrapper on bounded, real-WES-derived BAM subsets.

Caller must verify the pinned primary and baseline hashes before running.
All generated data go to a NEW scratch directory; no primary inputs are edited.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--seqz-prefix", required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    repo = args.repo.resolve(strict=True)
    work = args.work.resolve()
    work.mkdir(exist_ok=False)
    reference = repo / "primary_testdata/reference/Homo_sapiens_assembly38.fasta"
    rng = random.Random(20261006)
    regions = []
    for chrom in CHROMS:
        chosen = []
        seen = 0
        fallback = None
        with open(f"{args.seqz_prefix}_{chrom}", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                position = int(row["position"])
                if fallback is None:
                    fallback = position
                if row["zygosity.normal"] != "het":
                    continue
                seen += 1
                if len(chosen) < 4:
                    chosen.append(position)
                else:
                    index = rng.randrange(seen)
                    if index < 4:
                        chosen[index] = position
        need(fallback is not None, f"No source rows for {chrom}")
        for position in sorted(set(chosen or [fallback])):
            regions.append((chrom, max(1, position - 500), position + 499))
    bed = work / "regions.bed"
    bed.write_text("".join(f"{chrom}\t{start - 1}\t{end}\n" for chrom, start, end in regions))

    def run(command, **kwargs):
        completed = subprocess.run(command, capture_output=True, timeout=120, **kwargs)
        need(completed.returncode == 0,
             f"Command failed ({completed.returncode}): {command}\n{completed.stderr.decode(errors='replace')}")
        return completed.stdout

    report = {"scope": "96 selected 1 kb windows from canonical WES inputs, not full BAM recomputation",
              "seed": 20261006, "windows": len(regions), "requested_bases": sum(end - start + 1 for _, start, end in regions),
              "chromosomes": CHROMS, "samples": []}
    for sample, label in (("normal", "N"), ("tumor", "T")):
        primary = repo / f"primary_testdata/seqc_wes_data/WES_EA_{label}_1.bwa.dedup.bam"
        subset = work / f"{sample}.bam"
        run(["samtools", "view", "-b", "-M", "-L", str(bed), "-o", str(subset), str(primary)])
        run(["samtools", "index", str(subset)])
        run(["samtools", "quickcheck", "-v", str(subset)])
        reads = int(run(["samtools", "view", "-c", str(subset)]))
        need(0 < subset.stat().st_size < 128 * 1024 * 1024, "Unexpected WES subset size")
        output = work / f"{sample}.pileup.gz"
        command = ["bash", str(repo / "compute_pileup.sh"), "--bam", str(subset),
                   "--reference", str(reference), "--output", str(output),
                   "--threads", "4", "--min-free-gb", "100", "--memory-max", "64G"]
        for chrom in CHROMS:
            command.extend(["--chromosome", chrom])
        with (work / f"{sample}-build.log").open("wb") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=180)
        need(result.returncode == 0, f"{sample} pileup build failed; inspect build log")
        run(["sha256sum", "-c", str(output) + ".sha256"], cwd=work)
        before = {suffix: digest(Path(str(output) + suffix)) for suffix in ("", ".tbi", ".cache-key", ".sha256")}
        reused = run(command)
        need(b"Reusing validated manifest-backed pileup" in reused, "Valid cache was not reused")
        need(before == {suffix: digest(Path(str(output) + suffix)) for suffix in before}, "Cache reuse changed artifacts")

        # Independent one-pass invocation, instead of the wrapper's parallel
        # chromosome jobs and concatenation. Compare decompressed bytes exactly.
        direct_args = ["samtools", "mpileup", "--input-fmt-option", "nthreads=1",
                       "-f", str(reference), "-q", "20", "-Q", "20", str(subset)]
        with (work / f"{sample}-direct.log").open("wb") as log:
            process = subprocess.Popen(direct_args, stdout=subprocess.PIPE, stderr=log)
            try:
                matched_lines = 0
                with gzip.open(output, "rb") as observed:
                    while True:
                        expected_line = process.stdout.readline()
                        observed_line = observed.readline()
                        if not expected_line and not observed_line:
                            break
                        need(expected_line == observed_line,
                             f"{sample} parallel/direct mismatch at line {matched_lines + 1}")
                        matched_lines += 1
                need(process.wait(timeout=30) == 0, "Direct mpileup failed")
            finally:
                if process.poll() is None:
                    process.kill()
                    process.wait()
                process.stdout.close()
        need(matched_lines > 0, "Empty upstream comparison")

        # Also compare each selected window against the ORIGINAL full WES BAM.
        # These targeted reads do not scan or materialize a full WES pileup.
        full_bam_lines = 0
        for chrom, start, end in regions:
            region = f"{chrom}:{start}-{end}"
            direct = run(["samtools", "mpileup", "--input-fmt-option", "nthreads=1",
                          "-r", region, "-f", str(reference), "-q", "20", "-Q", "20", str(primary)])
            observed = run(["tabix", str(output), region])
            need(direct == observed, f"{sample} full-BAM comparison differs in {region}")
            full_bam_lines += len(direct.splitlines())
        entry = {"sample": sample, "subset_reads": reads, "subset_bam_bytes": subset.stat().st_size,
                 "pileup_bytes": output.stat().st_size, "parallel_vs_direct_rows": matched_lines,
                 "full_BAM_window_rows": full_bam_lines, "window_comparisons": len(regions),
                 "cache_reuse": "PASS", "subset_bam_sha256": digest(subset), "pileup_sha256": before[""]}
        report["samples"].append(entry)
        print(json.dumps(entry), flush=True)
    report["status"] = "PASS"
    (work / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS: both real-WES subsets, parallel/direct comparisons, original-BAM windows, and cache reuse")


if __name__ == "__main__":
    main()
