#!/usr/bin/env python3
"""Read-only WES preprocessing audit; no sequenza implementation is imported."""
import argparse
import collections
import csv
import json
import math
import random
import subprocess
from pathlib import Path

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
HEADER = ("chromosome position base.ref depth.normal depth.tumor depth.ratio "
          "Af Bf zygosity.normal GC.percent good.reads AB.normal AB.tumor tumor.strand").split()
NUMERIC = {1, 3, 4, 5, 6, 7, 9, 10}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def equal_rows(actual, expected, context):
    require(len(actual) == len(expected) == 14, f"{context}: field count")
    for i, (a, e) in enumerate(zip(actual, expected)):
        same = math.isclose(float(a), float(e), rel_tol=0, abs_tol=1e-12) if i in NUMERIC else a == str(e)
        require(same, f"{context}: {HEADER[i]} actual={a}, expected={e}")


def rows(path):
    with open(path, newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        require(next(reader) == HEADER, f"{path}: unexpected header")
        yield from reader


class Reference:
    def __init__(self, path):
        self.stream = open(path, "rb")
        self.index = {}
        with open(str(path) + ".fai") as stream:
            for line in stream:
                name, length, offset, bases, width = line.split()[:5]
                self.index[name] = tuple(map(int, (length, offset, bases, width)))
        self.gc_cache = {}

    def fetch(self, chrom, start, end):
        length, offset, bases, width = self.index[chrom]
        require(1 <= start <= end <= length, f"Invalid reference range {chrom}:{start}-{end}")
        out = bytearray()
        while start <= end:
            line, within = divmod(start - 1, bases)
            count = min(end - start + 1, bases - within)
            self.stream.seek(offset + line * width + within)
            chunk = self.stream.read(count)
            require(len(chunk) == count, "Truncated FASTA")
            out.extend(chunk)
            start += count
        return out.decode("ascii").upper()

    def gc(self, chrom, position):
        start = ((position - 1) // 50) * 50 + 1
        key = (chrom, start)
        if key not in self.gc_cache:
            if start + 49 > self.index[chrom][0]:
                self.gc_cache[key] = None
            else:
                seq = self.fetch(chrom, start, start + 49)
                self.gc_cache[key] = (None if seq.count("N") >= 25 else
                    round(100 * seq.count("G") / 50) + round(100 * seq.count("C") / 50))
        return self.gc_cache[key]


def parse_bases(record):
    ref, depth, text, quality = record
    counts = dict.fromkeys("ACGT", 0)
    forward = dict.fromkeys("ACGT", 0)
    i = q = 0
    while i < len(text):
        token = text[i]
        if token == "^":
            require(i + 1 < len(text), "Truncated pileup read-start marker")
            i += 2
            continue
        if token == "$":
            i += 1
            continue
        if token in "+-":
            j = i + 1
            while j < len(text) and text[j].isdigit():
                j += 1
            require(j > i + 1, "Missing pileup indel length")
            size = int(text[i + 1:j])
            require(j + size <= len(text), "Truncated pileup indel")
            i = j + size
            continue
        require(token in ".,ACGTNacgtn*#<>", f"Unsupported pileup token {token!r}")
        require(q < len(quality), "Truncated pileup qualities")
        base = ref if token in ".," else token.upper()
        if base in counts and ord(quality[q]) >= 53:
            counts[base] += 1
            forward[base] += int(token == "." or token in "ACGT")
        q += 1
        i += 1
    require(q == len(quality), "Unconsumed pileup qualities")
    return counts, forward


def raw_seqz(chrom, pos, normal, tumor, reference):
    require(normal[0] == tumor[0] == reference.fetch(chrom, pos, pos),
            f"Reference mismatch at {chrom}:{pos}")
    gc = reference.gc(chrom, pos)
    if gc is None or normal[1] + tumor[1] < 20:
        return None
    nc, nf = parse_bases(normal)
    tc, tf = parse_bases(tumor)
    nn, nt = sum(nc.values()), sum(tc.values())
    if not nn or not nt:
        return None
    ordered = sorted("ACGT", key=lambda b: (-nc[b], b))
    alleles = ordered[:1]
    second = ordered[1]
    if nc[ordered[0]] / nn < 0.9 and nc[second] / nn >= 0.25:
        if -0.2 < nf[second] / nc[second] < 1.2:
            alleles.append(second)
    ratio = round(tumor[1] / normal[1], 3)
    if len(alleles) == 2:
        alleles.sort(key=lambda b: -tc[b])
        af, bf = sorted((tc[b] / nt for b in alleles), reverse=True)
        return [chrom, pos, normal[0], normal[1], tumor[1], ratio,
                round(af, 3), round(bf, 3), "het", gc, nt, "".join(alleles), ".", "0"]
    major = alleles[0]
    novel = [b for b in "ACGT" if tc[b] and not nc[b] and b != major]
    mutations = ":".join(f"{b}{round(tc[b] / nt, 3)}" for b in novel) or "."
    strands = ":".join(f"{b}{round(tf[b] / tc[b], 3)}" for b in novel) or "0"
    return [chrom, pos, normal[0], normal[1], tumor[1], ratio,
            round(tc[major] / nt, 3), 0, "hom", gc, nt, major, mutations, strands]


def query_pileup(path, regions):
    result = subprocess.run(["tabix", str(path), *regions], check=True,
                            capture_output=True, text=True, timeout=120)
    result_rows = {}
    for line in result.stdout.splitlines():
        chrom, pos, ref, depth, bases, qualities = line.split("\t")[:6]
        key = (chrom, int(pos))
        value = (ref.upper(), int(depth), bases, qualities)
        require(key not in result_rows or result_rows[key] == value, "Conflicting duplicate pileup rows")
        result_rows[key] = value
    return result_rows


def audit(args):
    reference = Reference(args.reference)
    rng = random.Random(20261006)
    gc_hist = collections.Counter()
    legacy_hist = collections.Counter()
    report = {"scope": "All seqz rows; deterministic sampled-bin independent oracle",
              "chromosomes": [], "legacy_rows": 0, "legacy_gc_changes": 0,
              "legacy_gc_changes_explained_by_PRE001": 0,
              "legacy_boundary_row_reorders": 0}
    legacy = rows(args.legacy_seqz) if args.legacy_seqz else None
    pending_legacy_variant = None
    last_global_gc = None
    selections = {}
    for chrom in CHROMS:
        sample = []
        boundary_sample = []
        total = bins = variants = 0
        current = []
        previous_gc = last_global_gc
        def retain(block, old_gc):
            nonlocal bins
            if not block:
                return
            bins += 1
            candidate = (block, old_gc)
            if len(sample) < args.sample_bins:
                sample.append(candidate)
            else:
                index = rng.randrange(bins)
                if index < args.sample_bins:
                    sample[index] = candidate
            if (len(boundary_sample) < 4 and len(block) > 1 and
                block[1][1] == block[0][1] and old_gc is not None and
                int(block[0][9]) != old_gc):
                boundary_sample.append(candidate)
        for row in rows(f"{args.seqz_prefix}_{chrom}"):
            total += 1
            require(len(row) == 14 and row[0] == chrom, f"{chrom}: malformed row")
            for index in NUMERIC:
                require(math.isfinite(float(row[index])), f"{chrom}: nonfinite {HEADER[index]}")
            require(int(row[1]) >= 1 and int(row[3]) > 0 and int(row[4]) > 0, "Invalid depth/position")
            require(0 <= float(row[6]) <= 1 and 0 <= float(row[7]) <= 1, "Invalid allele fraction")
            require(0 <= int(row[9]) <= 100, "Invalid GC")
            summary = row[2] == "N" and row[11] == "N"
            if summary:
                retain(current, previous_gc)
                previous_gc = last_global_gc
                if current:
                    require(int(row[1]) > int(current[0][1]) + 50, "Overlapping bins")
                current = [row]
                last_global_gc = int(row[9])
            else:
                require(current and int(current[0][1]) <= int(row[1]) <= int(current[0][1]) + 50,
                        f"{chrom}: variant outside bin")
                require(row[9] == current[0][9], f"{chrom}: variant has wrong bin GC")
                require(row[8] == "het" or row[12] != ".", "Unnecessary buffered nonvariant")
                current.append(row)
                variants += 1
            gc_hist[("normal", int(row[9]), int(row[3]))] += 1
            gc_hist[("tumor", int(row[9]), int(row[4]))] += 1
            if legacy is not None:
                # PRE-001 also moves a new-bin variant out of the previous
                # bin's buffer: legacy has variant,summary; corrected output
                # has summary,variant. Permit only this exact adjacent swap.
                if pending_legacy_variant is not None:
                    old = pending_legacy_variant
                    pending_legacy_variant = None
                    require(not summary and old[:3] == row[:3],
                            "Unexpected legacy row reorder")
                else:
                    old = next(legacy, None)
                    if (old is not None and summary and old[:2] == row[:2] and
                            not (old[2] == "N" and old[11] == "N")):
                        pending_legacy_variant = old
                        old = next(legacy, None)
                        report["legacy_boundary_row_reorders"] += 1
                require(old is not None, "Legacy seqz ended early")
                legacy_hist[("normal", int(old[9]), int(old[3]))] += 1
                legacy_hist[("tumor", int(old[9]), int(old[4]))] += 1
                old_without_gc = list(old)
                old_without_gc[9] = row[9]
                equal_rows(row, old_without_gc, f"Legacy comparison {chrom}:{row[1]}")
                report["legacy_rows"] += 1
                if old[9] != row[9]:
                    report["legacy_gc_changes"] += 1
                    require(not summary and row[1] == current[0][1] and int(old[9]) == previous_gc,
                            f"Unclassified legacy GC difference at {chrom}:{row[1]}: old={old[9]} new={row[9]} previous={previous_gc}")
                    report["legacy_gc_changes_explained_by_PRE001"] += 1
        retain(current, previous_gc)
        require(bins > 0, f"{chrom}: empty partition")
        selected = {int(block[0][1]): block for block, _ in sample + boundary_sample}
        selections[chrom] = [selected[pos] for pos in sorted(selected)]
        report["chromosomes"].append({"chromosome": chrom, "rows": total,
                                     "bins": bins, "variants": variants,
                                     "sampled_bins": len(selected)})
        print(f"SCANNED {chrom}: {total} rows, {variants} variants, {len(selected)} oracle bins", flush=True)
    if legacy is not None:
        require(pending_legacy_variant is None and next(legacy, None) is None,
                "Legacy seqz has extra rows")
    histogram = Path(args.report).with_suffix(".raw-gc.tsv")
    with histogram.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["sample", "gc", "depth", "count"])
        for (sample, gc, depth), count in sorted(gc_hist.items()):
            writer.writerow([sample, gc, depth, count])
    if legacy_hist:
        with Path(args.report).with_suffix(".legacy-raw-gc.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["sample", "gc", "depth", "count"])
            for (sample, gc, depth), count in sorted(legacy_hist.items()):
                writer.writerow([sample, gc, depth, count])
    checked_rows = checked_bins = checked_raw_positions = 0
    for chrom in CHROMS:
        blocks = selections[chrom]
        regions = [f"{chrom}:{block[0][1]}-{min(int(block[0][1]) + 50, reference.index[chrom][0])}" for block in blocks]
        normal = query_pileup(args.normal, regions)
        tumor = query_pileup(args.tumor, regions)
        for block in blocks:
            start = int(block[0][1])
            raw = []
            for pos in range(start, min(start + 50, reference.index[chrom][0]) + 1):
                key = (chrom, pos)
                if key in normal and key in tumor:
                    checked_raw_positions += 1
                    value = raw_seqz(chrom, pos, normal[key], tumor[key], reference)
                    if value is not None:
                        raw.append(value)
            require(raw and raw[0][1] == start, f"Oracle bin start mismatch at {chrom}:{start}")
            size = len(raw)
            gc = round(sum(row[9] for row in raw) / size)
            expected = [[chrom, start, "N",
                         round(sum(row[3] for row in raw) / size),
                         round(sum(row[4] for row in raw) / size),
                         round(sum(row[5] for row in raw) / size, 3),
                         1.0, 0, "hom", gc, size, "N", ".", "0"]]
            for row in raw:
                if row[8] == "het" or row[12] != ".":
                    row[9] = gc
                    expected.append(row)
            require(len(block) == len(expected), f"{chrom}:{start}: oracle row-count mismatch {len(block)} != {len(expected)}")
            for actual, desired in zip(block, expected):
                equal_rows(actual, desired, f"Independent bin {chrom}:{start}")
            checked_bins += 1
            checked_rows += len(block)
        print(f"ORACLE {chrom}: {len(blocks)} bins passed", flush=True)
    report.update(status="PASS", sampled_bins=checked_bins, sampled_seqz_rows=checked_rows,
                  sampled_matched_pileup_positions=checked_raw_positions,
                  total_seqz_rows=sum(c["rows"] for c in report["chromosomes"]),
                  total_variants=sum(c["variants"] for c in report["chromosomes"]))
    Path(args.report).write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: value for key, value in report.items() if key != "chromosomes"}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seqz-prefix", required=True)
    parser.add_argument("--normal", required=True)
    parser.add_argument("--tumor", required=True)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--legacy-seqz")
    parser.add_argument("--report", required=True)
    parser.add_argument("--sample-bins", type=int, default=6)
    args = parser.parse_args()
    require(args.sample_bins > 0, "At least one sampled bin required")
    audit(args)


if __name__ == "__main__":
    main()
