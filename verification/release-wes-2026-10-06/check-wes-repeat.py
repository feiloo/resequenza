#!/usr/bin/env python3
"""Verify a fresh WES run against reviewed, pinned October outputs."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path


def need(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_map(path, separator, header=False):
    with path.open() as stream:
        if header:
            need(next(stream).strip() == "key\tvalue", "Unexpected manifest header")
        rows = [line.rstrip("\n").split(separator, 1) for line in stream]
    need(all(len(row) == 2 for row in rows), f"Malformed metadata: {path}")
    values = dict(rows)
    need(len(values) == len(rows), f"Duplicate metadata keys: {path}")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--repeat", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    baseline = args.baseline.resolve(strict=True)
    repeat = args.repeat.resolve(strict=True)
    report = {"baseline": str(baseline), "repeat": str(repeat), "seqz_files": [], "result_files": []}
    for manifest, directory, label in (("seqz.sha256", "seqz", "seqz_files"),
                                       ("results.sha256", "results", "result_files")):
        expected_rows = read_map(args.evidence / manifest, "  ")
        for expected, relative in expected_rows.items():
            need(Path(relative).name == relative, f"Unsafe manifest path {relative}")
            old = baseline / directory / relative
            actual = digest(old)
            need(actual == expected, f"Baseline hash mismatch: {old}; expected={expected}; actual={actual}")
            if relative.endswith(("_run_manifest.tsv", "_metadata.tsv", "_sequenza_log.txt")):
                continue
            fresh = repeat / directory / relative
            actual = digest(fresh)
            need(actual == expected, f"Repeat hash mismatch: {fresh}; expected={expected}; actual={actual}")
            report[label].append(relative)
    need(len(report["seqz_files"]) == 25 and len(report["result_files"]) == 9,
         "Unexpected number of reviewed artifacts")

    # date() fields are expected to change on a genuine repeat. Do not relax
    # any numerical/model fields or modify either run's original artifacts.
    name = "tumor_vs_normal_metadata.tsv"
    old_meta = read_map(baseline / "results" / name, "\t", header=True)
    new_meta = read_map(repeat / "results" / name, "\t", header=True)
    need(set(old_meta) == set(new_meta), "Metadata keys differ")
    need({k: v for k, v in old_meta.items() if k != "created_at"} ==
         {k: v for k, v in new_meta.items() if k != "created_at"}, "Model metadata differ")
    name = "tumor_vs_normal_sequenza_log.txt"
    old_log = (baseline / "results" / name).read_text().splitlines()
    new_log = (repeat / "results" / name).read_text().splitlines()
    need(len(old_log) == len(new_log) == 2 and old_log[1] == new_log[1], "Version log differs")
    old_time = datetime.strptime(old_meta["created_at"], "%a %b %d %H:%M:%S %Y")
    new_time = datetime.strptime(new_meta["created_at"], "%a %b %d %H:%M:%S %Y")
    need(new_time >= old_time, "Repeat timestamp precedes baseline")
    need(abs((datetime.strptime(old_log[0], "%a %b %d %H:%M:%S %Y") - old_time).total_seconds()) <= 10 and
         abs((datetime.strptime(new_log[0], "%a %b %d %H:%M:%S %Y") - new_time).total_seconds()) <= 10,
         "Run log/metadata timestamp discrepancy")
    report["timestamp_fields"] = "Reviewed: only metadata.created_at and the first version-log line vary"

    manifest_name = "tumor_vs_normal_run_manifest.tsv"
    old = read_map(baseline / "results" / manifest_name, "\t", header=True)
    new = read_map(repeat / "results" / manifest_name, "\t", header=True)
    changed_paths = {"seqz_input", "normal_pileup_index", "tumor_pileup_index", "seqz_cache_key"}
    need(set(old) == set(new), "Run manifest keys differ")
    for key in set(old) - changed_paths:
        need(old[key] == new[key], f"Unexpected provenance difference: {key}")
    prefix = repeat / "seqz" / "tumor_vs_normal.small.seqz"
    need(new["seqz_input"] == str(prefix), "Wrong repeat seqz path")
    for sample in ("normal", "tumor"):
        key = f"{sample}_pileup_index"
        old_index = Path(old[key].split("|", 1)[0])
        new_index = Path(new[key].split("|", 1)[0])
        need(new_index == repeat.parent / "repeat-inputs" / f"tumor_vs_normal.{sample}.pileup.gz.tbi",
             "Unexpected repeat index location")
        need(digest(old_index) == digest(new_index), "Repeat index contents differ")
    need(Path(new["seqz_cache_key"].split("|", 1)[0]) == Path(str(prefix) + ".cache-key"),
         "Wrong repeat cache key path")
    key_name = "tumor_vs_normal.small.seqz.cache-key"
    old_key = read_map(baseline / "seqz" / key_name, "=")
    new_key = read_map(repeat / "seqz" / key_name, "=")
    need(set(old_key) == set(new_key), "Cache key fields differ")
    input_fields = {"normal", "tumor", "normal_index", "tumor_index"}
    for key in set(old_key) - input_fields:
        need(old_key[key] == new_key[key], f"Run configuration/source differs: {key}")
    for key in input_fields:
        old_identity, new_identity = old_key[key].split("|"), new_key[key].split("|")
        need(Path(old_identity[0]).name == Path(new_identity[0]).name and old_identity[1] == new_identity[1],
             f"Input identity mismatch: {key}")
    report["path_dependent_provenance"] = "Reviewed: fresh scratch paths/index timestamps differ; semantic settings and index bytes agree"
    report["status"] = "PASS_EXACT_NUMERICAL_AND_SEQZ_REPEATABILITY"
    with args.report.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
