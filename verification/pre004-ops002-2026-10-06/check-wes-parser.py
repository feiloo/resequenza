#!/usr/bin/env python3
"""Read-only parser check on the pinned, small real-WES upstream subsets."""
import argparse
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import shlex
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--python-build", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    repo = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(args.python_build.resolve(strict=True)))
    from sequenza import c_pileup
    if not Path(c_pileup.__file__).resolve().is_relative_to(args.python_build.resolve()):
        raise RuntimeError("Not using the requested fresh Python extension")

    oracle_path = repo / "verification/wes-correctness-2026-10-06/check-preprocessing.py"
    spec = importlib.util.spec_from_file_location("independent_pileup", oracle_path)
    oracle = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(oracle)
    manifest = json.loads((repo / "verification/release-wes-2026-10-06/reports/upstream-report.json").read_text())
    report = {"scope": "Pinned WES subsets only; no new pileups or BAMs", "samples": []}
    for sample in manifest["samples"]:
        if sample["sample"] not in ("normal", "tumor"):
            raise RuntimeError("Unexpected sample")
        path = args.inputs / (sample["sample"] + ".pileup.gz")
        if path.stat().st_size > 64 * 1024 * 1024:
            raise RuntimeError(f"Not a small upstream subset: {path}")
        with path.open("rb") as stream:
            actual = hashlib.file_digest(stream, "sha256").hexdigest()
        expected = sample["pileup_sha256"]
        if actual != expected:
            raise RuntimeError(f"Hash mismatch: {path}; expected={expected}; actual={actual}. "
                               f"Manual quarantine: mv -n -- {shlex.quote(str(path))} "
                               f"{shlex.quote(str(path) + '.mismatch')}")
        count = 0
        with gzip.open(path, "rt") as stream:
            for line in stream:
                chrom, pos, ref, depth, bases, qualities = line.rstrip("\n").split("\t")
                record = (ref.upper(), int(depth), bases, qualities)
                counts, forward = oracle.parse_bases(record)
                observed = c_pileup.acgt(pileup=bases, quality=qualities,
                                         depth=int(depth), reference=ref.upper(), qlimit=53)
                if any(observed[base] != counts[base] for base in "ACGT") or \
                        observed["Z"] != [forward[base] for base in "ACGT"]:
                    raise RuntimeError(f"Independent count mismatch at {sample['sample']} {chrom}:{pos}")
                count += 1
        if count != sample["parallel_vs_direct_rows"]:
            raise RuntimeError("Unexpected number of pinned subset rows")
        report["samples"].append({"sample": sample["sample"], "rows": count,
                                  "sha256": actual, "status": "PASS"})
    report["status"] = "PASS_INDEPENDENT_COUNTS_AND_GRAMMAR"
    with args.report.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
