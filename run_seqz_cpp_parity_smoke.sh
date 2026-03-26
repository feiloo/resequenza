#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_seqz_cpp_parity_smoke.sh [options]

Build sequenza-utils_redesign native extensions if needed and run a small
standalone parity smoke test comparing the default C++ seqz kernel against the
preserved Python reference path.

Options:
  --sequtils-dir DIR   Path to sequenza-utils_redesign
                       (default: ./sequenza-utils_redesign)
  --cases N           Number of seeded synthetic parity cases
                       (default: 100)
  --seed N            RNG seed for synthetic cases
                       (default: 0)
  --rebuild           Force rebuild of native extensions before running
  -h, --help          Show this help
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
sequtils_dir="${script_dir}/sequenza-utils_redesign"
case_count=100
seed=0
force_rebuild=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sequtils-dir)
      sequtils_dir="$2"
      shift 2
      ;;
    --cases)
      case_count="$2"
      shift 2
      ;;
    --seed)
      seed="$2"
      shift 2
      ;;
    --rebuild)
      force_rebuild=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if ! [[ "$case_count" =~ ^[0-9]+$ ]] || [[ "$case_count" -lt 1 ]]; then
  echo "Error: --cases must be an integer >= 1 (got: $case_count)" >&2
  exit 1
fi
if ! [[ "$seed" =~ ^[0-9]+$ ]]; then
  echo "Error: --seed must be a non-negative integer (got: $seed)" >&2
  exit 1
fi
if [[ ! -d "$sequtils_dir" || ! -f "$sequtils_dir/setup.py" ]]; then
  echo "Error: sequenza-utils_redesign not found: $sequtils_dir" >&2
  exit 1
fi
if ! command -v python3 >/dev/null 2>&1; then
  echo "Error: required command not found: python3" >&2
  exit 1
fi

export PYTHONPATH="${sequtils_dir}${PYTHONPATH:+:${PYTHONPATH}}"

if [[ "$force_rebuild" -eq 1 ]] || ! python3 - <<'PY' >/dev/null 2>&1
import importlib.util
required = ("sequenza.c_pileup", "sequenza.c_seqz")
raise SystemExit(0 if all(importlib.util.find_spec(name) for name in required) else 1)
PY
then
  echo "[INFO] Building sequenza native extensions in-place"
  (
    cd "$sequtils_dir"
    python3 setup.py build_ext --inplace --force
  )
fi

echo "[INFO] Running seqz C++ parity smoke test"
python3 - "$sequtils_dir" "$case_count" "$seed" <<'PY'
import random
import sys

sys.path.insert(0, sys.argv[1])
case_count = int(sys.argv[2])
seed = int(sys.argv[3])

from sequenza.seqz import (  # noqa: E402
    binned_seqz,
    binned_seqz_python,
    do_seqz,
    do_seqz_python,
    seqz_header,
)


def synthetic_pileup_record(ref, counts, forward_counts, low_quality_mask=None):
    bases = "ACGT"
    pileup = []
    quality = []
    for base, total, forward in zip(bases, counts, forward_counts):
        reverse = total - forward
        if base == ref:
            pileup.append("." * forward)
            pileup.append("," * reverse)
        else:
            pileup.append(base * forward)
            pileup.append(base.lower() * reverse)
        quality.append("I" * total)

    pileup_text = "".join(pileup)
    quality_text = list("".join(quality))
    if low_quality_mask is not None:
        for idx in low_quality_mask:
            if 0 <= idx < len(quality_text):
                quality_text[idx] = "!"
    return (ref, len(pileup_text), pileup_text, "".join(quality_text))


def assert_parity(data, **params):
    cpp = do_seqz(data, **params)
    py = do_seqz_python(data, **params)
    if cpp != py:
        raise SystemExit(
            "[ERROR] seqz parity mismatch\n"
            f"data={data!r}\n"
            f"params={params!r}\n"
            f"cpp={cpp!r}\n"
            f"python={py!r}"
        )


def assert_binner_parity(lines, window):
    cpp = list(binned_seqz(iter(lines), window))
    py = list(binned_seqz_python(iter(lines), window))
    if cpp != py:
        raise SystemExit(
            "[ERROR] binned_seqz parity mismatch\n"
            f"window={window!r}\n"
            f"lines={lines!r}\n"
            f"cpp={cpp!r}\n"
            f"python={py!r}"
        )


fixed_cases = [
    (
        (
            ('T', 29, ',C.C,c,C,c,,,c,cCccC,c,,c,c,,', 'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF'),
            ('T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg', '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</'),
            '50',
        ),
        {},
    ),
    (
        (
            ('T', 29, ',...,,,.,,,,,,,,.,,.,,,,,,,,,', 'BB/<FFFBFFFFFFBFFFF/7/7FBFFFF'),
            ('T', 46, 'c$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg', '/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</'),
            '50',
        ),
        {},
    ),
]

for idx, (data, params) in enumerate(fixed_cases, start=1):
    assert_parity(data, **params)
    print(f"[INFO] fixed case {idx} matched")

header_line = "\t".join(seqz_header()) + "\n"
binner_lines = [
    header_line,
    'chr1\t10\tA\t20\t22\t1.1\t0.6\t0.4\thom\t48\t20\tA\t.\t0\n',
    'chr1\t20\tA\t18\t21\t1.167\t0.7\t0.3\thet\t52\t18\tAC\tAG\t0\n',
    'chr1\t75\tA\t24\t18\t0.75\t0.8\t0.2\thom\t50\t24\tA\t.\t0\n',
    'chr2\t5\tC\t12\t12\t1.0\t1.0\t0\thom\t44\t12\tC\t.\t0\n',
]
assert_binner_parity(binner_lines, 50)
print("[INFO] fixed binner case matched")

rng = random.Random(seed)
for case_idx in range(case_count):
    ref = rng.choice("ACGT")
    normal_counts = [rng.randint(0, 12) for _ in range(4)]
    tumor_counts = [rng.randint(0, 12) for _ in range(4)]
    normal_forward = [rng.randint(0, count) for count in normal_counts]
    tumor_forward = [rng.randint(0, count) for count in tumor_counts]
    normal = synthetic_pileup_record(
        ref,
        normal_counts,
        normal_forward,
        [idx for idx in range(sum(normal_counts)) if rng.random() < 0.15],
    )
    tumor = synthetic_pileup_record(
        ref,
        tumor_counts,
        tumor_forward,
        [idx for idx in range(sum(tumor_counts)) if rng.random() < 0.15],
    )
    gc = rng.choice([13, 37, 50, "13", "37", "50"])
    params = {
        "depth_sum": rng.choice([0, 5, 20, 30]),
        "qlimit": rng.choice([33, 40, 53]),
        "hom_t": rng.choice([0.80, 0.85, 0.90]),
        "het_t": rng.choice([0.20, 0.25, 0.35]),
        "het_f": rng.choice([-0.2, -0.1, 0.1]),
    }
    assert_parity((normal, tumor, gc), **params)

for case_idx in range(case_count):
    lines = [header_line]
    for chromosome in ("chr1", "chr2", "chr3"):
        position = 1
        for _ in range(rng.randint(3, 8)):
            position += rng.randint(1, 40)
            depth_normal = rng.randint(1, 60)
            depth_tumor = rng.randint(1, 60)
            depth_ratio = round(depth_tumor / float(depth_normal), 3)
            gc = rng.randint(0, 100)
            genotype = rng.choice(["hom", "het"])
            alleles_tumor = "." if genotype == "hom" and rng.random() < 0.7 else rng.choice(["AG", "CT", "A0.5:C0.5"])
            lines.append(
                "%s\t%i\tA\t%i\t%i\t%s\t0.6\t0.4\t%s\t%i\t%i\tA\t%s\t0\n"
                % (
                    chromosome,
                    position,
                    depth_normal,
                    depth_tumor,
                    depth_ratio,
                    genotype,
                    gc,
                    min(depth_normal, depth_tumor),
                    alleles_tumor,
                )
            )
    assert_binner_parity(lines, rng.choice([25, 50, 100]))

print(
    f"[OK] seqz C++ parity smoke passed "
    f"({len(fixed_cases)} fixed do_seqz + 1 fixed binner + "
    f"{case_count} synthetic do_seqz + {case_count} synthetic binner cases)"
)
PY
