#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  test_redesign_benchmark.sh [options]

Benchmark old vs redesign Sequenza CNV outputs against SEQC orthogonal
CNV targets bundled in SEQC_CNV_raw_data.zip.

Default inputs:
  old:      ephemeral_build_testdata/out_wes_old300/results/tumor_vs_normal_segments.txt
  redesign: ephemeral_build_testdata/out_wes_redesign300/results/tumor_vs_normal_segments.txt
  target:   ephemeral_build_testdata/benchmark_target/seqc2/cnv_target/SEQC_CNV_raw_data.zip

Options:
  --old-segments FILE         Old/reference segments file
  --new-segments FILE         Redesign segments file
  --target-zip FILE           SEQC CNV target zip file
  --out-tsv FILE              Output metrics TSV
  --sex female|male           Sex used if default CNV results must be generated
  --compare-events LIST       Events to assert (comma-separated, default: ALL)
                              Allowed: ALL,DEL,DUP
  --max-precision-drop FLOAT  Max allowed redesign precision drop (default: 0.05)
  --max-recall-drop FLOAT     Max allowed redesign recall drop (default: 0.05)
  --max-f1-drop FLOAT         Max allowed redesign F1 drop (default: 0.03)
  -h, --help                  Show help

Truth sets scored:
  - long_reads_pacbio_10x
  - affy_array
  - illumina_array
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data_root="${script_dir}/ephemeral_build_testdata"

default_old_segments="${data_root}/out_wes_old300/results/tumor_vs_normal_segments.txt"
default_new_segments="${data_root}/out_wes_redesign300/results/tumor_vs_normal_segments.txt"
default_target_zip="${data_root}/benchmark_target/seqc2/cnv_target/SEQC_CNV_raw_data.zip"
old_segments="$default_old_segments"
new_segments="$default_new_segments"
target_zip="$default_target_zip"
out_tsv="${data_root}/benchmark_target/seqc2/cnv_target/benchmark_old_redesign_vs_targets.tsv"
compare_events="ALL"
max_precision_drop="0.05"
max_recall_drop="0.05"
max_f1_drop="0.03"
sex=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --old-segments)
      old_segments="$2"; shift 2 ;;
    --new-segments)
      new_segments="$2"; shift 2 ;;
    --target-zip)
      target_zip="$2"; shift 2 ;;
    --out-tsv)
      out_tsv="$2"; shift 2 ;;
    --sex)
      sex="$2"; shift 2 ;;
    --compare-events)
      compare_events="$2"; shift 2 ;;
    --max-precision-drop)
      max_precision_drop="$2"; shift 2 ;;
    --max-recall-drop)
      max_recall_drop="$2"; shift 2 ;;
    --max-f1-drop)
      max_f1_drop="$2"; shift 2 ;;
    -h|--help)
      usage
      exit 0 ;;
    *)
      echo "Error: unknown argument '$1'" >&2
      usage >&2
      exit 1 ;;
  esac
done

check_cmd() {
  local c="$1"
  if ! command -v "$c" >/dev/null 2>&1; then
    echo "Error: required command not found: $c" >&2
    exit 1
  fi
}

check_file() {
  local f="$1"
  if [[ ! -s "$f" ]]; then
    echo "Error: file not found or empty: $f" >&2
    exit 1
  fi
}

check_cmd python3

abspath() {
  local p="$1"
  if [[ "$p" == /* ]]; then
    printf '%s\n' "$p"
  else
    printf '%s\n' "$PWD/$p"
  fi
}

old_segments_abs="$(abspath "$old_segments")"
new_segments_abs="$(abspath "$new_segments")"
target_zip_abs="$(abspath "$target_zip")"
default_old_abs="$(abspath "$default_old_segments")"
default_new_abs="$(abspath "$default_new_segments")"
default_target_abs="$(abspath "$default_target_zip")"

if { [[ "$old_segments_abs" == "$default_old_abs" ]] && [[ ! -s "$old_segments_abs" ]]; } \
  || { [[ "$new_segments_abs" == "$default_new_abs" ]] && [[ ! -s "$new_segments_abs" ]]; }; then
  if [[ "$sex" != "female" && "$sex" != "male" ]]; then
    echo "Error: --sex female|male is required to generate default CNV results" >&2
    exit 1
  fi
  echo "[INFO] Missing default old/new segment cache; generating via test_redesign_equal.sh"
  bash "${script_dir}/test_redesign_equal.sh" --sex "$sex"
fi

if [[ "$target_zip_abs" == "$default_target_abs" && ! -s "$target_zip_abs" ]]; then
  echo "[INFO] Missing default SEQC target zip; downloading via download_seqc_truth_target.sh"
  bash "${script_dir}/download_seqc_truth_target.sh" --cnv-only
fi

check_file "$old_segments"
check_file "$new_segments"
check_file "$target_zip"
mkdir -p "$(dirname "$out_tsv")"

python3 - "$old_segments" "$new_segments" "$target_zip" "$out_tsv" \
  "$compare_events" "$max_precision_drop" "$max_recall_drop" "$max_f1_drop" <<'PY'
import csv
import io
import sys
import zipfile
from pathlib import Path


def err(msg: str) -> None:
    print(msg, file=sys.stderr)


def norm_chr(c: str) -> str:
    c = str(c).strip()
    if not c:
        return ""
    if c.lower().startswith("chr"):
        return "chr" + c[3:]
    return "chr" + c


CANONICAL = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
EVENTS = {"DEL", "DUP", "ALL"}


def load_seq_segments(path: Path):
    rows = []
    with path.open() as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        required = {"chromosome", "start.pos", "end.pos", "CNt"}
        missing = required - set(rd.fieldnames or [])
        if missing:
            raise RuntimeError(f"{path} missing required columns: {sorted(missing)}")
        for r in rd:
            chrom = norm_chr(r["chromosome"])
            if chrom not in CANONICAL:
                continue
            try:
                start = int(float(r["start.pos"])) - 1
                end = int(float(r["end.pos"]))
                cnt = float(r["CNt"])
            except Exception:
                continue
            if end <= start:
                continue
            if cnt < 2:
                ev = "DEL"
            elif cnt > 2:
                ev = "DUP"
            else:
                continue
            rows.append((chrom, start, end, ev))
    return rows


def zip_text_reader(zf: zipfile.ZipFile, member: str, encoding: str = "utf-8"):
    try:
        raw = zf.open(member)
    except KeyError as e:
        raise RuntimeError(f"Required target member not found in zip: {member}") from e
    return io.TextIOWrapper(raw, encoding=encoding, errors="replace", newline="")


def load_bed_member(zf: zipfile.ZipFile, member: str, event: str):
    rows = []
    with zip_text_reader(zf, member) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            chrom = norm_chr(parts[0])
            if chrom not in CANONICAL:
                continue
            try:
                start = int(parts[1])
                end = int(parts[2])
            except Exception:
                continue
            if end > start:
                rows.append((chrom, start, end, event))
    return rows


def load_affy_member(zf: zipfile.ZipFile, member: str):
    rows = []
    with zip_text_reader(zf, member, encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            typ = (r.get("Type") or "").strip().lower()
            if typ == "loss":
                event = "DEL"
            elif typ == "gain":
                event = "DUP"
            else:
                continue
            loc = (r.get("Full Location") or "").strip()
            if ":" not in loc or "-" not in loc:
                continue
            try:
                chrom_from_loc, span = loc.split(":", 1)
                start_s, end_s = span.split("-", 1)
                start = int(start_s) - 1
                end = int(end_s)
            except Exception:
                continue
            chrom = norm_chr(chrom_from_loc or (r.get("Chromosome") or ""))
            if chrom not in CANONICAL:
                continue
            if end > start:
                rows.append((chrom, start, end, event))
    return rows


def load_illumina_member(zf: zipfile.ZipFile, member: str):
    rows = []
    with zip_text_reader(zf, member, encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            try:
                val = float(r["Value"])
                start = int(r["Start"])
                end = int(r["End"])
            except Exception:
                continue
            if end <= start:
                continue
            if val < 2:
                event = "DEL"
            elif val > 2:
                event = "DUP"
            else:
                continue
            chrom = norm_chr(r.get("Chr", ""))
            if chrom not in CANONICAL:
                continue
            rows.append((chrom, start, end, event))
    return rows


def merge_intervals(records):
    by_key = {}
    for chrom, start, end, event in records:
        by_key.setdefault((chrom, event), []).append((start, end))
    out = {}
    for key, vals in by_key.items():
        vals.sort()
        merged = []
        for s, e in vals:
            if not merged or s > merged[-1][1]:
                merged.append([s, e])
            elif e > merged[-1][1]:
                merged[-1][1] = e
        out[key] = [(a, b) for a, b in merged]
    return out


def total_bp(merged):
    return sum(e - s for arr in merged.values() for s, e in arr)


def overlap_bp(a, b):
    n = 0
    for key in set(a.keys()) & set(b.keys()):
        av = a[key]
        bv = b[key]
        i = j = 0
        while i < len(av) and j < len(bv):
            s = max(av[i][0], bv[j][0])
            e = min(av[i][1], bv[j][1])
            if e > s:
                n += e - s
            if av[i][1] <= bv[j][1]:
                i += 1
            else:
                j += 1
    return n


def score(pred, truth):
    p = merge_intervals(pred)
    t = merge_intervals(truth)
    tp = overlap_bp(p, t)
    pred_bp = total_bp(p)
    truth_bp = total_bp(t)
    precision = tp / pred_bp if pred_bp else 0.0
    recall = tp / truth_bp if truth_bp else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
    return {
        "pred_bp": pred_bp,
        "truth_bp": truth_bp,
        "tp_bp": tp,
        "precision_bp": precision,
        "recall_bp": recall,
        "f1_bp": f1,
    }


def parse_events(s: str):
    out = []
    for item in s.split(","):
        ev = item.strip().upper()
        if not ev:
            continue
        if ev not in EVENTS:
            raise RuntimeError(f"Invalid event in --compare-events: {ev}. Allowed: ALL,DEL,DUP")
        out.append(ev)
    if not out:
        out = ["ALL"]
    return out


def as_float(name: str, value: str):
    try:
        x = float(value)
    except Exception as e:
        raise RuntimeError(f"Invalid float for {name}: {value}") from e
    if x < 0:
        raise RuntimeError(f"{name} must be >= 0")
    return x


old_segments = Path(sys.argv[1])
new_segments = Path(sys.argv[2])
target_zip = Path(sys.argv[3])
out_tsv = Path(sys.argv[4])
compare_events = parse_events(sys.argv[5])
max_precision_drop = as_float("--max-precision-drop", sys.argv[6])
max_recall_drop = as_float("--max-recall-drop", sys.argv[7])
max_f1_drop = as_float("--max-f1-drop", sys.argv[8])

pred_sets = {
    "old": load_seq_segments(old_segments),
    "redesign": load_seq_segments(new_segments),
}

with zipfile.ZipFile(target_zip) as zf:
    truth_sets = {
        "long_reads_pacbio_10x": (
            load_bed_member(
                zf,
                "SEQC_CNV_raw_data/data/orthogonal_technologies/long_reads/result_BED/PacBio/PB_Tumor.grt30kb.DEL.bed",
                "DEL",
            )
            + load_bed_member(
                zf,
                "SEQC_CNV_raw_data/data/orthogonal_technologies/long_reads/result_BED/PacBio/PB_Tumor.grt30kb.DUP.bed",
                "DUP",
            )
            + load_bed_member(
                zf,
                "SEQC_CNV_raw_data/data/orthogonal_technologies/long_reads/result_BED/10x_Genomics/10x_Tumor.grt30kb.DEL.bed",
                "DEL",
            )
            + load_bed_member(
                zf,
                "SEQC_CNV_raw_data/data/orthogonal_technologies/long_reads/result_BED/10x_Genomics/10x_Tumor.grt30kb.DUP.bed",
                "DUP",
            )
        ),
        "affy_array": load_affy_member(
            zf,
            "SEQC_CNV_raw_data/data/orthogonal_technologies/affy_array/HCC1395.segments.txt",
        ),
        "illumina_array": load_illumina_member(
            zf,
            "SEQC_CNV_raw_data/data/orthogonal_technologies/illumina_array/FDA_Cyto_wgc_bookmark_hg38.csv",
        ),
    }

rows = []
index = {}
for out_name, pred in pred_sets.items():
    pred_del = [x for x in pred if x[3] == "DEL"]
    pred_dup = [x for x in pred if x[3] == "DUP"]
    for truth_name, truth in truth_sets.items():
        truth_del = [x for x in truth if x[3] == "DEL"]
        truth_dup = [x for x in truth if x[3] == "DUP"]
        by_event = {
            "DEL": (pred_del, truth_del),
            "DUP": (pred_dup, truth_dup),
            "ALL": (pred, truth),
        }
        for event, (pred_ev, truth_ev) in by_event.items():
            m = score(pred_ev, truth_ev)
            row = {
                "output": out_name,
                "truth_set": truth_name,
                "event_type": event,
                "pred_events": len(pred_ev),
                "truth_events": len(truth_ev),
                **m,
            }
            rows.append(row)
            index[(out_name, truth_name, event)] = row

out_tsv.parent.mkdir(parents=True, exist_ok=True)
with out_tsv.open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(
        [
            "output",
            "truth_set",
            "event_type",
            "pred_events",
            "truth_events",
            "pred_bp",
            "truth_bp",
            "tp_bp",
            "precision_bp",
            "recall_bp",
            "f1_bp",
        ]
    )
    for r in rows:
        w.writerow(
            [
                r["output"],
                r["truth_set"],
                r["event_type"],
                r["pred_events"],
                r["truth_events"],
                r["pred_bp"],
                r["truth_bp"],
                r["tp_bp"],
                f"{r['precision_bp']:.6f}",
                f"{r['recall_bp']:.6f}",
                f"{r['f1_bp']:.6f}",
            ]
        )

print("[INFO] Benchmark metrics written to:", out_tsv)
for truth_name in truth_sets.keys():
    print(f"[INFO] {truth_name}")
    for event in ("DEL", "DUP", "ALL"):
        o = index[("old", truth_name, event)]
        n = index[("redesign", truth_name, event)]
        print(
            f"  {event}: old(P={o['precision_bp']:.4f},R={o['recall_bp']:.4f},F1={o['f1_bp']:.4f}) "
            f"new(P={n['precision_bp']:.4f},R={n['recall_bp']:.4f},F1={n['f1_bp']:.4f})"
        )

failures = []
for truth_name in truth_sets.keys():
    for event in compare_events:
        old = index[("old", truth_name, event)]
        new = index[("redesign", truth_name, event)]
        checks = [
            ("precision_bp", max_precision_drop),
            ("recall_bp", max_recall_drop),
            ("f1_bp", max_f1_drop),
        ]
        for metric, max_drop in checks:
            if new[metric] + max_drop < old[metric]:
                failures.append(
                    f"{truth_name}/{event}: redesign {metric}={new[metric]:.6f} "
                    f"is worse than old {metric}={old[metric]:.6f} by more than {max_drop:.6f}"
                )

if failures:
    err("[FAIL] Redesign benchmark regression beyond allowed thresholds.")
    for f in failures:
        err(f"  - {f}")
    sys.exit(1)

print(
    f"[OK] Redesign is not significantly worse than old for events: {','.join(compare_events)} "
    f"(max drops: precision={max_precision_drop}, recall={max_recall_drop}, f1={max_f1_drop})"
)
PY
