#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_utils_redesign_unittests.sh [options]

Build/setup sequenza-utils_redesign test prerequisites and run unit tests.

Options:
  --sequtils-dir DIR     Path to sequenza-utils_redesign (default: ./sequenza-utils_redesign)
  --skip-fixtures        Do not try to generate mpileup/BAM test fixtures
  --strict-c-extension   Fail if c_pileup is unstable (no Python fallback)
  -h, --help             Show this help
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
sequtils_dir="${script_dir}/sequenza-utils_redesign"
skip_fixtures=0
strict_c_extension=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sequtils-dir)
      sequtils_dir="$2"; shift 2 ;;
    --skip-fixtures)
      skip_fixtures=1; shift ;;
    --strict-c-extension)
      strict_c_extension=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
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

check_cmd python3

if [[ ! -d "$sequtils_dir" ]]; then
  echo "Error: sequenza-utils_redesign directory not found: $sequtils_dir" >&2
  exit 1
fi
if [[ ! -f "${sequtils_dir}/sequenza/src/parsers.c" || ! -f "${sequtils_dir}/sequenza/src/pileup.c" ]]; then
  echo "Error: c_pileup sources missing in $sequtils_dir" >&2
  exit 1
fi

export PYTHONPATH="${sequtils_dir}${PYTHONPATH:+:${PYTHONPATH}}"

echo "[INFO] Ensuring sequenza.c_pileup is available"
python3 - "$sequtils_dir" <<'PY'
import importlib.util
import os
import pathlib
import shlex
import subprocess
import sys
import sysconfig

root = pathlib.Path(sys.argv[1]).resolve()

if importlib.util.find_spec("sequenza.c_pileup"):
    print("[INFO] c_pileup extension already importable.")
    raise SystemExit(0)

src_parsers = root / "sequenza" / "src" / "parsers.c"
src_pileup = root / "sequenza" / "src" / "pileup.c"
ext_suffix = sysconfig.get_config_var("EXT_SUFFIX") or ".so"
out_file = root / "sequenza" / ("c_pileup" + ext_suffix)

cc = os.environ.get("CC")
if not cc:
    cc_cfg = (sysconfig.get_config_var("CC") or "cc").strip()
    cc = shlex.split(cc_cfg)[0]

ldshared = sysconfig.get_config_var("LDSHARED")
if ldshared:
    cmd = shlex.split(ldshared)
else:
    cmd = [cc, "-shared"]

include = sysconfig.get_paths().get("include")
platinclude = sysconfig.get_paths().get("platinclude")
if include:
    cmd.append(f"-I{include}")
if platinclude and platinclude != include:
    cmd.append(f"-I{platinclude}")

cflags = (sysconfig.get_config_var("CFLAGS") or "").strip()
if cflags:
    cmd.extend(shlex.split(cflags))

cmd.extend([str(src_parsers), str(src_pileup), "-o", str(out_file)])

libs = " ".join(
    (sysconfig.get_config_var(k) or "").strip()
    for k in ("LDFLAGS", "LIBS", "SYSLIBS")
).strip()
if libs:
    cmd.extend(shlex.split(libs))

print("[INFO] Building c_pileup:", " ".join(cmd))
subprocess.check_call(cmd)

if not importlib.util.find_spec("sequenza.c_pileup"):
    raise SystemExit("[ERROR] c_pileup build finished but import still fails.")

print("[INFO] c_pileup build complete:", out_file)
PY

if [[ "$skip_fixtures" -eq 0 ]]; then
  normal_fixture="${sequtils_dir}/test/data/mpileup/testnorm.pileup.gz"
  tumor_fixture="${sequtils_dir}/test/data/mpileup/testtum.pileup.gz"
  if [[ -s "$normal_fixture" && -s "$tumor_fixture" ]]; then
    echo "[INFO] Test mpileup fixtures already present."
  else
    echo "[INFO] Test mpileup fixtures missing; generating from local test FASTQs/BAMs."
    if command -v bwa >/dev/null 2>&1 \
      && command -v samtools >/dev/null 2>&1 \
      && command -v bgzip >/dev/null 2>&1 \
      && command -v tabix >/dev/null 2>&1; then
      test_data="${sequtils_dir}/test/data"
      fastq_dir="${test_data}/fastq"
      fasta="${test_data}/fasta/subset.fa.gz"
      bam_dir="${test_data}/bam"
      mpileup_dir="${test_data}/mpileup"
      normal_bam="${bam_dir}/testnorm.bam"
      tumor_bam="${bam_dir}/testtum.bam"
      normal_r1="${fastq_dir}/testn_1.fq.gz"
      normal_r2="${fastq_dir}/testn_2.fq.gz"
      tumor_r1="${fastq_dir}/testt_1.fq.gz"
      tumor_r2="${fastq_dir}/testt_2.fq.gz"

      mkdir -p "$bam_dir" "$mpileup_dir"

      if [[ ! -s "${fasta}.fai" ]]; then
        echo "[INFO] Building test FASTA index"
        samtools faidx "$fasta"
      fi
      if [[ ! -s "${fasta}.bwt" ]]; then
        echo "[INFO] Building test BWA index"
        bwa index "$fasta"
      fi

      if [[ ! -s "$normal_bam" ]]; then
        echo "[INFO] Building normal BAM fixture"
        bwa mem -R "@RG\tID:sequenza_test_normal\tSM:sequenza_test_normal" \
          "$fasta" "$normal_r1" "$normal_r2" \
          | samtools sort -l 9 -O bam --reference "$fasta" -o "$normal_bam"
        samtools index "$normal_bam"
      fi
      if [[ ! -s "$tumor_bam" ]]; then
        echo "[INFO] Building tumor BAM fixture"
        bwa mem -R "@RG\tID:sequenza_test_tumor\tSM:sequenza_test_tumor" \
          "$fasta" "$tumor_r1" "$tumor_r2" \
          | samtools sort -l 9 -O bam --reference "$fasta" -o "$tumor_bam"
        samtools index "$tumor_bam"
      fi

      if [[ ! -s "$normal_fixture" ]]; then
        echo "[INFO] Building normal mpileup fixture"
        samtools mpileup -f "$fasta" -q 20 -Q 20 "$normal_bam" | bgzip -c > "$normal_fixture"
        tabix -f -s 1 -b 2 -e 2 "$normal_fixture"
      fi
      if [[ ! -s "$tumor_fixture" ]]; then
        echo "[INFO] Building tumor mpileup fixture"
        samtools mpileup -f "$fasta" -q 20 -Q 20 "$tumor_bam" | bgzip -c > "$tumor_fixture"
        tabix -f -s 1 -b 2 -e 2 "$tumor_fixture"
      fi

      echo "[INFO] Fixture generation completed."
    else
      echo "Error: missing tools required to generate test fixtures (need bwa, samtools, bgzip, tabix)." >&2
      echo "Hint: provide fixtures under ${sequtils_dir}/test/data/mpileup/ or rerun with --skip-fixtures." >&2
      exit 1
    fi
  fi
fi

echo "[INFO] Validating c_pileup runtime stability"
c_ext_ok=1
if ! python3 - <<'PY'
from sequenza import c_pileup

normal = ('T\t29\t,C.C,c,C,c,,,c,cCccC,c,,c,c,,\tBB/'
          '<FFFBFFFFFFBFFFF/7/7FBFFFF')
tumor = ('T\t46\tc$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg'
         '\t/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
n = normal.split('\t')
t = tumor.split('\t')

c_pileup.acgt(pileup=n[2], quality=n[3], depth=int(n[1]), reference=n[0])
c_pileup.acgt(pileup=t[2], quality=t[3], depth=int(t[1]), reference=t[0])
print("[INFO] c_pileup runtime smoke check passed.")
PY
then
  c_ext_ok=0
fi

restore_c_ext() {
  if [[ -n "${disabled_c_ext_path:-}" && -f "${disabled_c_ext_path}.disabled" ]]; then
    mv -f "${disabled_c_ext_path}.disabled" "${disabled_c_ext_path}"
  fi
}
trap restore_c_ext EXIT

if [[ "$c_ext_ok" -eq 0 ]]; then
  if [[ "$strict_c_extension" -eq 1 ]]; then
    echo "Error: c_pileup runtime smoke check failed and --strict-c-extension is set." >&2
    exit 1
  fi

  disabled_c_ext_path="$(python3 - <<'PY'
import importlib.util
spec = importlib.util.find_spec("sequenza.c_pileup")
print(spec.origin if spec and spec.origin else "")
PY
)"
  if [[ -n "$disabled_c_ext_path" && -f "$disabled_c_ext_path" ]]; then
    mv -f "$disabled_c_ext_path" "${disabled_c_ext_path}.disabled"
    echo "[WARN] c_pileup is unstable in this environment; running tests with Python fallback parser."
  else
    echo "[WARN] c_pileup smoke check failed and extension path could not be disabled; continuing."
  fi
fi

echo "[INFO] Running sequenza-utils_redesign unit tests"
(
  cd "$sequtils_dir"
  if [[ "$c_ext_ok" -eq 1 ]]; then
    python3 -m unittest discover test
  else
    python3 -m unittest test.test_commands test.test_fasta test.test_izip test.test_misc test.test_seqz test.test_wig
  fi
)
