#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage:
  run_sequenza_utils_redesign_unittests.sh [options]

Build/setup sequenza-utils_redesign test prerequisites and run unit tests.

Options:
  --sequtils-dir DIR     Path to sequenza-utils_redesign (default: ./sequenza-utils_redesign)
  --testdata-cache DIR   Cache dir for generated unit-test fixtures
                         (default: ./ephemeral_build_testdata/sequenza_utils_redesign_testdata)
  --skip-fixtures        Do not try to generate mpileup/BAM test fixtures
  -h, --help             Show this help
USAGE
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
sequtils_dir="${script_dir}/sequenza-utils_redesign"
testdata_cache="${script_dir}/ephemeral_build_testdata/sequenza_utils_redesign_testdata"
skip_fixtures=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sequtils-dir)
      sequtils_dir="$2"; shift 2 ;;
    --testdata-cache)
      testdata_cache="$2"; shift 2 ;;
    --skip-fixtures)
      skip_fixtures=1; shift ;;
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
if [[ ! -f "${sequtils_dir}/sequenza/src/parsers.cpp" || ! -f "${sequtils_dir}/sequenza/src/pileup.cpp" ]]; then
  echo "Error: c_pileup sources missing in $sequtils_dir" >&2
  exit 1
fi

export PYTHONPATH="${sequtils_dir}${PYTHONPATH:+:${PYTHONPATH}}"
if [[ "$testdata_cache" != /* ]]; then
  testdata_cache="$PWD/$testdata_cache"
fi
mkdir -p "$testdata_cache"
export SEQUENZA_UTILS_TESTDATA_DIR="$testdata_cache"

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

src_parsers = root / "sequenza" / "src" / "parsers.cpp"
src_pileup = root / "sequenza" / "src" / "pileup.cpp"
ext_suffix = sysconfig.get_config_var("EXT_SUFFIX") or ".so"
out_file = root / "sequenza" / ("c_pileup" + ext_suffix)

cc = os.environ.get("CXX")
if not cc:
    cc_cfg = (sysconfig.get_config_var("CXX") or "c++").strip()
    cc = shlex.split(cc_cfg)[0]

ldshared = sysconfig.get_config_var("LDCXXSHARED")
if not ldshared:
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

cflags = (sysconfig.get_config_var("CXXFLAGS") or "").strip()
if not cflags:
    cflags = (sysconfig.get_config_var("CFLAGS") or "").strip()
if cflags:
    cmd.extend(shlex.split(cflags))
if "-fPIC" not in cmd:
    cmd.append("-fPIC")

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
  normal_fixture="${SEQUENZA_UTILS_TESTDATA_DIR}/mpileup/testnorm.pileup.gz"
  tumor_fixture="${SEQUENZA_UTILS_TESTDATA_DIR}/mpileup/testtum.pileup.gz"
  if [[ -s "$normal_fixture" && -s "$tumor_fixture" ]]; then
    echo "[INFO] Test mpileup fixtures already present in cache: $SEQUENZA_UTILS_TESTDATA_DIR"
  else
    echo "[INFO] Test fixtures missing; bootstrapping cached fixtures into: $SEQUENZA_UTILS_TESTDATA_DIR"
    python3 - "$sequtils_dir" "$SEQUENZA_UTILS_TESTDATA_DIR" <<'PY'
import os
import sys

sequtils_dir = os.path.abspath(sys.argv[1])
cache_dir = os.path.abspath(sys.argv[2])
os.environ["SEQUENZA_UTILS_TESTDATA_DIR"] = cache_dir
sys.path.insert(0, sequtils_dir)

import test  # noqa: E402

test.ensure_test_data_cache()
normal = test.file_required_for_tests("mpileup", "testnorm.pileup.gz")
tumor = test.file_required_for_tests("mpileup", "testtum.pileup.gz")
missing = [p for p in (normal, tumor) if not (os.path.isfile(p) and os.path.getsize(p) > 0)]
if missing:
    raise SystemExit(
        "[ERROR] Fixture bootstrap incomplete. Missing: %s" % ", ".join(missing)
    )
print("[INFO] Fixture bootstrap completed.")
PY
  fi
fi

echo "[INFO] Validating c_pileup runtime stability"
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
  echo "Error: c_pileup runtime smoke check failed." >&2
  exit 1
fi

echo "[INFO] Running sequenza-utils_redesign unit tests"
(
  cd "$sequtils_dir"
  python3 -m unittest \
    test.test_commands \
    test.test_fasta \
    test.test_izip \
    test.test_misc \
    test.test_pileup \
    test.test_seqz
)
