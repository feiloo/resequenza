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
check_cmd pkg-config
if ! pkg-config --exists htslib; then
  echo "Error: HTSlib development files not found (pkg-config htslib failed)" >&2
  exit 1
fi

if [[ ! -d "$sequtils_dir" ]]; then
  echo "Error: sequenza-utils_redesign directory not found: $sequtils_dir" >&2
  exit 1
fi
if [[ ! -f "${sequtils_dir}/setup.py" || ! -f "${sequtils_dir}/sequenza_core/src/parsers.cpp" || ! -f "${sequtils_dir}/sequenza_core/src/core.cpp" || ! -f "${sequtils_dir}/bindings/python/c_pileup.cpp" || ! -f "${sequtils_dir}/bindings/python/c_seqz.cpp" ]]; then
  echo "Error: native extension sources missing in $sequtils_dir" >&2
  exit 1
fi

export PYTHONPATH="${sequtils_dir}${PYTHONPATH:+:${PYTHONPATH}}"
if [[ "$testdata_cache" != /* ]]; then
  testdata_cache="$PWD/$testdata_cache"
fi
mkdir -p "$testdata_cache"
export SEQUENZA_UTILS_TESTDATA_DIR="$testdata_cache"

echo "[INFO] Ensuring sequenza native extensions are available"
python3 - "$sequtils_dir" <<'PY'
import importlib.util
import pathlib
import subprocess
import sys

root = pathlib.Path(sys.argv[1]).resolve()
required = ("sequenza.c_pileup", "sequenza.c_seqz")
missing = [name for name in required if importlib.util.find_spec(name) is None]
if not missing:
    print("[INFO] Native extensions already importable.")
    raise SystemExit(0)

cmd = [sys.executable, "setup.py", "build_ext", "--inplace", "--force"]
print("[INFO] Building native extensions:", " ".join(cmd))
subprocess.check_call(cmd, cwd=str(root))

still_missing = [name for name in required if importlib.util.find_spec(name) is None]
if still_missing:
    raise SystemExit(
        "[ERROR] Native extension build finished but imports still fail: %s"
        % ", ".join(still_missing)
    )

print("[INFO] Native extension build complete.")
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

echo "[INFO] Validating native runtime stability"
if ! python3 - <<'PY'
from sequenza import c_pileup, c_seqz

normal = ('T\t29\t,C.C,c,C,c,,,c,cCccC,c,,c,c,,\tBB/'
          '<FFFBFFFFFFBFFFF/7/7FBFFFF')
tumor = ('T\t46\tc$ccc,cCcc.cc,cGcC.Ccc,c,C.CC,.CcC.ccc,Cc,ccccg'
         '\t/FFFFFgBF/FF/F/F<//FF/FFk</BF/<F/BF/FFB/FBFF</')
n = normal.split('\t')
t = tumor.split('\t')

c_pileup.acgt(pileup=n[2], quality=n[3], depth=int(n[1]), reference=n[0])
c_pileup.acgt(pileup=t[2], quality=t[3], depth=int(t[1]), reference=t[0])
c_seqz.do_seqz(
    ((n[0], int(n[1]), n[2], n[3]),
     (t[0], int(t[1]), t[2], t[3]),
     50)
)
print("[INFO] Native runtime smoke check passed.")
PY
then
  echo "Error: native runtime smoke check failed." >&2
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
