#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -gt 0 ]]; then
  if [[ $# -eq 1 && "$1" == --help ]]; then
    echo "Usage: run_hrd_tests.sh"
    echo "Offline pure-R package check, installed upstream/CLI tests, installer and pipeline gates."
    echo "Small fresh artifacts/logs are retained in /tmp/scarhrd-package.XXXXXX. No CNV fitting."
    exit 0
  fi
  echo "Error: see --help; this test runner takes no arguments" >&2
  exit 1
fi
for cmd in R Rscript python3 sha256sum realpath tar; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "Error: HRD tests require $cmd" >&2
    exit 1
  fi
done
(
  cd "${script_dir}/src/hrd/tests/fixtures/scarhrd-upstream"
  sha256sum --check --quiet SHA256SUMS
)
# Exercise the distributed artifact outside the checkout. Keep the small logs
# for diagnosis; never reuse or silently rebuild an existing cached artifact.
work="$(mktemp -d /tmp/scarhrd-package.XXXXXX)"
echo "[INFO] Isolated package test work: $work"
trap 'echo "[ERROR] HRD tests failed; artifacts/logs retained at $work" >&2' ERR
df -h "$work" "$script_dir"
mkdir -p "$work/check" "$work/library"
export R_LIBS_USER="$work/library" R_LIBS="$work/library" R_LIBS_SITE=""
unset SCARHRD_R_LIB
"${script_dir}/build_hrd.sh" --outdir "$work/dist" 2>&1 | tee "$work/build.log"
artifacts=("$work"/dist/scarHRDcore_*.tar.gz)
[[ ${#artifacts[@]} -eq 1 && -f "${artifacts[0]}" ]]
tarball="${artifacts[0]}"
(
  cd "$work/check"
  R CMD check --no-manual "$tarball"
) 2>&1 | tee "$work/check.log"
# R CMD check may exit zero with warnings/notes; this suite requires a clean check.
check_log="$work/check/scarHRDcore.Rcheck/00check.log"
if ! grep -qx 'Status: OK' "$check_log"; then
  echo "Error: R CMD check was not clean; see $check_log" >&2
  exit 1
fi
R CMD INSTALL --install-tests --library="$work/library" "$tarball" 2>&1 | tee "$work/install.log"
fixtures="$work/library/scarHRDcore/tests/fixtures/scarhrd-upstream"
(
  cd "$work"
  R_DEFAULT_PACKAGES=base Rscript --vanilla "$work/library/scarHRDcore/tests/scoring.R" "$fixtures"
  R_DEFAULT_PACKAGES=base Rscript --vanilla "$work/library/scarHRDcore/tests/interface.R"
  R_DEFAULT_PACKAGES=base Rscript --vanilla -e 'scarHRDcore::hrd_install_cli(commandArgs(TRUE)[1L])' "$work/bin"
) 2>&1 | tee "$work/installed-r.log"
cp "${script_dir}/tests/test-hrd-cli.py" "$work/test-hrd-cli.py"
export SCARHRD_TEST_RUNNER="$work/bin/hrd-score" SCARHRD_TEST_FIXTURES="$fixtures"
(
  cd "$work"
  python3 "$work/test-hrd-cli.py"
) 2>&1 | tee "$work/installed-cli.log"
SCARHRD_TEST_TARBALL="$tarball" python3 "${script_dir}/tests/test-hrd-install.py" 2>&1 | tee "$work/installer-tests.log"
# Also retain compatibility and production prefit gate coverage in the checkout.
SCARHRD_R_LIB="$work/library" SCARHRD_TEST_RUNNER="${script_dir}/run_hrd.sh" \
  python3 "$work/test-hrd-cli.py" 2>&1 | tee "$work/checkout-cli.log"
python3 "${script_dir}/tests/test-hrd-pipeline.py" 2>&1 | tee "$work/pipeline-gates.log"
python3 "${script_dir}/tests/test-hrd-conda.py" 2>&1 | tee "$work/conda-build-guards.log"
du -sh "$work"
echo "[OK] HRD package, installed CLI, upstream parity, installer and pipeline gates passed."
echo "[INFO] Artifacts/logs: $work"
