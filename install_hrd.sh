#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
prefix=""
tarball=""
force=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix|--tarball)
      [[ $# -ge 2 && -n "$2" && "$2" != --* ]] || { echo "Error: $1 requires a path" >&2; exit 1; }
      if [[ "$1" == --prefix ]]; then prefix="$2"; else tarball="$2"; fi
      shift 2 ;;
    --force) force=1; shift ;;
    -h|--help)
      echo "Usage: install_hrd.sh --prefix DIR [--tarball FILE] [--force]"
      echo "Install scarHRDcore into DIR/lib/R/library and CLI into DIR/bin/hrd-score."
      echo "Without --tarball, build the local pure-R source in a fresh scratch directory."
      echo "Existing package/launcher requires --force; symlink targets are refused."
      echo "No dependency downloads, system-wide writes, or automatic PATH modification."
      exit 0 ;;
    *) echo "Error: unknown argument: $1" >&2; exit 1 ;;
  esac
done
[[ -n "$prefix" ]] || { echo "Error: --prefix is required" >&2; exit 1; }
for cmd in R Rscript tar realpath sha256sum; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "Error: required command not found: $cmd" >&2; exit 1; }
done
prefix="$(realpath -m -- "$prefix")"
case "$prefix" in
  /|"${HOME:-/}"|"$script_dir"|"$script_dir/primary_testdata"|"$script_dir/primary_testdata/"*)
    echo "Error: choose a dedicated installation prefix, not a protected directory: $prefix" >&2; exit 1 ;;
esac
library="$(realpath -m -- "$prefix/lib/R/library")"
bin_dir="$(realpath -m -- "$prefix/bin")"
if [[ "$library" != "$prefix/"* || "$bin_dir" != "$prefix/"* ]]; then
  echo "Error: bin/library directories escape the prefix through a symlink" >&2; exit 1
fi
for target in "$library/scarHRDcore" "$bin_dir/hrd-score"; do
  if [[ -L "$target" ]]; then echo "Error: refusing symlink target: $target" >&2; exit 1; fi
  if [[ "$force" -eq 0 && -e "$target" ]]; then
    echo "Error: already exists: $target; use --force for an explicit upgrade" >&2; exit 1
  fi
done
if [[ -d "$bin_dir/hrd-score" ]]; then echo "Error: launcher target is a directory" >&2; exit 1; fi
if [[ -z "$tarball" ]]; then
  mkdir -p "${script_dir}/ephemeral_build_testdata"
  build_dir="$(mktemp -d "${script_dir}/ephemeral_build_testdata/hrd-build.XXXXXX")"
  "${script_dir}/build_hrd.sh" --outdir "$build_dir"
  artifacts=("$build_dir"/scarHRDcore_*.tar.gz)
  [[ ${#artifacts[@]} -eq 1 && -f "${artifacts[0]}" ]] || { echo "Error: expected one source tarball" >&2; exit 1; }
  tarball="${artifacts[0]}"
else
  tarball="$(realpath -e -- "$tarball")"
fi
if [[ -f "$tarball.sha256" ]]; then
  expected="$(awk 'NR == 1 {print $1}' "$tarball.sha256")"
  actual="$(sha256sum "$tarball" | awk '{print $1}')"
  if [[ ! "$expected" =~ ^[0-9a-f]{64}$ || "$actual" != "$expected" ]]; then
    echo "Error: tarball checksum mismatch: $tarball" >&2
    echo "Expected: $expected" >&2
    echo "Actual:   $actual" >&2
    printf 'Manual quarantine after inspection: mv -n -- %q %q\n' "$tarball" "$tarball.hash-mismatch" >&2
    exit 1
  fi
fi
# Check identity before R CMD INSTALL can replace a library entry. Only install
# trusted source archives: normal R installation is not a sandbox for R code.
tar -xOf "$tarball" scarHRDcore/DESCRIPTION | Rscript --vanilla -e '
  meta <- read.dcf(file("stdin"))
  stopifnot(nrow(meta) == 1L, meta[1L, "Package"] == "scarHRDcore",
    meta[1L, "NeedsCompilation"] == "no")
'
mkdir -p "$library" "$bin_dir"
R CMD INSTALL --library="$library" "$tarball"
Rscript --vanilla - "$library" "$bin_dir" "$force" <<'RS'
args <- commandArgs(TRUE)
.libPaths(c(args[[1L]], .libPaths()))
library(scarHRDcore, lib.loc = args[[1L]])
stopifnot(identical(normalizePath(getNamespaceInfo(asNamespace("scarHRDcore"), "path")),
    normalizePath(file.path(args[[1L]], "scarHRDcore"))))
scarHRDcore::hrd_install_cli(args[[2L]], overwrite = identical(args[[3L]], "1"))
RS
"$bin_dir/hrd-score" --version
echo "[OK] Package library: $library"
echo "[OK] CLI: $bin_dir/hrd-score"
echo "[INFO] Add $bin_dir to PATH if desired."
echo "[INFO] For the checkout/pipeline wrapper, set SCARHRD_R_LIB=$library"
