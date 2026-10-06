#!/usr/bin/env bash
set -euo pipefail
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
outdir=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --outdir)
      [[ $# -ge 2 && -n "$2" && "$2" != --* ]] || { echo "Error: --outdir requires a path" >&2; exit 1; }
      outdir="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: build_hrd.sh [--outdir DIR]"
      echo "Build a pure-R source tarball plus SHA-256; no downloads or compiler."
      echo "Default: a fresh ephemeral_build_testdata/hrd-build.XXXXXX directory."
      echo "Existing artifact paths are never overwritten."
      exit 0 ;;
    *) echo "Error: unknown argument: $1" >&2; exit 1 ;;
  esac
done
for cmd in R Rscript sha256sum; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "Error: required command not found: $cmd" >&2; exit 1; }
done
source_dir="${script_dir}/src/hrd"
version="$(Rscript --vanilla - "$source_dir" <<'RS'
root <- commandArgs(TRUE)[[1L]]
meta <- read.dcf(file.path(root, "DESCRIPTION"))
stopifnot(meta[1L, "Package"] == "scarHRDcore", meta[1L, "NeedsCompilation"] == "no")
e <- new.env(parent = baseenv())
sys.source(file.path(root, "R/provenance.R"), envir = e)
actual <- unname(tools::md5sum(file.path(root, "R/hrd.R")))
if (!identical(actual, e$.hrd_engine_md5)) stop("scoring source fingerprint mismatch: expected ",
    e$.hrd_engine_md5, ", actual ", actual, ". Review the change and update version/provenance explicitly.")
cat(meta[1L, "Version"])
RS
)"
[[ "$version" =~ ^[0-9]+([.-][0-9]+)*$ ]] || { echo "Error: invalid package version" >&2; exit 1; }
if [[ -z "$outdir" ]]; then
  mkdir -p "${script_dir}/ephemeral_build_testdata"
  outdir="$(mktemp -d "${script_dir}/ephemeral_build_testdata/hrd-build.XXXXXX")"
else
  mkdir -p "$outdir"
fi
outdir="$(cd "$outdir" && pwd -P)"
tarball="scarHRDcore_${version}.tar.gz"
for path in "$outdir/$tarball" "$outdir/$tarball.sha256"; do
  if [[ -e "$path" || -L "$path" ]]; then
    echo "Error: refusing to overwrite existing artifact: $path; choose a fresh --outdir" >&2
    exit 1
  fi
done
(
  cd "$outdir"
  R CMD build "$source_dir"
  sha256sum "$tarball" > "$tarball.sha256"
)
echo "[OK] Built: $outdir/$tarball"
