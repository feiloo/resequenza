#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Use a writable user library for R packages.
export R_LIBS_USER="${R_LIBS_USER:-$HOME/.R/library}"
mkdir -p "$R_LIBS_USER"

need_cmd() {
  command -v "$1" >/dev/null 2>&1
}

as_root() {
  if [[ "${EUID:-$(id -u)}" -eq 0 ]]; then
    "$@"
  elif need_cmd sudo; then
    sudo "$@"
  else
    echo "Error: root privileges are required for system package install, and sudo is not available." >&2
    exit 1
  fi
}

install_system_deps() {
  if need_cmd dnf; then
    as_root dnf install -y \
      bwa samtools htslib htslib-tools \
      python3 python3-pip python3-setuptools python3-devel \
      R R-devel \
      gcc gcc-c++ make cmake \
      diffutils git which findutils patch tar gzip xz bzip2 \
      zlib-ng-compat-devel bzip2-devel xz-devel \
      libuv-devel \
      libcurl-devel openssl-devel libxml2-devel \
      ca-certificates curl pkgconf-pkg-config
  elif need_cmd apt-get; then
    as_root apt-get update
    as_root apt-get install -y \
      bwa samtools tabix \
      python3 python3-pip python3-setuptools python3-dev \
      r-base r-base-dev \
      build-essential cmake \
      diffutils git which findutils patch tar gzip xz-utils bzip2 \
      zlib1g-dev libbz2-dev liblzma-dev \
      libuv1-dev \
      libcurl4-openssl-dev libssl-dev libxml2-dev \
      ca-certificates curl pkg-config
  elif need_cmd zypper; then
    as_root zypper --gpg-auto-import-keys refresh
    as_root zypper -n install --no-recommends \
      bwa samtools tabix \
      python3 python3-pip python3-setuptools python3-devel \
      R-base R-base-devel \
      gcc gcc-c++ make cmake \
      diffutils git-core which findutils patch tar gzip xz bzip2 \
      zlib-devel libbz2-devel xz-devel \
      libuv-devel \
      libcurl-devel libopenssl-devel libxml2-devel \
      ca-certificates curl pkg-config
  else
    echo "Error: supported package manager not found (dnf/apt-get/zypper)." >&2
    exit 1
  fi
}

install_r_packages() {
  Rscript - <<'RS'
repos <- c(CRAN = "https://cloud.r-project.org")
lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)

required <- c(
  "Rcpp", "RcppArmadillo", "RcppProgress",
  "stringr", "dplyr", "tibble", "readr", "pbapply",
  "squash", "iotools", "ks", "Runuran", "digest",
  "testthat", "knitr", "rmarkdown", "rmdformats"
)

missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = repos, lib = lib, Ncpus = max(1L, parallel::detectCores() - 1L))
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = repos, lib = lib, Ncpus = max(1L, parallel::detectCores() - 1L))
}

bioc_required <- c("BiocGenerics", "S4Vectors", "IRanges", "GenomicRanges")
bioc_missing <- bioc_required[!vapply(bioc_required, requireNamespace, logical(1), quietly = TRUE)]
if (length(bioc_missing)) {
  BiocManager::install(
    bioc_missing,
    ask = FALSE,
    update = FALSE,
    lib = lib,
    Ncpus = max(1L, parallel::detectCores() - 1L)
  )
}

# seqminer was archived from CRAN (2026-01-29), install from archive if missing.
if (!requireNamespace("seqminer", quietly = TRUE)) {
  install.packages(
    "https://cran.r-project.org/src/contrib/Archive/seqminer/seqminer_9.7.tar.gz",
    repos = NULL,
    type = "source",
    lib = lib
  )
}
RS
}

install_copynumber_r_pkg() {
  if [[ -d "$script_dir/copynumber" ]]; then
    R CMD INSTALL --library="$R_LIBS_USER" "$script_dir/copynumber"
  else
    echo "Warning: local copynumber source not found at $script_dir/copynumber; skipping local install." >&2
  fi
}

install_sequenza_r_pkg() {
  if [[ -d "$script_dir/sequenza" ]]; then
    R CMD INSTALL --library="$R_LIBS_USER" "$script_dir/sequenza"
  else
    echo "Warning: local sequenza source not found at $script_dir/sequenza; skipping local install." >&2
  fi
}

install_sequenza_utils_cli() {
  if ! need_cmd sequenza-utils && [[ -d "$script_dir/sequenza-utils" ]]; then
    pip3 install --user "$script_dir/sequenza-utils"
  fi
}

verify() {
  echo "== Command checks =="
  for c in bwa samtools tabix bgzip python3 Rscript; do
    printf "%s: " "$c"
    command -v "$c" || echo "MISSING"
  done

  echo "== R package checks =="
  Rscript - <<'RS'
pkgs <- c(
  "copynumber", "sequenza", "seqminer", "Rcpp", "RcppArmadillo", "RcppProgress",
  "stringr", "dplyr", "tibble", "readr", "pbapply",
  "squash", "iotools", "ks", "Runuran", "digest",
  "BiocGenerics", "S4Vectors", "IRanges", "GenomicRanges"
)
for (p in pkgs) {
  cat(sprintf("%s: %s\n", p, ifelse(requireNamespace(p, quietly = TRUE), "OK", "MISSING")))
}
cat(sprintf("R_LIBS_USER=%s\n", Sys.getenv("R_LIBS_USER")))
RS
}

main() {
  install_system_deps
  install_r_packages
  install_copynumber_r_pkg
  install_sequenza_r_pkg
  install_sequenza_utils_cli
  verify

  cat <<MSG

Done.
Use this when running the pipeline so R can find user-installed packages:
  export R_LIBS_USER="$R_LIBS_USER"

Then run (without the trailing comma):
  ./run_sequenza_cnv.sh \
    --tumor-r1 primary_testdata/seqc_wes_data/WES_EA_T_1_R1.fastq.gz \
    --tumor-r2 primary_testdata/seqc_wes_data/WES_EA_T_1_R2.fastq.gz \
    --normal-r1 primary_testdata/seqc_wes_data/WES_EA_N_1_R1.fastq.gz \
    --normal-r2 primary_testdata/seqc_wes_data/WES_EA_N_1_R2.fastq.gz \
    --reference primary_testdata/reference/Homo_sapiens_assembly38.fasta \
    --threads 20 --no-systemd-limit
MSG
}

main "$@"
