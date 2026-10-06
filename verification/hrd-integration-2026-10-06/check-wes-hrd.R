#!/usr/bin/env Rscript
# Read-only comparison on the pinned historical WES final segment table.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: check-wes-hrd.R REPO SEGMENTS.tsv")
root <- normalizePath(args[1L], mustWork = TRUE)
input <- normalizePath(args[2L], mustWork = TRUE)
scratch <- normalizePath(file.path(root, "ephemeral_build_testdata"), mustWork = TRUE)
if (!startsWith(input, paste0(scratch, "/")) || dir.exists(input)) {
    stop("this pinned evidence check only accepts cached files inside ephemeral_build_testdata")
}
before <- unname(tools::md5sum(input))
if (!identical(before, "3cc8d0defca07d58ef20aa4e45b5596b")) {
    stop("WES input hash mismatch: expected 3cc8d0defca07d58ef20aa4e45b5596b, actual ",
        before, ", path ", input, "; not repairing input. After investigating, manually quarantine: mv -n -- ",
        shQuote(input), " ", shQuote(paste0(input, ".hash-mismatch")))
}
hrd <- new.env()
sys.source(file.path(root, "src/hrd/hrd.R"), envir = hrd)
oracle <- new.env()
fixture <- file.path(root, "tests/fixtures/scarhrd-upstream")
for (path in list.files(fixture, pattern = "[.]R$", full.names = TRUE)) sys.source(path, envir = oracle)
load(file.path(fixture, "sysdata.rda"), envir = oracle)
x <- read.delim(input)
stopifnot(nrow(x) == 380L)
result <- hrd$hrd_score(hrd$hrd_from_sequenza(x, "tumor_vs_normal"), "hg38")
internal <- data.frame(sample = "tumor_vs_normal", chrom = x$chromosome,
    start = x$start.pos, end = x$end.pos, probes = 1, total = x$CNt,
    major = x$A, minor = x$B, ploidy = 3.2, fraction = 1)
internal <- oracle$preprocess.hrd(internal)
expected <- c(unname(oracle$calc.hrd(internal, sizelimit1 = 15e6)),
    unname(oracle$calc.ai_new(internal, oracle$chrominfo_grch38)[, 1L]),
    unname(oracle$calc.lst(internal, oracle$chrominfo_grch38)))
actual <- unlist(result[, c("HRD_LOH", "TAI", "LST")], use.names = FALSE)
stopifnot(identical(as.numeric(actual), as.numeric(expected)),
    identical(as.numeric(actual), c(33, 30, 25)), result$HRD_sum == 88,
    result$n_autosomal_segments == 376L, result$n_excluded_sex_segments == 4L,
    identical(before, unname(tools::md5sum(input))))
cat("PASS pinned historical WES segments: 380 rows, 376 autosomal, 4 sex excluded\n")
cat("PASS independent upstream-internal LOH/TAI/LST:", paste(expected, collapse = "/"), "sum 88\n")
cat("Input:", input, "\nMD5:", before, "\n")
print(result)
cat("Scope: existing segments only; no new CNV fit, WES preprocessing, container or clinical validation\n")
print(sessionInfo())
