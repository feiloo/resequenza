#!/usr/bin/env Rscript
# Read-only cached-WES comparison through an installed package and executable.
local({
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("usage: check-wes-hrd.R SEGMENTS.tsv R_LIBRARY HRD_CLI")
input <- normalizePath(args[1L], mustWork = TRUE)
lib <- normalizePath(args[2L], mustWork = TRUE)
cli <- normalizePath(args[3L], mustWork = TRUE)
before <- unname(tools::md5sum(input))
if (!identical(before, "3cc8d0defca07d58ef20aa4e45b5596b")) {
    stop("WES input hash mismatch: expected 3cc8d0defca07d58ef20aa4e45b5596b, actual ",
        before, ", path ", input, "; not repairing input. After investigating, manually quarantine: mv -n -- ",
        shQuote(input), " ", shQuote(paste0(input, ".hash-mismatch")))
}
library(scarHRDcore, lib.loc = lib)
fixture <- system.file("tests", "fixtures", "scarhrd-upstream", package = "scarHRDcore", lib.loc = lib)
stopifnot(nzchar(fixture)) # --install-tests is required for this check, not runtime.
hashes <- utils::read.table(file.path(fixture, "MD5SUMS"), colClasses = "character")
stopifnot(identical(unname(tools::md5sum(file.path(fixture, hashes[[2L]]))), hashes[[1L]]))
oracle <- new.env(parent = baseenv())
oracle$setNames <- stats::setNames
for (path in list.files(fixture, pattern = "[.]R$", full.names = TRUE)) sys.source(path, envir = oracle)
load(file.path(fixture, "sysdata.rda"), envir = oracle)
x <- utils::read.delim(input)
stopifnot(nrow(x) == 380L)
result <- scarHRDcore::hrd_score(scarHRDcore::hrd_from_sequenza(x, "tumor_vs_normal"), "hg38")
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
    result$n_autosomal_segments == 376L, result$n_excluded_sex_segments == 4L)
out <- tempfile("installed-wes-hrd-", fileext = ".tsv")
on.exit(unlink(out), add = TRUE)
cli_args <- c("--input", input, "--format", "sequenza", "--sample-id", "tumor_vs_normal",
    "--assembly", "hg38", "--output", out)
stopifnot(system2(cli, shQuote(cli_args)) == 0L)
text_fields <- names(result)[vapply(result, is.character, logical(1L))]
cli_result <- utils::read.delim(out,
    colClasses = stats::setNames(rep("character", length(text_fields)), text_fields))
stopifnot(isTRUE(all.equal(cli_result[, names(result)], result, check.attributes = FALSE)),
    cli_result$input_md5 == before,
    cli_result$engine_md5 == "365f400c17490f2b365f28478e55b53b",
    cli_result$package_version == as.character(getNamespaceVersion("scarHRDcore")),
    identical(before, unname(tools::md5sum(input))))
cat("PASS installed R API and external CLI equal upstream-internal LOH/TAI/LST:",
    paste(expected, collapse = "/"), "sum 88\n")
cat("PASS pinned historical WES segments: 380 rows, 376 autosomal, 4 sex excluded\n")
cat("Input:", input, "\nMD5:", before, "\n")
print(cli_result)
cat("Scope: existing segments only; no new CNV fit, preprocessing, container or clinical validation\n")
print(utils::sessionInfo())
})
