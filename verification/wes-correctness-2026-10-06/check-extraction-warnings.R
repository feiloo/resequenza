args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript check-extraction-warnings.R R_LIBRARY RUN_DIR")
.libPaths(c(normalizePath(args[[1]]), .libPaths()))
library(sequenza)
stopifnot(normalizePath(find.package("sequenza")) ==
    normalizePath(file.path(args[[1]], "sequenza")))
run <- normalizePath(args[[2]])
messages <- character()
x <- withCallingHandlers(
    sequenza.extract(file.path(run, "seqz", "tumor_vs_normal.small.seqz"),
        assembly = "hg38", verbose = FALSE),
    warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
counts <- as.data.frame(table(messages), stringsAsFactors = FALSE)
write.table(counts, file.path(dirname(run), "extraction-warnings.tsv"),
    sep = "\t", quote = TRUE, row.names = FALSE)
print(counts)
if (length(messages) &&
    !all(messages == "Selecting bandwidth *not* using 'weights'"))
    stop("Unexpected extraction warnings; inspect extraction-warnings.tsv")
segments <- do.call(rbind, x$segments)
segments <- segments[segments$chromosome != "chrY", ]
written <- read.delim(file.path(run, "results", "tumor_vs_normal_segments.txt"))
if (!isTRUE(all.equal(segments, written[, names(segments)],
    check.attributes = FALSE, tolerance = 1e-12)))
    stop("Repeated extraction differs from pipeline segment statistics")
cat("PASS: repeated extraction reproduces segment statistics. All",
    length(messages), "warnings captured; weighted-KDE bandwidth review remains.\n")
