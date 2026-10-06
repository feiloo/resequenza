# Controlled PRE-001 ablation: change GC assignments/normalization inputs only.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: Rscript check-chr15-ablation.R R_LIBRARY WORK_DIR LEGACY_RESULTS")
.libPaths(c(normalizePath(args[[1]]), .libPaths()))
library(sequenza)
stopifnot(normalizePath(find.package("sequenza")) ==
    normalizePath(file.path(args[[1]], "sequenza")))
work <- normalizePath(args[[2]])
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
new <- read_tsv(file.path(work, "run", "seqz", "tumor_vs_normal.small.seqz_chr15"))
old <- read_tsv(file.path(work, "legacy-chr15.seqz"))
current_results <- read_tsv(file.path(work, "run", "results", "tumor_vs_normal_segments.txt"))
old_results <- read_tsv(file.path(args[[3]], "tumor_vs_normal_segments.txt"))
histograms <- list(corrected = read_tsv(file.path(work, "preprocessing.raw-gc.tsv")),
                   legacy = read_tsv(file.path(work, "preprocessing.legacy-raw-gc.tsv")))
gc_mean <- function(hist, sample) {
    hist <- hist[hist$sample == sample, ]
    vapply(split(hist, hist$gc), function(x) sum(x$depth * x$count) / sum(x$count), numeric(1))
}
means <- lapply(histograms, function(hist)
    list(normal = gc_mean(hist, "normal"), tumor = gc_mean(hist, "tumor")))
compare_breaks <- function(observed, expected) {
    columns <- c("start.pos", "end.pos")
    isTRUE(all.equal(observed[, columns], expected[, columns],
        check.attributes = FALSE, tolerance = 0))
}
outputs <- list()
for (data_type in c("corrected", "legacy")) {
    for (hist_type in c("corrected", "legacy")) {
        data <- if (data_type == "corrected") new else old
        norm <- means[[hist_type]]
        data$adjusted.ratio <- round(
            (data$depth.tumor / norm$tumor[as.character(data$GC.percent)]) /
            (data$depth.normal / norm$normal[as.character(data$GC.percent)]), 3)
        data <- data[data$zygosity.normal == "het" & data$good.reads >= 1, ]
        breaks <- sequenza::find.breaks(data, gamma = 80, kmin = 10,
            assembly = "hg38", seg.algo = "aspcf")
        name <- paste(data_type, hist_type, sep = "_")
        outputs[[name]] <- cbind(data.frame(seqz_GC = data_type,
            normalization_histogram = hist_type), breaks)
        cat(name, "segments:", nrow(breaks),
            "matches current:", compare_breaks(breaks, current_results[current_results$chromosome == "chr15", ]),
            "matches legacy:", compare_breaks(breaks, old_results[old_results$chromosome == "chr15", ]), "\n")
    }
}
stopifnot(compare_breaks(outputs$corrected_corrected,
    current_results[current_results$chromosome == "chr15", ]),
    compare_breaks(outputs$legacy_legacy,
    old_results[old_results$chromosome == "chr15", ]))
write.table(do.call(rbind, outputs), file.path(work, "chr15-ablation.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
cat("PASS: with current segmentation code held fixed, legacy GC inputs reproduce legacy chr15 boundaries and corrected GC inputs reproduce current boundaries.\n")
