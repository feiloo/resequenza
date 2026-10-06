args <- commandArgs(trailingOnly = TRUE)
baseline <- normalizePath(args[[1]], mustWork = TRUE)
.libPaths(c(file.path(baseline, "r-library"), .libPaths()))
library(sequenza)
stopifnot(normalizePath(find.package("sequenza")) ==
    normalizePath(file.path(baseline, "r-library", "sequenza")))
work <- tempfile("real-tool-smoke-", tmpdir = baseline)
dir.create(work)
cat("Smoke artifacts:", work, "\n")
regions <- paste0("chr", seq_len(8))
bases <- rep(c("A", "C", "G", "T"), 2)
alts <- rep(c("C", "T", "A", "C"), 2)
sequence_length <- 1048600L
# The bin spans offsets through 50 inclusive; offset 51 starts the next bin.
positions <- c(1L, 2L, 52L, sequence_length)
reference <- file.path(work, "reference.fa")
fa <- file(reference, "wb")
offset <- 0L
fai <- character()
normal <- character()
tumor <- character()
for (i in seq_along(regions)) {
    header <- paste0(">", regions[[i]], "\n")
    sequence <- strrep(bases[[i]], sequence_length)
    writeChar(header, fa, eos = NULL)
    offset <- offset + nchar(header, type = "bytes")
    fai <- c(fai, paste(regions[[i]], sequence_length, offset,
        sequence_length, sequence_length + 1L, sep = "\t"))
    writeChar(paste0(sequence, "\n"), fa, eos = NULL)
    offset <- offset + sequence_length + 1L
    for (position in positions) {
        normal_bases <- if (position == 52L)
            paste0(strrep(".", 10), strrep(alts[[i]], 10)) else strrep(".", 20)
        tumor_bases <- if (position == 52L)
            paste0(strrep(".", 30), strrep(alts[[i]], 10)) else strrep(".", 40)
        normal <- c(normal, paste(regions[[i]], position, bases[[i]], 20L,
            normal_bases, strrep("I", 20), sep = "\t"))
        tumor <- c(tumor, paste(regions[[i]], position, bases[[i]], 40L,
            tumor_bases, strrep("I", 40), sep = "\t"))
    }
}
close(fa)
writeLines(fai, paste0(reference, ".fai"))
for (sample in c("normal", "tumor")) {
    input <- file.path(work, paste0(sample, ".pileup"))
    writeLines(get(sample), input)
    status <- system2(Sys.which("bgzip"), c("-c", shQuote(input)),
        stdout = paste0(input, ".gz"))
    stopifnot(status == 0L)
}
# Any unexpected samtools call makes this test fail and leaves a marker.
samtools_guard <- file.path(work, "samtools-must-not-run")
marker <- paste0(samtools_guard, ".called")
writeLines(c("#!/bin/sh",
    paste("touch", shQuote(marker)), "exit 97"), samtools_guard)
Sys.chmod(samtools_guard, mode = "0755")

run <- function(nproc, label) {
    prefix <- file.path(work, paste0(label, ".seqz"))
    timing <- system.time(result <- sequenza:::sequenza_core_run_mpile2seqz_binning(
        normal = file.path(work, "normal.pileup.gz"),
        tumor = file.path(work, "tumor.pileup.gz"),
        out_prefix = prefix,
        reference = reference,
        tabix = unname(Sys.which("tabix")),
        samtools = samtools_guard,
        regions = regions, nproc = nproc,
        window = 50L, gc_window = 50L,
        reference_profile = "none"
    ))
    stopifnot(identical(result$selected_chromosomes, regions),
        identical(as.numeric(result$partition_data_rows), rep(4, 8)),
        length(result$warnings) == 0L,
        file.exists(result$manifest), !file.exists(marker))
    cat(sprintf("%s: %d workers, %.3f seconds, 8 nonempty partitions\n",
        label, nproc, timing[["elapsed"]]))
    prefix
}
serial <- run(1L, "serial")
parallel <- run(8L, "parallel")
for (i in seq_along(regions)) {
    serial_path <- paste0(serial, "_", regions[[i]])
    parallel_path <- paste0(parallel, "_", regions[[i]])
    stopifnot(unname(tools::md5sum(serial_path)) ==
        unname(tools::md5sum(parallel_path)))
    data <- read.seqz(parallel, chr_name = regions[[i]])
    gc <- if (bases[[i]] %in% c("G", "C")) 100 else 0
    stopifnot(nrow(data) == 4L, ncol(data) == 14L,
        all(as.character(data$chromosome) == regions[[i]]),
        identical(as.integer(data$position), c(1L, 52L, 52L, sequence_length)),
        identical(as.character(data$base.ref), c("N", "N", bases[[i]], "N")),
        all(data$depth.normal == 20), all(data$depth.tumor == 40),
        all(data$depth.ratio == 2),
        identical(as.numeric(data$Af), c(1, 1, 0.75, 1)),
        identical(as.numeric(data$Bf), c(0, 0, 0.25, 0)),
        identical(as.character(data$zygosity.normal), c("hom", "hom", "het", "hom")),
        all(data$GC.percent == gc),
        identical(as.numeric(data$good.reads), c(2, 1, 40, 1)),
        identical(as.character(data$AB.normal), c("N", "N",
            paste0(bases[[i]], alts[[i]]), "N")),
        all(data$AB.tumor == "."),
        all(as.character(data$tumor.strand) == "0"))
}
cat("PASS: real bgzip/tabix + fresh R native backend; 1 vs 8 workers byte-identical; all 32 rows match explicit expected values; no samtools calls\n")
