context("Test read seqz data")
seqz_file <- system.file("extdata", "example.seqz.txt.gz", package = "sequenza")
col_names <- c("chromosome", "position", "base.ref", "depth.normal",
              "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
              "GC.percent", "good.reads", "AB.normal", "AB.tumor",
              "tumor.strand")

make_partitioned_example <- function(seqz_gz) {
    prefix <- file.path(tempdir(), "example_partitioned.seqz")
    header <- readLines(gzfile(seqz_gz), n = 1)
    chromosomes <- paste0("chr", c(1:22, "X", "Y"))
    paths <- setNames(paste0(prefix, "_", chromosomes), chromosomes)
    conns <- lapply(paths, function(path_i) {
        con <- file(path_i, open = "wt")
        writeLines(header, con = con)
        con
    })
    on.exit(invisible(lapply(conns, close)), add = TRUE)

    lines <- readLines(gzfile(seqz_gz))
    if (length(lines) > 1) {
        for (line_i in lines[-1]) {
            chr_i <- strsplit(line_i, "\t", fixed = TRUE)[[1]][1]
            if (!grepl("^chr", chr_i)) {
                chr_i <- paste0("chr", chr_i)
            }
            if (chr_i %in% names(conns)) {
                writeLines(line_i, con = conns[[chr_i]])
            }
        }
    }
    prefix
}

seqz_prefix <- make_partitioned_example(seqz_file)

test_that("Single-file seqz input is rejected", {
    expect_error(read.seqz(seqz_file, chr_name = "chr17"),
        "only supports partitioned seqz prefixes")
})

test_that("Reading single chromosome from partitioned prefix", {
    chr_17 <- read.seqz(seqz_prefix, chr_name = "chr17")
    expect_equal(colnames(chr_17), col_names)
    expect_equal(dim(chr_17), c(2988, 14))
})

test_that("GC stats work on partitioned prefix", {
    gc_info <- gc.sample.stats(seqz_prefix, verbose = FALSE)
    expect_true(is.list(gc_info))
    expect_true(all(c("file.metrics", "normal", "tumor") %in% names(gc_info)))
})
