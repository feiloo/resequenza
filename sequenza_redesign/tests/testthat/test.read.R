context("Test read seqz data")
seqz_file <- system.file("extdata", "example.seqz.txt.gz", package = "sequenza")
col_names <- c("chromosome", "position", "base.ref", "depth.normal",
              "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
              "GC.percent", "good.reads", "AB.normal", "AB.tumor",
              "tumor.strand")

make_native_partition_result <- function(prefix, selection_mode, selected,
    normal = selected, tumor = selected, ignored_normal = character(),
    ignored_tumor = character()) {
    paths <- paste0(prefix, "_", selected)
    list(
        selection_mode = selection_mode,
        selected_chromosomes = selected,
        normal_chromosomes = normal,
        tumor_chromosomes = tumor,
        ignored_normal_contigs = ignored_normal,
        ignored_tumor_contigs = ignored_tumor,
        partition_data_rows = vapply(paths, function(path_i) {
            max(length(readLines(path_i, warn = FALSE)) - 1L, 0L)
        }, FUN.VALUE = integer(1)),
        partition_byte_sizes = as.numeric(file.info(paths)$size)
    )
}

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
    invisible(lapply(conns, close))
    conns <- list()
    sequenza:::write.seqz.partition.manifest(
        prefix,
        make_native_partition_result(
            prefix, "canonical24", chromosomes
        )
    )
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

test_that("Typed base TSV reader preserves explicit seqz column classes", {
    path <- tempfile(fileext = ".seqz")
    writeLines(c(
        paste(col_names, collapse = "\t"),
        "chr1\t1\tA\t10\t20\t2.0\t0.1\t0.2\thet\t50\t30\t10:0\t20:0\t+",
        "chr1\t2\tC\t11\t21\t1.9\t0.3\t0.4\thom\t51\t31\t11:0\t21:0\t-"
    ), con = path)

    x <- sequenza:::read.seqz.tsv(
        file = path,
        col_types = "ciciidddcddccc",
        skip = 1,
        col_names = col_names
    )

    expect_equal(names(x), col_names)
    expect_equal(unname(vapply(x, function(col) class(col)[1], character(1))),
        c("character", "integer", "character", "integer", "integer",
          "numeric", "numeric", "numeric", "character", "numeric",
          "numeric", "character", "character", "character"))
})

test_that("Typed base TSV reader supports skipped columns", {
    path <- tempfile(fileext = ".tsv")
    writeLines(c(
        "a\tb\tc\td",
        "chr1\t1\tignored\t1.5",
        "chr2\t2\tignored\t2.5"
    ), con = path)

    x <- sequenza:::read.seqz.tsv(
        file = path,
        col_types = "c--d",
        skip = 1,
        col_names = FALSE
    )

    expect_equal(names(x), c("X1", "X4"))
    expect_equal(dim(x), c(2, 2))
    expect_equal(unname(vapply(x, function(col) class(col)[1], character(1))),
        c("character", "numeric"))
})

test_that("Partition validation requires a manifest", {
    prefix <- file.path(tempdir(), "incomplete_partitioned.seqz")
    writeLines(paste(col_names, collapse = "\t"), con = paste0(prefix, "_chr1"))

    expect_error(sequenza:::seqz.partition.files(prefix, strict = TRUE),
        "Partition manifest not found")
    expect_false(sequenza:::is.seqz.partition.prefix(prefix))
})

test_that("Intersection manifests define an exact partition subset", {
    prefix <- tempfile(pattern = "subset_partitioned.seqz")
    selected <- c("chr1", "chrX")
    for (chr_i in selected) {
        writeLines(paste(col_names, collapse = "\t"),
            con = paste0(prefix, "_", chr_i))
    }
    sequenza:::write.seqz.partition.manifest(
        prefix,
        make_native_partition_result(
            prefix,
            "intersection",
            selected,
            normal = c("chr1", "chr2", "chrX"),
            tumor = c("chr1", "chrX", "chrY"),
            ignored_normal = "chrUn_KI270442v1",
            ignored_tumor = "HLA-A*01:01"
        )
    )

    manifest <- sequenza:::read.seqz.partition.manifest(prefix)
    expect_equal(manifest$chromosome[manifest$selected], selected)
    expect_equal(attr(manifest, "selection_mode"), "intersection")
    expect_equal(attr(manifest, "ignored_normal_contigs"),
        "chrUn_KI270442v1")
    expect_equal(attr(manifest, "ignored_tumor_contigs"), "HLA-A*01:01")
    expect_equal(names(sequenza:::seqz.partition.files(prefix)), selected)
    expect_true(sequenza:::is.seqz.partition.prefix(prefix))

    writeLines(paste(col_names, collapse = "\t"),
        con = paste0(prefix, "_chr2"))
    expect_error(sequenza:::seqz.partition.files(prefix),
        "Unselected canonical partition files exist")
    expect_false(sequenza:::is.seqz.partition.prefix(prefix))
})

test_that("canonical24 is strict for autosomes and optional for sex chromosomes", {
    autosomes <- paste0("chr", 1:22)
    selected <- c(autosomes, "chrX")
    prefix <- tempfile(pattern = "canonical24_female.seqz")
    for (chr_i in selected) {
        writeLines(paste(col_names, collapse = "\t"),
            con = paste0(prefix, "_", chr_i))
    }
    sequenza:::write.seqz.partition.manifest(
        prefix,
        make_native_partition_result(
            prefix,
            "canonical24",
            selected,
            normal = c(selected, "chrY"),
            tumor = selected
        )
    )

    manifest <- sequenza:::read.seqz.partition.manifest(prefix)
    expect_equal(manifest$chromosome[manifest$selected], selected)

    incomplete <- autosomes[-22]
    incomplete_prefix <- tempfile(pattern = "canonical24_incomplete.seqz")
    for (chr_i in incomplete) {
        writeLines(paste(col_names, collapse = "\t"),
            con = paste0(incomplete_prefix, "_", chr_i))
    }
    sequenza:::write.seqz.partition.manifest(
        incomplete_prefix,
        make_native_partition_result(
            incomplete_prefix, "canonical24", incomplete
        )
    )
    expect_error(
        sequenza:::read.seqz.partition.manifest(incomplete_prefix),
        "canonical24 requires chr1..chr22"
    )
})

test_that("Header-only selected partitions return typed empty data", {
    prefix <- tempfile(pattern = "empty_partitioned.seqz")
    writeLines(paste(col_names, collapse = "\t"), con = paste0(prefix, "_chrY"))
    sequenza:::write.seqz.partition.manifest(
        prefix,
        make_native_partition_result(prefix, "intersection", "chrY")
    )
    chr_y <- read.seqz(prefix, chr_name = "chrY")
    expect_equal(dim(chr_y), c(0, 14))
    expect_equal(colnames(chr_y), col_names)
    expect_equal(unname(vapply(chr_y, function(col) class(col)[1], character(1))),
        c("character", "integer", "character", "integer", "integer",
          "numeric", "numeric", "numeric", "character", "numeric",
          "numeric", "character", "character", "character"))
})

test_that("GC stats work on partitioned prefix", {
    gc_info <- gc.sample.stats(seqz_prefix, verbose = FALSE)
    expect_true(is.list(gc_info))
    expect_true(all(c("file.metrics", "normal", "tumor") %in% names(gc_info)))
})
