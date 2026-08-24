context("Test sparse chromosome windows")

expect_cnv006_geometry <- function(observed, starts, ends, counts) {
    expect_equal(observed$start, starts)
    expect_equal(observed$end, ends)
    expect_equal(observed$N, counts)
    expect_true(all(is.finite(observed$start)))
    expect_true(all(is.finite(observed$end)))
}

make_cnv006_baf <- function(positions, window = 10, overlap = 0) {
    windowBf(
        Af = rep(0.6, length(positions)),
        Bf = rep(0.4, length(positions)),
        good.reads = rep(100, length(positions)),
        positions = positions,
        chromosomes = rep("chr1", length(positions)),
        window = window,
        overlap = overlap
    )
}

test_that("CNV-006 returns typed empty results for empty chromosomes", {
    expect_identical(
        windowValues(numeric(), numeric(), character(), window = 10,
            overlap = 1),
        list()
    )
    expect_identical(
        windowBf(numeric(), numeric(), numeric(), numeric(), character(),
            window = 10, overlap = 1),
        list()
    )

    values <- windowValues(2, NA_real_, "chr1", window = 10, overlap = 1)
    baf <- windowBf(0.6, 0.4, 100, NA_real_, "chr1", window = 10,
        overlap = 1)
    for (observed in list(values$chr1, baf$chr1)) {
        expect_s3_class(observed, "data.frame")
        expect_identical(names(observed),
            c("start", "end", "mean", "q0", "q1", "N"))
        expect_equal(nrow(observed), 0L)
        expect_type(observed$start, "double")
        expect_type(observed$end, "double")
        expect_type(observed$N, "integer")
    }
})

test_that("CNV-006 bounds one-locus and short-span chromosomes once", {
    one <- windowValues(2, 5, "chr1", window = 10, overlap = 1)$chr1
    one.at.start <- windowValues(2, 1, "chr1", window = 10,
        overlap = 1)$chr1
    short <- windowValues(c(2, 4), c(1, 5), c("chr1", "chr1"),
        window = 10, overlap = 1)$chr1
    short.baf <- make_cnv006_baf(c(1, 5), window = 10, overlap = 1)$chr1

    expect_cnv006_geometry(one, 1, 5, 1)
    expect_equal(one$mean, 2)
    expect_cnv006_geometry(one.at.start, 1, 1, 1)
    expect_equal(one.at.start$mean, 2)
    expect_cnv006_geometry(short, 1, 5, 2)
    expect_equal(short$mean, 3)
    expect_cnv006_geometry(short.baf, 1, 5, 2)
})

test_that("CNV-006 emits one window for an exact requested span", {
    for (overlap in c(0, 1, 2)) {
        values <- windowValues(c(2, 4), c(1, 11), c("chr1", "chr1"),
            window = 10, overlap = overlap)$chr1
        baf <- make_cnv006_baf(c(1, 11), window = 10,
            overlap = overlap)$chr1

        expect_cnv006_geometry(values, 1, 11, 2)
        expect_equal(values$mean, 3)
        expect_cnv006_geometry(baf, 1, 11, 2)
    }
})

test_that("CNV-006 preserves chromosome order and natural start coordinates", {
    positions <- c(5, 9, 2, 12)
    chromosomes <- c("chr2", "chr2", "chr1", "chr1")
    values <- windowValues(c(2, 4, 6, 8), positions, chromosomes,
        window = 10, overlap = 1, start.coord = NULL)
    baf <- windowBf(
        Af = rep(0.6, 4), Bf = rep(0.4, 4), good.reads = rep(100, 4),
        positions = positions, chromosomes = chromosomes,
        window = 10, overlap = 1, start.coord = NULL
    )

    expect_identical(names(values), c("chr2", "chr1"))
    expect_identical(names(baf), c("chr2", "chr1"))
    expect_cnv006_geometry(values$chr2, 5, 9, 2)
    expect_equal(values$chr2$mean, 3)
    expect_cnv006_geometry(values$chr1, 2, 12, 2)
    expect_equal(values$chr1$mean, 7)
    expect_cnv006_geometry(baf$chr2, 5, 9, 2)
    expect_cnv006_geometry(baf$chr1, 2, 12, 2)
})

test_that("CNV-006 keeps deterministic bounds for longer spans", {
    positions <- 1:21
    expected <- list(
        `0` = list(start = c(1, 11), end = c(11, 21), N = c(11L, 10L)),
        `1` = list(start = c(1, 6, 11), end = c(11, 16, 21),
            N = c(11L, 10L, 10L)),
        `2` = list(start = c(1, 4, 7, 10, 13),
            end = c(10, 13, 16, 19, 21), N = c(10L, 9L, 9L, 9L, 8L))
    )

    for (overlap in 0:2) {
        geometry <- expected[[as.character(overlap)]]
        values <- windowValues(positions, positions, rep("chr1", 21),
            window = 10, overlap = overlap)$chr1
        baf <- make_cnv006_baf(positions, window = 10,
            overlap = overlap)$chr1

        expect_cnv006_geometry(values, geometry$start, geometry$end,
            geometry$N)
        expect_cnv006_geometry(baf, geometry$start, geometry$end,
            geometry$N)
    }
})

test_that("CNV-006 rejects invalid overlap geometry", {
    expect_error(
        windowValues(1:2, 1:2, c("chr1", "chr1"), window = 10,
            overlap = -1),
        "overlap must be a non-negative integer"
    )
    expect_error(
        windowValues(1:2, 1:2, c("chr1", "chr1"), window = 10,
            overlap = 1.5),
        "overlap must be a non-negative integer"
    )
    expect_error(
        windowBf(c(0.6, 0.6), c(0.4, 0.4), c(100, 100), 1:2,
            c("chr1", "chr1"), window = 1, overlap = 2),
        "overlap is too large for the requested window size"
    )
})
