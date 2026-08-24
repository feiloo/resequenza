context("Test segment interval assignment")

make_cnv004_seqz <- function(positions) {
    data.frame(
        chromosome = rep("chr1", length(positions)),
        position = positions,
        zygosity.normal = rep("het", length(positions)),
        good.reads = rep(100, length(positions)),
        Af = rep(0.6, length(positions)),
        Bf = rep(0.4, length(positions)),
        depth.normal = rep(1, length(positions)),
        adjusted.ratio = positions
    )
}

make_cnv004_breaks <- function(starts, ends) {
    data.frame(
        chrom = rep("chr1", length(starts)),
        start.pos = starts,
        end.pos = ends
    )
}

test_that("CNV-004 assigns both ends of contiguous closed intervals", {
    observed <- segment.breaks(
        seqz.tab = make_cnv004_seqz(c(0, 1, 3, 4, 6, 7)),
        breaks = make_cnv004_breaks(c(1, 4), c(3, 6)),
        weighted.mean = TRUE
    )

    expect_equal(observed$start.pos, c(1, 4))
    expect_equal(observed$end.pos, c(3, 6))
    expect_equal(observed$N.ratio, c(2, 2))
    expect_equal(observed$N.BAF, c(2, 2))
    expect_equal(observed$depth.ratio, c(2, 5))
})

test_that("CNV-004 leaves gap and outside loci intentionally unassigned", {
    positions <- 0:7
    observed <- segment.breaks(
        seqz.tab = make_cnv004_seqz(positions),
        breaks = make_cnv004_breaks(c(1, 5), c(2, 6)),
        weighted.mean = FALSE
    )

    expect_equal(observed$start.pos, c(1, 5))
    expect_equal(observed$end.pos, c(2, 6))
    expect_equal(observed$N.ratio, c(2, 2))
    expect_equal(observed$N.BAF, c(2, 2))
    expect_equal(observed$depth.ratio, c(1.5, 5.5))

    assigned <- sum(observed$N.ratio)
    intentionally.unassigned <- sum(!positions %in% c(1, 2, 5, 6))
    expect_equal(assigned + intentionally.unassigned, length(positions))
})

test_that("CNV-004 supports a one-base closed interval", {
    observed <- segment.breaks(
        seqz.tab = make_cnv004_seqz(c(9, 10, 11)),
        breaks = make_cnv004_breaks(10, 10),
        weighted.mean = TRUE
    )

    expect_equal(nrow(observed), 1L)
    expect_equal(observed$start.pos, 10)
    expect_equal(observed$end.pos, 10)
    expect_equal(observed$N.ratio, 1)
    expect_equal(observed$N.BAF, 1)
    expect_equal(observed$depth.ratio, 10)
})

test_that("CNV-004 rejects overlapping closed intervals", {
    seqz <- make_cnv004_seqz(1:6)
    overlapping <- make_cnv004_breaks(c(1, 4), c(4, 6))

    expect_error(
        segment.breaks(seqz.tab = seqz, breaks = overlapping),
        "overlapping segment intervals.*chr1"
    )
})
