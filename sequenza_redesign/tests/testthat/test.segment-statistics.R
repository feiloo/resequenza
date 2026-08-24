context("Test segment summary statistics")

cnv003_segment_breaks <- data.frame(
    chrom = "chr1",
    start.pos = 0,
    end.pos = 500000
)

make_cnv003_seqz <- function(adjusted.ratio,
    depth.normal = rep(1, length(adjusted.ratio)),
    Af = rep(0.5, length(adjusted.ratio)),
    Bf = rep(0.5, length(adjusted.ratio)),
    good.reads = rep(100, length(adjusted.ratio))) {
    n <- length(adjusted.ratio)
    stopifnot(
        length(depth.normal) == n,
        length(Af) == n,
        length(Bf) == n,
        length(good.reads) == n
    )

    data.frame(
        chromosome = rep("chr1", n),
        position = seq(100000, by = 50000, length.out = n),
        zygosity.normal = rep("het", n),
        good.reads = good.reads,
        Af = Af,
        Bf = Bf,
        depth.normal = depth.normal,
        adjusted.ratio = adjusted.ratio
    )
}

test_that("CNV-003 pairs ratio values with their weights and counts", {
    seqz <- make_cnv003_seqz(
        adjusted.ratio = c(NA_real_, 2),
        depth.normal = c(1, 1)
    )

    observed <- segment.breaks(
        seqz.tab = seqz,
        breaks = cnv003_segment_breaks,
        weighted.mean = TRUE
    )

    expect_equal(nrow(observed), 1L)
    expect_equal(observed$depth.ratio, 2)
    expect_equal(observed$N.ratio, 1)
    expect_true(is.na(observed$sd.ratio))
})

test_that("CNV-003 excludes nonfinite ratios in both summary paths", {
    seqz <- make_cnv003_seqz(
        adjusted.ratio = c(NA_real_, NaN, Inf, 2)
    )

    for (weighted in c(TRUE, FALSE)) {
        observed <- segment.breaks(
            seqz.tab = seqz,
            breaks = cnv003_segment_breaks,
            weighted.mean = weighted
        )

        expect_equal(nrow(observed), 1L, info = paste("weighted =", weighted))
        expect_equal(observed$depth.ratio, 2,
            info = paste("weighted =", weighted))
        expect_equal(observed$N.ratio, 1,
            info = paste("weighted =", weighted))
        expect_true(is.na(observed$sd.ratio),
            info = paste("weighted =", weighted))
    }
})

test_that("CNV-003 excludes nonpositive and nonfinite ratio weights", {
    seqz <- make_cnv003_seqz(
        adjusted.ratio = c(2, 20, 30, 40),
        depth.normal = c(4, 0, -1, Inf)
    )

    observed <- expect_no_warning(segment.breaks(
        seqz.tab = seqz,
        breaks = cnv003_segment_breaks,
        weighted.mean = TRUE
    ))

    expect_equal(nrow(observed), 1L)
    expect_equal(observed$depth.ratio, 2)
    expect_equal(observed$N.ratio, 1)
    expect_true(is.na(observed$sd.ratio))
})

test_that("CNV-003 represents an all-missing ratio summary explicitly", {
    seqz <- make_cnv003_seqz(
        adjusted.ratio = c(NA_real_, NaN, Inf)
    )

    for (weighted in c(TRUE, FALSE)) {
        observed <- segment.breaks(
            seqz.tab = seqz,
            breaks = cnv003_segment_breaks,
            weighted.mean = weighted
        )

        expect_equal(nrow(observed), 1L, info = paste("weighted =", weighted))
        expect_true(is.na(observed$depth.ratio),
            info = paste("weighted =", weighted))
        expect_equal(observed$N.ratio, 0,
            info = paste("weighted =", weighted))
        expect_true(is.na(observed$sd.ratio),
            info = paste("weighted =", weighted))
    }
})

test_that("CNV-003 applies paired validity independently to BAF", {
    seqz <- make_cnv003_seqz(
        adjusted.ratio = rep(2, 4),
        Af = c(0.6, NA_real_, -Inf, 0.7),
        Bf = c(0.4, NA_real_, Inf, 0.3),
        good.reads = c(100, 100, 100, 0)
    )

    observed <- segment.breaks(
        seqz.tab = seqz,
        breaks = cnv003_segment_breaks,
        weighted.mean = TRUE
    )

    expect_equal(nrow(observed), 1L)
    expect_equal(observed$Bf, 0.4)
    expect_equal(observed$N.BAF, 1)
    expect_true(is.na(observed$sd.BAF))
})
