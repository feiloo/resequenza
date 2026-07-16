context("Test chromosome handling in segmentation")

make_segment_windows <- function() {
    starts <- seq(1000000, 30000000, by = 1000000)
    ends <- starts + 999999
    list(
        ratio = list(data.frame(
            start = starts,
            end = ends,
            mean = c(rep(1, 15), rep(1.2, 15))
        )),
        baf = list(data.frame(
            start = starts,
            end = ends,
            mean = c(rep(0.45, 15), rep(0.35, 15))
        ))
    )
}

make_segmentation_fixture <- function(chromosome) {
    positions <- seq(1000000, 30000000, by = 1000000)
    data.frame(
        chromosome = rep(chromosome, length(positions)),
        position = positions,
        adjusted.ratio = c(rep(1, 15), rep(1.2, 15)),
        Bf = c(rep(0.45, 15), rep(0.35, 15))
    )
}

test_that("Fast segmentation accepts and preserves canonical chr labels", {
    windows <- make_segment_windows()

    prefixed.output <- capture.output(
        prefixed <- sequenza:::breaks_fast(
            ratio_win = windows$ratio,
            baf_win = windows$baf,
            chr = "chr1",
            gamma = 40,
            kmin = 5,
            assembly = "hg38"
        )
    )
    prefix.free <- sequenza:::breaks_fast(
        ratio_win = windows$ratio,
        baf_win = windows$baf,
        chr = "1",
        gamma = 40,
        kmin = 5,
        assembly = "hg38"
    )

    expect_length(prefixed.output, 0)
    expect_true(nrow(prefixed) > 0)
    expect_true(all(prefixed$chrom == "chr1"))
    expect_equal(sub("^chr", "", prefixed$chrom),
        as.character(prefix.free$chrom))
    expect_equal(prefixed[, c("start.pos", "end.pos")],
        prefix.free[, c("start.pos", "end.pos")])
})

test_that("Segmentation rejects unsupported and mixed chromosome labels", {
    windows <- make_segment_windows()

    expect_error(
        sequenza:::breaks_fast(
            ratio_win = windows$ratio,
            baf_win = windows$baf,
            chr = "chrM",
            gamma = 40,
            kmin = 5,
            assembly = "hg38"
        ),
        "unsupported chromosome label"
    )

    seqz <- data.frame(
        chromosome = c("chr1", "2"),
        position = c(1, 2),
        adjusted.ratio = c(1, 1),
        Bf = c(0.4, 0.4)
    )
    expect_error(sequenza::find.breaks(seqz),
        "consistent chr-prefix convention")
})

test_that("ASPCF and PCF preserve canonical chromosome naming", {
    for (algorithm in c("aspcf", "pcf")) {
        prefixed <- sequenza::find.breaks(
            make_segmentation_fixture("chr1"),
            gamma = 40,
            kmin = 5,
            seg.algo = algorithm,
            assembly = "hg38"
        )
        prefix.free <- sequenza::find.breaks(
            make_segmentation_fixture("1"),
            gamma = 40,
            kmin = 5,
            seg.algo = algorithm,
            assembly = "hg38"
        )

        expect_true(nrow(prefixed) > 0)
        expect_true(all(prefixed$chrom == "chr1"))
        expect_equal(sub("^chr", "", prefixed$chrom),
            as.character(prefix.free$chrom))
        expect_equal(prefixed[, c("start.pos", "end.pos")],
            prefix.free[, c("start.pos", "end.pos")])
    }
})
