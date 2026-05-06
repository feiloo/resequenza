context("Test packaged cytobands")

test_that("Only hg38 cytobands are packaged", {
    cyto <- sequenza:::get_cytobands("hg38")

    expect_true(is.data.frame(cyto))
    expect_true(all(c("chromosome", "end", "band", "arm") %in% names(cyto)))
    expect_true(nrow(cyto) > 700)
    expect_true(all(c("chr1", "chr22", "chrX", "chrY") %in%
        unique(cyto$chromosome)))
    expect_true(all(cyto$arm %in% c("p", "q")))

    expect_error(sequenza:::get_cytobands("hg19"),
        "cytobands only for assembly='hg38'")
})

test_that("Minimized cytobands support p/q arm lookup", {
    cyto <- sequenza:::get_cytobands("hg38")
    stops <- sequenza:::getArmandChromStop(cyto, unit = "bp")

    expect_true(is.list(stops))
    expect_equal(length(stops$pstop), 24)
    expect_true(all(is.finite(stops$pstop)))
    expect_gt(stops$pstop[[1]], 1)

    arms <- sequenza:::getArms(
        chrom = c("chr1", "chr1", "chrX", "chrY"),
        pos = c(1, 200000000, 1, 60000000),
        pos.unit = "bp",
        cyto.data = cyto
    )
    expect_equal(arms, c("p", "q", "p", "q"))
})
