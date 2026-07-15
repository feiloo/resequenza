context("Test sequenza_core R wrapper")

test_that("sequenza_core wrapper validates chromosome selection before native call", {
    expect_error(
        sequenza:::sequenza_core_run_mpile2seqz_binning(
            normal = "normal.pileup.gz",
            tumor = "tumor.pileup.gz",
            out_prefix = "out.seqz",
            reference = "ref.fa",
            chromosome_selection = "invalid"
        ),
        "'arg' should be one of"
    )
})

test_that("native argument errors cross the R boundary safely", {
    expect_error(
        sequenza:::sequenza_core_run_mpile2seqz_binning(
            normal = NA_character_,
            tumor = "tumor.pileup.gz",
            out_prefix = "out.seqz",
            reference = "ref.fa"
        ),
        "normal must not be NA"
    )
})
