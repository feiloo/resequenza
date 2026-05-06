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
