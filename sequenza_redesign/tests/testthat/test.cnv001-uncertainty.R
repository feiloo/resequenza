context("Test CNV likelihood uncertainty")

cnv001_baf_bayes <- function(...) {
    arguments <- list(
        Bf = 0.5,
        depth.ratio = 1,
        cellularity = 1,
        ploidy = 2,
        avg.depth.ratio = 1,
        sd.Bf = 0.1,
        sd.ratio = 0.1,
        weight.Bf = 1,
        weight.ratio = 1,
        CNt.max = 4
    )
    do.call(baf.bayes, utils::modifyList(arguments, list(...)))
}

cnv001_empty_window <- function() {
    data.frame(
        start = numeric(), end = numeric(), mean = numeric(),
        q0 = numeric(), q1 = numeric(), N = integer()
    )
}

cnv001_extract <- function(sd.ratio = c(0, 0.2),
    sd.BAF = c(0, 0.1)) {
    segments <- data.frame(
        chromosome = rep("chr1", 2),
        start.pos = c(1, 4000001),
        end.pos = c(4000000, 8000000),
        Bf = c(0.5, 0.5),
        N.BAF = c(20, 20),
        sd.BAF = sd.BAF,
        depth.ratio = c(1, 1),
        N.ratio = c(40, 40),
        sd.ratio = sd.ratio,
        stringsAsFactors = FALSE
    )
    empty.window <- cnv001_empty_window()
    empty.windows <- list(chr1 = empty.window)
    empty.gc <- list(gc = 50, depth = 1, n = matrix(1, nrow = 1))

    list(
        segments = list(chr1 = segments),
        mutations = list(chr1 = data.frame()),
        raw_ratio = empty.windows,
        ratio = empty.windows,
        BAF = empty.windows,
        depths = list(
            raw = list(normal = empty.windows, tumor = empty.windows),
            norm = list(normal = empty.windows, tumor = empty.windows)
        ),
        gc = list(normal = empty.gc, tumor = empty.gc),
        gc_norm = list(normal = empty.gc, tumor = empty.gc),
        avg.depth.ratio = 1
    )
}

test_that("CNV-001 pools invalid SDs independently and applies its floor", {
    observed <- sequenza:::normalize.baf.evidence(
        Bf = rep(0.5, 4),
        depth.ratio = rep(1, 4),
        sd.Bf = c(0, 0.2, Inf, NA),
        sd.ratio = c(NA, 0.3, 0.1, 1e-9),
        weight.Bf = rep(1, 4),
        weight.ratio = rep(1, 4)
    )

    expect_equal(observed$sd.Bf, rep(0.2, 4))
    expect_equal(observed$sd.ratio, c(0.1, 0.3, 0.1, 0.001))
    expect_true(all(observed$use.Bf))
    expect_true(all(observed$use.ratio))
})

test_that("CNV-001 omits BAF without a defensible SD", {
    for (invalid.sd in list(0, NA_real_, NaN, Inf, -1)) {
        observed <- cnv001_baf_bayes(sd.Bf = invalid.sd)
        expect_equal(unname(observed[, "CNt"]), 2)
        expect_true(is.na(observed[, "A"]))
        expect_true(is.na(observed[, "B"]))
        expect_true(is.finite(observed[, "LPP"]))
    }

    pooled <- cnv001_baf_bayes(
        Bf = c(0.5, 0.5), depth.ratio = c(1, 1),
        sd.Bf = c(0, 0.1), sd.ratio = c(0.1, 0.1)
    )
    expect_equal(unname(pooled[, "CNt"]), c(2, 2))
    expect_equal(unname(pooled[, "A"]), c(1, 1))
    expect_equal(unname(pooled[, "B"]), c(1, 1))
    expect_true(all(is.finite(pooled[, "LPP"])))
})

test_that("CNV-001 omits depth ratio without a defensible SD", {
    expected.baf <- theoretical.baf(CNt = 1, B = 0, cellularity = 0.8)
    for (invalid.sd in list(0, NA_real_, NaN, Inf, -1)) {
        observed <- cnv001_baf_bayes(
            Bf = expected.baf, cellularity = 0.8,
            sd.ratio = invalid.sd
        )
        expect_equal(unname(observed[, "CNt"]), 1)
        expect_equal(unname(observed[, "A"]), 1)
        expect_equal(unname(observed[, "B"]), 0)
        expect_true(is.finite(observed[, "LPP"]))
    }
})

test_that("CNV-001 never calls a row with no evaluable likelihood", {
    expect_error(
        cnv001_baf_bayes(sd.Bf = 0, sd.ratio = 0),
        "no evaluable likelihood components"
    )
    expect_error(
        cnv001_baf_bayes(
            Bf = c(0.5, 0.5), depth.ratio = c(1, 1),
            sd.Bf = c(0, 0), sd.ratio = c(0, 0)
        ),
        "no evaluable likelihood components"
    )
    expect_error(
        cnv001_baf_bayes(cellularity = NA_real_),
        "no finite posterior score"
    )
})

test_that("CNV-001 rejects invalid weights for observed components", {
    invalid.weights <- list(0, -1, NA_real_, NaN, Inf)
    for (invalid.weight in invalid.weights) {
        expect_error(
            cnv001_baf_bayes(weight.ratio = invalid.weight),
            "depth-ratio weights must be finite and strictly positive"
        )
        expect_error(
            cnv001_baf_bayes(weight.Bf = invalid.weight),
            "BAF weights must be finite and strictly positive"
        )
    }

    observed <- cnv001_baf_bayes(
        Bf = NA_real_, sd.Bf = NA_real_, weight.Bf = NA_real_
    )
    expect_equal(unname(observed[, "CNt"]), 2)
    expect_true(is.finite(observed[, "LPP"]))
})

test_that("CNV-001 keeps ratio-priority selection finite", {
    observed <- cnv001_baf_bayes(ratio.priority = TRUE)
    expect_equal(unname(observed[, "CNt"]), 2)
    expect_equal(unname(observed[, "A"]), 1)
    expect_equal(unname(observed[, "B"]), 1)
    expect_true(is.finite(observed[, "LPP"]))

    expect_error(
        cnv001_baf_bayes(sd.ratio = 0, ratio.priority = TRUE),
        "cannot use ratio.priority without evaluable depth-ratio evidence"
    )
})

test_that("CNV-001 uses the shared policy during global fitting", {
    observed <- sequenza.fit(
        cnv001_extract(sd.ratio = c(0, 0), sd.BAF = c(0.1, 0.1)),
        chromosome.list = "chr1", cellularity = 1, ploidy = 2,
        mc.cores = 1, sex = "female"
    )

    expect_true(all(is.finite(observed$lpp)))
    expect_equal(as.numeric(observed$lpp), 1)
})

test_that("CNV-001 writes only finite segment posterior scores", {
    extract <- cnv001_extract()
    out.dir <- tempfile("cnv001-results-")
    dir.create(out.dir)
    on.exit(unlink(out.dir, recursive = TRUE), add = TRUE)

    observed <- sequenza.results(
        extract, sample.id = "cnv001", out.dir = out.dir,
        cellularity = 1, ploidy = 2, chromosome.list = "chr1",
        sex = "female"
    )
    written <- read.delim(file.path(out.dir, "cnv001_segments.txt"))

    expect_equal(observed$segments$CNt, c(2, 2))
    expect_true(all(is.finite(observed$segments$LPP)))
    expect_true(all(is.finite(written$LPP)))

    invalid.result <- observed
    invalid.result$segments$LPP[1] <- -Inf
    expect_error(
        sequenza:::sequenza.write.core.results(
            invalid.result, sample.id = "invalid", out.dir = out.dir
        ),
        "refusing to write a nonfinite segment posterior score"
    )

    expect_error(
        sequenza:::sequenza.prepare.results(
            cnv001_extract(sd.ratio = c(0, 0), sd.BAF = c(0, 0)),
            cellularity = 1, ploidy = 2, chromosome.list = "chr1",
            sex = "female"
        ),
        "no evaluable likelihood components"
    )
})
