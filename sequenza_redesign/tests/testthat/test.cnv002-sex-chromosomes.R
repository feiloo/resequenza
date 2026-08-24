context("Test CNV-002 sex chromosome contract")

cnv002_empty_window <- function() {
    data.frame(
        start = numeric(), end = numeric(), mean = numeric(),
        q0 = numeric(), q1 = numeric(), N = integer()
    )
}

cnv002_extract <- function(prefix = TRUE, mixed = FALSE) {
    chromosomes <- if (prefix) {
        c("chr1", "chrX", "chrY")
    } else {
        c("1", "X", "Y")
    }
    if (mixed) {
        chromosomes <- c("chr1", "X", "chrY")
    }

    segments <- lapply(chromosomes, function(chromosome) {
        data.frame(
            chromosome = chromosome,
            start.pos = 1,
            end.pos = 4000001,
            Bf = 0.5,
            N.BAF = 20,
            sd.BAF = 0.1,
            depth.ratio = 1,
            N.ratio = 40,
            sd.ratio = 0.1,
            stringsAsFactors = FALSE
        )
    })
    mutations <- lapply(chromosomes, function(chromosome) {
        data.frame(
            chromosome = chromosome,
            position = 100,
            F = 0.5,
            adjusted.ratio = 1,
            good.reads = 40,
            stringsAsFactors = FALSE
        )
    })
    names(segments) <- chromosomes
    names(mutations) <- chromosomes

    empty.windows <- setNames(
        lapply(chromosomes, function(...) cnv002_empty_window()),
        chromosomes
    )
    empty.gc <- list(gc = 50, depth = 1, n = matrix(1, nrow = 1))

    list(
        segments = segments,
        mutations = mutations,
        raw_ratio = empty.windows,
        ratio = empty.windows,
        BAF = empty.windows,
        depths = list(
            raw = list(normal = empty.windows, tumor = empty.windows),
            norm = list(normal = empty.windows, tumor = empty.windows)
        ),
        chromosomes = chromosomes,
        gc = list(normal = empty.gc, tumor = empty.gc),
        gc_norm = list(normal = empty.gc, tumor = empty.gc),
        avg.depth.ratio = 1
    )
}

cnv002_prepare <- function(extract, sex, ...) {
    sequenza:::sequenza.prepare.results(
        extract,
        cellularity = 1,
        ploidy = 2,
        chromosome.list = names(extract$segments),
        sex = sex,
        ...
    )
}

test_that("CNV-002 requires an explicit, valid, consistent sample sex", {
    extract <- cnv002_extract()

    expect_error(
        sequenza.fit(extract, chromosome.list = names(extract$segments)),
        "sex must be explicitly specified"
    )
    expect_error(
        sequenza.results(
            extract, cellularity = 1, ploidy = 2,
            chromosome.list = names(extract$segments),
            sample.id = "missing-sex",
            out.dir = tempfile("cnv002-missing-sex-")
        ),
        "sex must be explicitly specified"
    )
    expect_error(
        cnv002_prepare(extract, sex = "unknown"),
        "sex must be exactly one of"
    )
    expect_error(
        cnv002_prepare(extract, sex = "male", female = TRUE),
        "conflicts with"
    )

    legacy <- sequenza:::sequenza.prepare.results(
        extract, cellularity = 1, ploidy = 2, female = FALSE,
        chromosome.list = names(extract$segments)
    )
    expect_identical(legacy$sex, "male")
})

test_that("CNV-002 female results exclude Y under the diploid model", {
    observed <- cnv002_prepare(cnv002_extract(), sex = "female")

    expect_identical(observed$sex, "female")
    expect_identical(observed$segments$chromosome, c("chr1", "chrX"))
    expect_identical(observed$mutations$chromosome, c("chr1", "chrX"))
    expect_equal(observed$segments$CNn, c(2, 2))
    expect_equal(observed$mutations$CNn, c(2, 2))

    only.y.mutation <- cnv002_extract()
    only.y.mutation$mutations$chr1 <- data.frame()
    only.y.mutation$mutations$chrX <- data.frame()
    observed.only.y <- cnv002_prepare(only.y.mutation, sex = "female")
    expect_equal(nrow(observed.only.y$mutations), 0)
})

test_that("CNV-002 male X and Y results carry the haploid normal model", {
    observed <- cnv002_prepare(cnv002_extract(), sex = "male")
    sex.segments <- observed$segments$chromosome %in% c("chrX", "chrY")
    sex.mutations <- observed$mutations$chromosome %in% c("chrX", "chrY")

    expect_identical(observed$sex, "male")
    expect_equal(observed$segments$CNn[!sex.segments], 2)
    expect_equal(observed$segments$CNn[sex.segments], c(1, 1))
    expect_equal(observed$mutations$CNn[!sex.mutations], 2)
    expect_equal(observed$mutations$CNn[sex.mutations], c(1, 1))
    expect_true(all(is.na(observed$segments$A[sex.segments])))
    expect_true(all(is.na(observed$segments$B[sex.segments])))

    only.sex.mutations <- cnv002_extract()
    only.sex.mutations$mutations$chr1 <- data.frame()
    observed.only.sex <- cnv002_prepare(only.sex.mutations, sex = "male")
    expect_equal(observed.only.sex$mutations$CNn, c(1, 1))
})

test_that("CNV-002 aliases normalize to one canonical chromosome convention", {
    expect_identical(
        sequenza:::canonicalChrom(c("X", "Y")),
        c("chrX", "chrY")
    )
    expect_identical(
        sequenza:::canonicalChrom(c("chrX", "chrY")),
        c("chrX", "chrY")
    )

    prefixed <- cnv002_prepare(cnv002_extract(prefix = TRUE), sex = "male")
    prefix.free <- cnv002_prepare(
        cnv002_extract(prefix = FALSE), sex = "male"
    )
    expect_equal(prefix.free$segments, prefixed$segments)
    expect_equal(prefix.free$mutations, prefixed$mutations)
})

test_that("CNV-002 rejects mixed chromosome naming in one input", {
    expect_error(
        sequenza:::canonicalChrom(c("chrX", "Y")),
        "one consistent chr-prefix convention"
    )
    expect_error(
        cnv002_prepare(cnv002_extract(mixed = TRUE), sex = "male"),
        "one consistent chr-prefix convention"
    )
})

test_that("CNV-002 fitting and results retain matching sex provenance", {
    extract <- cnv002_extract()
    cp.table <- sequenza.fit(
        extract,
        sex = "male",
        chromosome.list = names(extract$segments),
        cellularity = 1,
        ploidy = 2,
        mc.cores = 1
    )

    expect_identical(attr(cp.table, "sex"), "male")
    expect_error(
        cnv002_prepare(extract, sex = "female", cp.table = cp.table),
        "does not match"
    )

    out.dir <- tempfile("cnv002-results-")
    dir.create(out.dir)
    on.exit(unlink(out.dir, recursive = TRUE), add = TRUE)
    observed <- sequenza.results(
        extract,
        cp.table = cp.table,
        sample.id = "cnv002",
        out.dir = out.dir,
        chromosome.list = names(extract$segments),
        sex = "male"
    )
    metadata <- read.delim(
        file.path(out.dir, "cnv002_metadata.tsv"),
        stringsAsFactors = FALSE
    )
    written.segments <- read.delim(
        file.path(out.dir, "cnv002_segments.txt"),
        stringsAsFactors = FALSE
    )

    expect_identical(observed$sex, "male")
    expect_identical(metadata$value[metadata$key == "sex"], "male")
    expect_true("CNn" %in% names(written.segments))
    expect_equal(
        written.segments$CNn[
            written.segments$chromosome %in% c("chrX", "chrY")
        ],
        c(1, 1)
    )
})
