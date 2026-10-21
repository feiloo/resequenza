#!/usr/bin/env Rscript
# Deterministic base-R tests, with pinned upstream functions as a separate oracle.
local({
args <- commandArgs(trailingOnly = TRUE)
fixture <- if (length(args)) normalizePath(args[1L], mustWork = TRUE) else
    file.path("fixtures", "scarhrd-upstream")
hashes <- utils::read.table(file.path(fixture, "MD5SUMS"), colClasses = "character")
actual <- unname(tools::md5sum(file.path(fixture, hashes[[2L]])))
stopifnot(identical(actual, hashes[[1L]]))
upstream <- new.env(parent = baseenv())
upstream$setNames <- stats::setNames
upstream$read.table <- utils::read.table
upstream$write.table <- utils::write.table
for (file in list.files(fixture, pattern = "[.]R$", full.names = TRUE)) {
    sys.source(file, envir = upstream)
}
load(file.path(fixture, "sysdata.rda"), envir = upstream)
blocks <- 0L
assertions <- 0L
eq <- function(actual, expected) {
    assertions <<- assertions + 1L
    if (!isTRUE(all.equal(actual, expected, check.attributes = FALSE))) {
        stop("Expected ", paste(expected, collapse = ","), "; observed ",
            paste(actual, collapse = ","))
    }
}
error <- function(expr, pattern) {
    text <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
    eq(!is.na(text) && grepl(pattern, text), TRUE)
}
test <- function(name, expr) {
    force(expr)
    blocks <<- blocks + 1L
    cat("PASS ", name, "\n", sep = "")
}
seg <- function(start, end, a, b, chrom = "chr1", sample = "sample") {
    data.frame(SampleID = sample, Chromosome = chrom, Start_position = start,
        End_position = end, total_cn = a + b, A_cn = a, B_cn = b)
}
ascat <- function(x) data.frame(sample = x$SampleID, chr = x$Chromosome,
    startpos = x$Start_position, endpos = x$End_position,
    nMajor = x$A_cn, nMinor = x$B_cn)
score <- function(x, assembly = "hg38") suppressWarnings(hrd_score(x, assembly, TRUE))
metrics <- function(x) unlist(x[, c("HRD_LOH", "TAI", "LST", "HRD_sum")], use.names = FALSE)
oracle <- function(x, assembly = "grch38") {
    # Build the documented internal layout explicitly; the public upstream
    # generic-file wrapper mistakenly leaves A_cn in its total-CN column.
    s <- data.frame(sample = x$SampleID, chrom = x$Chromosome,
        start = x$Start_position, end = x$End_position, probes = 1,
        total = x$total_cn, major = x$A_cn, minor = x$B_cn, ploidy = 2, fraction = 1)
    s <- upstream$preprocess.hrd(s)
    cent <- upstream[[paste0("chrominfo_", assembly)]]
    values <- c(unname(upstream$calc.hrd(s, sizelimit1 = 15e6)),
        unname(upstream$calc.ai_new(s, cent)[, 1L]),
        unname(upstream$calc.lst(s, cent)))
    c(values, sum(values))
}
original <- utils::read.delim(file.path(fixture, "test2.txt"))
# Explicit TEST-ONLY derivative: never silently repair production inputs.
valid <- original[-167L, ] # upstream row 167 has start > end
valid$Start_position[valid$Chromosome == "chr7" & valid$Start_position == 95971510] <- 95971511

test("pinned reference data exactly matches upstream for both assemblies", {
    for (assembly in c("grch37", "grch38")) {
        eq(unname(as.matrix(.hrd_centromeres(assembly))),
            unname(as.matrix(upstream[[paste0("chrominfo_", assembly)]][1:22, 2:3])))
    }
})
test("upstream published example is reproduced but invalid coordinates are rejected", {
    tmp <- tempfile("hrd-upstream-")
    dir.create(tmp)
    upstream_result <- upstream$scar_score(file.path(fixture, "test2.txt"), outputdir = tmp)
    unlink(tmp, recursive = TRUE)
    eq(as.numeric(upstream_result), c(25, 35, 33, 93))
    error(hrd_score(original, "hg38"), "reversed")
    error(hrd_score(original[-167L, ], "hg38"), "overlapping")
    eq(metrics(hrd_score(valid, "hg38")), c(25, 35, 33, 93))
    for (assembly in c("grch37", "grch38")) {
        eq(metrics(hrd_score(valid, assembly)), oracle(.hrd_normalize(valid, "1-based-closed"), assembly))
    }
})
test("LOH has a strict 15 Mb boundary and excludes deletion/whole chromosome", {
    x <- seg(c(1, 16e6), c(15e6 + 1, 200e6), c(2, 1), c(0, 1))
    eq(score(x)$HRD_LOH, 0)
    x$End_position[1L] <- 15e6 + 2
    eq(score(x)$HRD_LOH, 1)
    eq(score(seg(1, 200e6, 2, 0))$HRD_LOH, 0)
    eq(metrics(score(seg(1, 200e6, 0, 0))), c(0, 0, 0, 0))
    x$A_cn[1L] <- x$total_cn[1L] <- 0
    eq(score(x)$HRD_LOH, 0)
})
test("LOH merges contiguous loss despite different major CN and accepts allele swaps", {
    x <- seg(c(1, 10e6 + 2, 20e6 + 3), c(10e6 + 1, 20e6 + 2, 200e6),
        c(2, 3, 1), c(0, 0, 1))
    eq(score(x)$HRD_LOH, 1)
    swap <- x
    swap$A_cn <- x$B_cn
    swap$B_cn <- x$A_cn
    eq(metrics(score(swap)), metrics(score(x)))
})
test("LST >=10 Mb lengths and strictly <3 Mb gaps", {
    x <- seg(c(1, 10e6 + 2), c(10e6 + 1, 20e6 + 2), c(2, 3), c(0, 1))
    eq(.hrd_arm_lst(x), 1)
    x$End_position[1L] <- 10e6
    eq(.hrd_arm_lst(x), 0)
    x <- seg(c(1, 13e6 + 1), c(10e6 + 1, 23e6 + 1), c(2, 3), c(0, 1))
    eq(.hrd_arm_lst(x), 0)
    x$Start_position[2L] <- x$Start_position[2L] - 1
    eq(.hrd_arm_lst(x), 1)
})
test("LST short-segment removal, remerging, and empty arms", {
    x <- seg(c(1, 20e6 + 2, 22e6 + 3), c(20e6 + 1, 22e6 + 2, 42e6 + 3),
        c(2, 1, 3), c(0, 1, 1))
    eq(.hrd_arm_lst(x), 1)
    x$A_cn[3L] <- 2
    x$B_cn[3L] <- 0
    eq(.hrd_arm_lst(x), 0)
    eq(.hrd_arm_lst(seg(1, 100, 1, 1)), 0)
    cutoff <- seg(c(1, 6000002, 9000002, 15000003),
        c(6000001, 9000001, 15000002, 35000003), c(2, 1, 2, 3), c(0, 1, 0, 1))
    eq(.hrd_arm_lst(cutoff), 1) # <3 Mb removed; the 6 Mb flanks merge
    cutoff$End_position[2:4] <- cutoff$End_position[2:4] + 1
    cutoff$Start_position[3:4] <- cutoff$Start_position[3:4] + 1
    eq(.hrd_arm_lst(cutoff), 0) # exactly 3 Mb retained; 6 Mb flanks stay separate
    eq(score(seg(c(1, 20e6 + 2), c(20e6 + 1, 40e6 + 2), c(2, 3), c(0, 1)))$LST, 1)
    eq(score(seg(c(180e6, 200e6 + 1), c(200e6, 230e6), c(2, 3), c(0, 1)))$LST, 1)
})
test("TAI telomeres, whole chromosome and centromere boundaries", {
    x <- seg(c(1, 40e6 + 1, 180e6 + 1), c(40e6, 180e6, 248e6), c(2, 1, 2), c(0, 1, 0))
    eq(score(x)$TAI, 2)
    eq(score(seg(1, 248e6, 2, 0))$TAI, 0)
    x$End_position[1L] <- 1217e5
    x$Start_position[2L] <- 1217e5 + 1
    eq(score(x)$TAI, 1)
    x$End_position[2L] <- 1251e5 - 1
    x$Start_position[3L] <- 1251e5
    eq(score(x)$TAI, 0)
})
test("TAI >=1 Mb filter and no eligible segments", {
    x <- seg(c(1, 1e6 + 2), c(1e6 + 1, 200e6), c(2, 1), c(0, 1))
    eq(score(x)$TAI, 1)
    x$End_position[1L] <- 1e6
    eq(score(x)$TAI, 0)
    eq(metrics(score(seg(c(1, 102), c(100, 202), c(2, 1), c(0, 1)))), c(0, 0, 0, 0))
})
test("TAI uses total CN, not the upstream generic wrapper's A-column bug", {
    x <- seg(c(1, 20e6 + 1, 200e6 + 1), c(20e6, 200e6, 248e6), c(1, 2, 1), c(1, 1, 1))
    eq(score(x)$TAI, 2)
    eq(metrics(score(x)), oracle(x))
    bad <- data.frame(x[, 1:4], probes = x$total_cn, total = x$A_cn,
        major = x$A_cn, minor = x$B_cn, ploidy = 2, fraction = 1)
    eq(unname(upstream$calc.ai_new(upstream$preprocess.hrd(bad), upstream$chrominfo_grch38)[, 1L]), 0)
})
test("multi-sample scoring is independent, sorted and stable under row/allele permutation", {
    normal <- seg(1, .hrd_centromeres("hg38")$end + 3e7, 1, 1,
        paste0("chr", 1:22), "normal")
    x <- rbind(valid[, .hrd_columns], normal)
    result <- hrd_score(x, "hg38")
    eq(metrics(result[result$SampleID == "normal", ]), c(0, 0, 0, 0))
    eq(metrics(result[result$SampleID != "normal", ]), c(25, 35, 33, 93))
    set.seed(8)
    eq(hrd_score(x[sample(nrow(x)), ], "hg38"), result)
    x$Chromosome <- sub("chr", "", x$Chromosome)
    eq(hrd_score(x, "GRCh38"), result)
    x$Start_position <- x$Start_position - 1
    eq(hrd_score(x, "hg38", coordinates = "0-based-half-open"), result)
})
test("modal-CN ties are deterministic under shuffled input", {
    x <- seg(c(1, 20e6 + 2, 140e6), c(20e6 + 1, 40e6 + 2, 160e6), c(1, 2, 3), c(1, 1, 0))
    eq(metrics(score(x)), oracle(x))
    eq(metrics(score(x[3:1, ])), metrics(score(x)))
})
test("missing, fractional, inconsistent, nonfinite and unsupported inputs fail", {
    x <- seg(1, 200e6, 1, 1)
    error(hrd_score(x, "hg38"), "missing autosomes")
    error(hrd_score(x, "mm10", TRUE), "assembly")
    error(hrd_score(x, "hg38", NA), "allow_partial")
    error(hrd_score(x, "hg38", TRUE, "BED"), "coordinates")
    error(score(x[FALSE, ]), "non-empty")
    error(score(x[, -5]), "missing columns")
    error(score(cbind(x, total_cn = 2)), "duplicate column")
    for (column in c("Start_position", "End_position", "total_cn", "A_cn", "B_cn")) {
        for (value in c(NA, NaN, Inf, -1, 0.5, "not-a-number")) {
            invalid <- x
            invalid[[column]] <- value
            error(score(invalid), "finite integers")
        }
    }
    x$total_cn <- 3
    error(score(x), "total_cn must equal")
    x$total_cn <- 2
    x$Chromosome <- "chrM"
    error(score(x), "unsupported chromosome")
    x$Chromosome <- "chr1"
    x$SampleID <- " sample"
    error(score(x), "SampleID")
})
test("single-base interval, factors, duplicate intervals, and empty BED intervals", {
    x <- seg(1, 1, 1, 1)
    eq(metrics(score(x)), c(0, 0, 0, 0))
    factor_x <- as.data.frame(lapply(x, factor))
    eq(score(factor_x), score(x))
    error(score(rbind(x, x)), "overlapping")
    error(hrd_score(x, "hg38", TRUE, "0-based-half-open"), "reversed or empty")
})
test("sex chromosomes excluded with counts; missing sex allele calls permitted", {
    male <- rbind(valid[, .hrd_columns], seg(c(1, 1), c(1000, 1000), c(NA, NA), c(NA, NA), c("23", "Y")))
    male$SampleID <- "male"
    result <- hrd_score(male, "hg38")
    eq(metrics(result), c(25, 35, 33, 93))
    eq(result$n_excluded_sex_segments, 2)
    error(score(seg(1, 1000, NA, NA, "X")), "no autosomal")
})
test("partial scoring warns and is explicitly labelled", {
    warning <- NULL
    result <- withCallingHandlers(hrd_score(seg(1, 200e6, 1, 1), "hg38", TRUE),
        warning = function(w) { warning <<- conditionMessage(w); invokeRestart("muffleWarning") })
    eq(grepl("not a genome-wide", warning), TRUE)
    eq(result$scope, "partial_autosomes")
    eq(result$n_autosomes, 1)
    eq(length(strsplit(result$missing_autosomes, ",")[[1L]]), 21)
})
test("sequenza adapter is a pure named-column transformation", {
    x <- data.frame(chromosome = valid$Chromosome, start.pos = valid$Start_position,
        end.pos = valid$End_position, CNt = valid$total_cn, A = valid$A_cn, B = valid$B_cn,
        ignored = 99)
    eq(hrd_score(hrd_from_sequenza(x, "SamplePatient1"), "hg38"), hrd_score(valid, "hg38"))
    error(hrd_from_sequenza(x, NULL), "sample_id")
    error(hrd_from_sequenza(x[, -4L], "sample"), "missing columns")
})
test("ASCAT adapter preserves calls, sample identities and scores on both assemblies", {
    normal <- seg(1, 150e6, 1, 1, paste0("chr", 1:22), "001")
    x <- rbind(valid[, .hrd_columns], normal,
        seg(c(1, 1), c(1000, 1000), NA, NA, c("23", "chrY"), "001"))
    input <- ascat(x)
    input$nAraw <- 0.5 # Raw estimates and other extra columns are ignored.
    input$purity <- 0.7
    input <- input[, rev(names(input))]
    adapted <- hrd_from_ascat(input)
    eq(names(adapted), .hrd_columns)
    eq(adapted$SampleID, x$SampleID)
    eq(adapted$total_cn, x$total_cn)
    for (assembly in c("grch37", "grch38")) {
        eq(hrd_score(adapted, assembly), hrd_score(x, assembly))
        factors <- as.data.frame(lapply(input, factor))
        eq(hrd_score(hrd_from_ascat(factors), assembly), hrd_score(x, assembly))
    }
})
test("ASCAT does not repair missing, fractional, invalid or overlapping calls", {
    x <- ascat(seg(1, 200e6, 1, 1))
    error(hrd_from_ascat(x[FALSE, ]), "non-empty")
    error(hrd_from_ascat(x[, -6L]), "missing columns.*nMinor")
    error(hrd_from_ascat(cbind(x, nMajor = 1)), "duplicate column")
    error(hrd_from_ascat(data.frame(AberrantCellFraction = 0.7, Ploidy = 2)), "missing columns")
    error(hrd_score(hrd_from_ascat(x), "hg38"), "missing autosomes")
    error(score(hrd_from_ascat(rbind(x, x))), "overlapping")
    for (column in c("nMajor", "nMinor")) {
        for (value in c(NA, NaN, Inf, -1, 0.5, 201, "not-a-number")) {
            invalid <- x
            invalid[[column]] <- value
            error(score(hrd_from_ascat(invalid)), "finite integers")
        }
    }
    x$nMajor <- x$nMinor <- 0.5 # An integer total cannot hide fractional alleles.
    error(score(hrd_from_ascat(x)), "finite integers")
})
test("seeded synthetic genomes agree with upstream internals on both assemblies", {
    for (assembly in c("grch37", "grch38")) {
        for (seed in 1:12) {
            set.seed(seed)
            cent <- .hrd_centromeres(assembly)
            genome <- do.call(rbind, lapply(1:22, function(chrom) {
                p <- round(seq(1, cent$start[chrom] - 1, length.out = 7))
                q <- round(seq(cent$end[chrom] + 1, cent$end[chrom] + 3e7, length.out = 7))
                starts <- c(p[-length(p)], q[-length(q)])
                ends <- c(p[-1L] - 1, q[-1L] - 1)
                seg(starts, ends, sample(1:5, 12, TRUE), sample(0:3, 12, TRUE), paste0("chr", chrom))
            }))
            eq(metrics(hrd_score(genome, assembly)), oracle(genome, assembly))
        }
    }
})
eq(any(c("sequenza", "copynumber", "data.table") %in% loadedNamespaces()), FALSE)
cat(sprintf("PASS %d blocks / %d assertions; no third-party R dependencies loaded\n", blocks, assertions))
}, envir = new.env(parent = asNamespace("scarHRDcore")))
