sequenza.write.tsv <- function(x, file) {
    write.table(x, file = file, col.names = TRUE, row.names = FALSE,
        sep = "\t", quote = FALSE)
}

sequenza.cp.grid <- function(cp.table) {
    grid <- expand.grid(ploidy = cp.table$ploidy,
        cellularity = cp.table$cellularity,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    grid$lpp <- as.vector(cp.table$lpp)
    grid$scaled_rank_lpp <- rank(grid$lpp) / length(grid$lpp)
    grid
}

sequenza.bind_named_tables <- function(tables, chromosome.list,
    extra = data.frame()) {
    selected <- tables[chromosome.list]
    rows <- lapply(seq_along(selected), function(i) {
        tab <- selected[[i]]
        if (is.null(tab) || nrow(tab) < 1) {
            return(NULL)
        }
        chr <- names(selected)[i]
        if (is.null(chr) || !nzchar(chr)) {
            chr <- as.character(chromosome.list[i])
        }
        cbind(data.frame(chromosome = chr, stringsAsFactors = FALSE),
            extra[rep(1, nrow(tab)), , drop = FALSE], tab,
            stringsAsFactors = FALSE)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows) == 0) {
        return(data.frame())
    }
    res <- do.call(rbind, rows)
    row.names(res) <- NULL
    res
}

sequenza.window.tables <- function(sequenza.extract, chromosome.list) {
    ratio_raw <- sequenza.bind_named_tables(
        sequenza.extract$raw_ratio, chromosome.list,
        data.frame(ratio_type = "raw", stringsAsFactors = FALSE))
    ratio_adjusted <- sequenza.bind_named_tables(
        sequenza.extract$ratio, chromosome.list,
        data.frame(ratio_type = "gc_normalized", stringsAsFactors = FALSE))
    ratio <- rbind(ratio_raw, ratio_adjusted)
    row.names(ratio) <- NULL

    baf <- sequenza.bind_named_tables(sequenza.extract$BAF, chromosome.list)

    depth_raw_normal <- sequenza.bind_named_tables(
        sequenza.extract$depths$raw$normal, chromosome.list,
        data.frame(depth_type = "raw", sample = "normal",
            stringsAsFactors = FALSE))
    depth_raw_tumor <- sequenza.bind_named_tables(
        sequenza.extract$depths$raw$tumor, chromosome.list,
        data.frame(depth_type = "raw", sample = "tumor",
            stringsAsFactors = FALSE))
    depth_norm_normal <- sequenza.bind_named_tables(
        sequenza.extract$depths$norm$normal, chromosome.list,
        data.frame(depth_type = "gc_normalized", sample = "normal",
            stringsAsFactors = FALSE))
    depth_norm_tumor <- sequenza.bind_named_tables(
        sequenza.extract$depths$norm$tumor, chromosome.list,
        data.frame(depth_type = "gc_normalized", sample = "tumor",
            stringsAsFactors = FALSE))
    depth <- rbind(depth_raw_normal, depth_raw_tumor,
        depth_norm_normal, depth_norm_tumor)
    row.names(depth) <- NULL

    list(ratio = ratio, baf = baf, depth = depth)
}

sequenza.gc.one.table <- function(gc_list, sample, depth_type) {
    grid <- expand.grid(gc = gc_list$gc, depth = gc_list$depth,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    grid$count <- as.vector(gc_list$n)
    grid <- grid[grid$count > 0, , drop = FALSE]
    cbind(data.frame(depth_type = depth_type, sample = sample,
        stringsAsFactors = FALSE), grid, stringsAsFactors = FALSE)
}

sequenza.gc.table <- function(sequenza.extract) {
    rows <- list(
        sequenza.gc.one.table(sequenza.extract$gc$normal, "normal", "raw"),
        sequenza.gc.one.table(sequenza.extract$gc$tumor, "tumor", "raw"),
        sequenza.gc.one.table(sequenza.extract$gc_norm$normal, "normal",
            "gc_normalized"),
        sequenza.gc.one.table(sequenza.extract$gc_norm$tumor, "tumor",
            "gc_normalized")
    )
    res <- do.call(rbind, rows)
    row.names(res) <- NULL
    res
}

sequenza.prepare.results <- function(sequenza.extract, cp.table = NULL,
    cellularity = NULL, ploidy = NULL, female = NULL, CNt.max = 20,
    ratio.priority = FALSE, XY = c(X = "chrX", Y = "chrY"),
    chromosome.list = 1:24, sex = NULL) {

    sex.config <- sequenza.resolve.sex(sex = sex, female = female)
    sex <- sex.config$sex
    female <- sex.config$female
    XY <- sequenza.sex.chromosomes(XY)
    sequenza.extract <- sequenza.canonicalize.extract(sequenza.extract)
    chromosome.list <- sequenza.resolve.chromosome.list(
        sequenza.extract, chromosome.list
    )

    seg.tab <- do.call(rbind, sequenza.extract$segments[chromosome.list])
    seg.len <- (seg.tab$end.pos - seg.tab$start.pos) / 1e6
    avg.depth.ratio <- sequenza.extract$avg.depth.ratio
    cp.grid <- NULL
    cint <- NULL
    alt.sol <- NULL
    confints <- NULL

    if (is.null(cp.table) && (is.null(cellularity) || is.null(ploidy))) {
        stop("cp.table and/or cellularity and ploidy argument are required.")
    }

    if (!is.null(cp.table)) {
        fit.sex <- attr(cp.table, "sex", exact = TRUE)
        if (!is.null(fit.sex) && !identical(fit.sex, sex)) {
            stop("cp.table sex does not match result sex", call. = FALSE)
        }
        cp.grid <- sequenza.cp.grid(cp.table)
        cint <- get.ci(cp.table)
        if (is.null(cellularity)) {
            cellularity <- cint$max.cellularity
        }
        if (is.null(ploidy)) {
            ploidy <- cint$max.ploidy
        }
    }

    mut.tab <- na.exclude(do.call(rbind,
        sequenza.extract$mutations[chromosome.list]))
    excluded.chromosomes <- if (female) XY["Y"] else XY
    segs.is.xy <- seg.tab$chromosome %in% excluded.chromosomes
    if (nrow(mut.tab) > 0 && "chromosome" %in% names(mut.tab)) {
        mut.is.xy <- mut.tab$chromosome %in% excluded.chromosomes
    } else {
        mut.is.xy <- rep(FALSE, nrow(mut.tab))
    }

    cn.alleles <- baf.bayes(Bf = seg.tab$Bf[!segs.is.xy],
        CNt.max = CNt.max,
        depth.ratio = seg.tab$depth.ratio[!segs.is.xy],
        cellularity = cellularity, ploidy = ploidy,
        avg.depth.ratio = avg.depth.ratio,
        sd.ratio = seg.tab$sd.ratio[!segs.is.xy],
        weight.ratio = seg.len[!segs.is.xy],
        sd.Bf = seg.tab$sd.BAF[!segs.is.xy],
        weight.Bf = 1, ratio.priority = ratio.priority, CNn = 2)
    cn.alleles <- cbind(CNn = rep(2, sum(!segs.is.xy)), cn.alleles)
    seg.res <- cbind(seg.tab[!segs.is.xy, ], cn.alleles)
    if (!female && sum(segs.is.xy) >= 1) {
        cn.alleles <- baf.bayes(Bf = NA, CNt.max = CNt.max,
            depth.ratio = seg.tab$depth.ratio[segs.is.xy],
            cellularity = cellularity, ploidy = ploidy,
            avg.depth.ratio = avg.depth.ratio,
            sd.ratio = seg.tab$sd.ratio[segs.is.xy],
            weight.ratio = seg.len[segs.is.xy], sd.Bf = NA,
            weight.Bf = NA, ratio.priority = ratio.priority, CNn = 1)
        cn.alleles <- cbind(CNn = rep(1, sum(segs.is.xy)), cn.alleles)
        seg.xy <- cbind(seg.tab[segs.is.xy, ], cn.alleles)
        seg.res <- rbind(seg.res, seg.xy)
    }
    if (!is.numeric(seg.res$LPP) || any(!is.finite(seg.res$LPP))) {
        stop("segment copy-number inference produced a nonfinite posterior ",
            "score", call. = FALSE)
    }

    if (nrow(mut.tab) > 0) {
        if (any(!mut.is.xy)) {
            mut.alleles <- mufreq.bayes(mufreq = mut.tab$F[!mut.is.xy],
                CNt.max = CNt.max,
                depth.ratio = mut.tab$adjusted.ratio[!mut.is.xy],
                cellularity = cellularity, ploidy = ploidy,
                avg.depth.ratio = avg.depth.ratio, CNn = 2)
            mut.res <- cbind(mut.tab[!mut.is.xy, , drop = FALSE],
                mut.alleles)
        } else {
            mut.res <- cbind(mut.tab[FALSE, , drop = FALSE],
                data.frame(CNn = numeric(), CNt = numeric(),
                    Mt = numeric(), LPP = numeric()))
        }
        if (!female && sum(mut.is.xy) >= 1) {
            mut.alleles <- mufreq.bayes(mufreq = mut.tab$F[mut.is.xy],
                CNt.max = CNt.max,
                depth.ratio = mut.tab$adjusted.ratio[mut.is.xy],
                cellularity = cellularity, ploidy = ploidy,
                avg.depth.ratio = avg.depth.ratio, CNn = 1)
            mut.xy <- cbind(mut.tab[mut.is.xy, , drop = FALSE], mut.alleles)
            mut.res <- rbind(mut.res, mut.xy)
        }
    } else {
        mut.res <- mut.tab
    }

    barscn <- data.frame(size = seg.res$end.pos - seg.res$start.pos,
        CNt = seg.res$CNt)
    cn.sizes <- split(barscn$size, barscn$CNt)
    cn.sizes <- sapply(cn.sizes, "sum")

    if (!is.null(cp.table)) {
        confints <- data.frame(cellularity = c(cint$confint.cellularity[1],
            cint$max.cellularity[1], cint$confint.cellularity[2]),
            ploidy.estimate = c(cint$confint.ploidy[1], cint$max.ploidy[1],
                cint$confint.ploidy[2]),
            ploidy.mean.cn = weighted.mean(x = as.integer(names(cn.sizes)),
                w = cn.sizes))
        alt.sol <- alternative.cp.solutions(cp.table)
    }

    windows <- sequenza.window.tables(sequenza.extract, chromosome.list)
    gc.depth <- sequenza.gc.table(sequenza.extract)

    result.segs.is.xy <- if (female) {
        seg.res$chromosome == XY["Y"]
    } else {
        seg.res$chromosome %in% XY
    }

    list(segments = seg.res, mutations = mut.res, cp.grid = cp.grid,
        confints = confints, alternatives = alt.sol, windows = windows,
        gc.depth = gc.depth, cellularity = cellularity, ploidy = ploidy,
        cn.sizes = cn.sizes, avg.depth.ratio = avg.depth.ratio,
        segs.is.xy = result.segs.is.xy, chromosome.list = chromosome.list,
        cp.table = cp.table, sequenza.extract = sequenza.extract,
        sex = sex, female = female, CNt.max = CNt.max,
        ratio.priority = ratio.priority, XY = XY)
}

sequenza.result.metadata <- function(result, sample.id) {
    data.frame(key = c("sample_id", "sequenza_version", "created_at",
            "cellularity", "ploidy", "avg_depth_ratio", "sex", "female",
            "CNt_max", "ratio_priority"),
        value = as.character(c(sample.id, packageVersion("sequenza"), date(),
            result$cellularity, result$ploidy, result$avg.depth.ratio,
            result$sex, result$female, result$CNt.max,
            result$ratio.priority)),
        stringsAsFactors = FALSE)
}

sequenza.write.core.results <- function(result, sample.id, out.dir) {
    if (!is.numeric(result$segments$LPP) ||
        any(!is.finite(result$segments$LPP))) {
        stop("refusing to write a nonfinite segment posterior score",
            call. = FALSE)
    }
    make_filename <- function(x) {
        file.path(out.dir, paste(sample.id, x, sep = "_"))
    }

    sequenza.write.tsv(result$segments, make_filename("segments.txt"))
    sequenza.write.tsv(result$mutations, make_filename("mutations.txt"))
    sequenza.write.tsv(result$windows$ratio, make_filename("ratio_windows.tsv"))
    sequenza.write.tsv(result$windows$baf, make_filename("baf_windows.tsv"))
    sequenza.write.tsv(result$windows$depth, make_filename("depth_windows.tsv"))
    sequenza.write.tsv(result$gc.depth, make_filename("gc_depth.tsv"))
    sequenza.write.tsv(sequenza.result.metadata(result, sample.id),
        make_filename("metadata.tsv"))

    if (!is.null(result$cp.grid)) {
        sequenza.write.tsv(result$cp.grid, make_filename("cp_lpp_grid.tsv"))
    }
    if (!is.null(result$confints)) {
        sequenza.write.tsv(result$confints, make_filename("confints_CP.txt"))
    }
    if (!is.null(result$alternatives)) {
        sequenza.write.tsv(result$alternatives,
            make_filename("alternative_solutions.txt"))
    }

    file_conn <- file(make_filename("sequenza_log.txt"))
    writeLines(c(date(), paste("Sequenza version:",
        packageVersion("sequenza"), sep = " ")), file_conn)
    close(file_conn)
}

sequenza.results <- function(sequenza.extract, cp.table = NULL,
    sample.id, out.dir = getwd(), cellularity = NULL, ploidy = NULL,
    female = NULL, CNt.max = 20, ratio.priority = FALSE,
    XY = c(X = "chrX", Y = "chrY"), chromosome.list = 1:24,
    make.plots = FALSE, sex = NULL) {
    sex.config <- sequenza.resolve.sex(sex = sex, female = female)
    sex <- sex.config$sex
    female <- NULL

    if (!file.exists(out.dir)) {
        dir.ok <- dir.create(path = out.dir, recursive = TRUE)
        if (!dir.ok) {
            stop("Directory does not exist and cannot be created: ", out.dir)
        }
    }

    result <- sequenza.prepare.results(sequenza.extract = sequenza.extract,
        cp.table = cp.table, cellularity = cellularity, ploidy = ploidy,
        female = female, CNt.max = CNt.max, ratio.priority = ratio.priority,
        XY = XY, chromosome.list = chromosome.list, sex = sex)
    sequenza.write.core.results(result = result, sample.id = sample.id,
        out.dir = out.dir)

    if (isTRUE(make.plots)) {
        sequenza.results.plots(sequenza.extract = sequenza.extract,
            cp.table = cp.table, sample.id = sample.id, out.dir = out.dir,
            cellularity = cellularity, ploidy = ploidy, female = female,
            CNt.max = CNt.max, ratio.priority = ratio.priority, XY = XY,
            chromosome.list = chromosome.list, result = result,
            sex = result$sex)
    }

    invisible(result)
}

sequenza.results.plots <- function(sequenza.extract, cp.table = NULL,
    sample.id, out.dir = getwd(), cellularity = NULL, ploidy = NULL,
    female = NULL, CNt.max = 20, ratio.priority = FALSE,
    XY = c(X = "chrX", Y = "chrY"), chromosome.list = 1:24,
    result = NULL, sex = NULL) {
    if (is.null(result)) {
        sex.config <- sequenza.resolve.sex(sex = sex, female = female)
        sex <- sex.config$sex
        female <- NULL
    } else {
        if (is.null(result$sex)) {
            stored.sex <- sequenza.resolve.sex(
                female = result$female
            )$sex
        } else {
            stored.sex <- result$sex
        }
        if (!is.null(sex) || !is.null(female)) {
            requested.sex <- sequenza.resolve.sex(
                sex = sex, female = female
            )$sex
            if (!identical(requested.sex, stored.sex)) {
                stop("plot sex does not match result sex", call. = FALSE)
            }
        }
        result$sex <- stored.sex
    }

    if (!file.exists(out.dir)) {
        dir.ok <- dir.create(path = out.dir, recursive = TRUE)
        if (!dir.ok) {
            stop("Directory does not exist and cannot be created: ", out.dir)
        }
    }
    sequenza.require.plotting_deps()

    if (is.null(result)) {
        result <- sequenza.prepare.results(sequenza.extract = sequenza.extract,
            cp.table = cp.table, cellularity = cellularity, ploidy = ploidy,
            female = female, CNt.max = CNt.max,
            ratio.priority = ratio.priority, XY = XY,
            chromosome.list = chromosome.list, sex = sex)
    }

    make_filename <- function(x) {
        file.path(out.dir, paste(sample.id, x, sep = "_"))
    }
    cp.file <- make_filename("CP_contours.pdf")
    chrw.file <- make_filename("chromosome_view.pdf")
    depths.file <- make_filename("chromosome_depths.pdf")
    gc.file <- make_filename("gc_plots.pdf")
    geno.file <- make_filename("genome_view.pdf")
    cn.file <- make_filename("CN_bars.pdf")
    fit.file <- make_filename("model_fit.pdf")
    afit.file <- make_filename("alternative_fit.pdf")

    seg.tab <- do.call(rbind,
        result$sequenza.extract$segments[result$chromosome.list])

    pdf(gc.file, width = 10, height = 5)
    par(mfrow = c(1, 2))
    gc.summary.plot(result$sequenza.extract$gc$normal,
        mean.col = "lightsalmon", median.col = "lightgreen", las = 1,
        xlab = "GC %", ylab = "Depth", zlab = "N",
        main = "GC vs raw depth in the normal sample")
    gc.summary.plot(result$sequenza.extract$gc_norm$normal,
        mean.col = "lightsalmon", median.col = "lightgreen", las = 1,
        xlab = "GC %", ylab = "Depth", zlab = "N",
        main = "GC vs normalized depth in the normal sample")
    gc.summary.plot(result$sequenza.extract$gc$tumor,
        mean.col = "lightsalmon", median.col = "lightgreen", las = 1,
        xlab = "GC %", ylab = "Depth", zlab = "N",
        main = "GC vs raw depth in the tumor sample")
    gc.summary.plot(result$sequenza.extract$gc_norm$tumor,
        mean.col = "lightsalmon", median.col = "lightgreen", las = 1,
        xlab = "GC %", ylab = "Depth", zlab = "N",
        main = "GC vs normalized depth in the tumor sample")
    dev.off()

    pdf(depths.file, height = 10, width = 15)
    for (i in unique(seg.tab$chromosome)) {
        max_coord_chr_i <- max(result$sequenza.extract$ratio[[i]]$end)
        par(mfcol = c(3, 2), xaxt = "n", mar = c(0, 4, 3, 0),
            oma = c(5, 0, 4, 0))
        plotWindows(result$sequenza.extract$depths$raw$normal[[i]],
            ylab = "normal depth", ylim = c(0, 2.5),
            main = paste("raw", i, sep = " "))
        plotWindows(result$sequenza.extract$depths$raw$tumor[[i]],
            ylab = "tumor depth", ylim = c(0, 2.5))
        plotWindows(result$sequenza.extract$raw_ratio[[i]],
            ylab = "depth ratio", ylim = c(0, 2.5))
        par(xaxt = "s")
        axis(labels = as.character(round(seq(0, max_coord_chr_i / 1e6,
                by = 10), 0)), side = 1, line = 0,
            at = seq(0, max_coord_chr_i, by = 1e7), outer = FALSE,
            cex = par("cex.axis") * par("cex"))
        mtext("Position (Mb)", side = 1, line = 3, outer = FALSE,
            cex = par("cex.lab") * par("cex"))
        par(xaxt = "n")
        plotWindows(result$sequenza.extract$depths$norm$normal[[i]],
            ylab = "normal depth", ylim = c(0, 2.5),
            main = paste("normalized", i, sep = " "))
        plotWindows(result$sequenza.extract$depths$norm$tumor[[i]],
            ylab = "tumor depth", ylim = c(0, 2.5))
        plotWindows(result$sequenza.extract$ratio[[i]],
            ylab = "depth ratio", ylim = c(0, 2.5))
        par(xaxt = "s")
        axis(labels = as.character(round(seq(0, max_coord_chr_i / 1e6,
                by = 10), 0)), side = 1, line = 0,
            at = seq(0, max_coord_chr_i, by = 1e7), outer = FALSE,
            cex = par("cex.axis") * par("cex"))
        mtext("Position (Mb)", side = 1, line = 3, outer = FALSE,
            cex = par("cex.lab") * par("cex"))
    }
    dev.off()

    if (!is.null(result$cp.table)) {
        pdf(cp.file)
        cp.plot(result$cp.table)
        cp.plot.contours(result$cp.table, add = TRUE,
            likThresh = c(0.95), col = "red", pch = 20)
        points(x = result$ploidy, y = result$cellularity, pch = 5)
        text(x = result$ploidy, y = result$cellularity,
            labels = "Selected solution", pos = 3, offset = 0.5)
        dev.off()
    }

    pdf(chrw.file)
    for (i in unique(result$segments$chromosome)) {
        segment.normal.cn <- unique(result$segments$CNn[
            result$segments$chromosome == i
        ])
        if (length(segment.normal.cn) == 1L) {
            CNn <- segment.normal.cn
        } else if (!result$female && canonicalChrom(i) %in% result$XY) {
            CNn <- 1
        } else {
            CNn <- 2
        }
        chromosome.view(mut.tab = result$sequenza.extract$mutations[[i]],
            baf.windows = result$sequenza.extract$BAF[[i]],
            ratio.windows = result$sequenza.extract$ratio[[i]],
            cellularity = result$cellularity, ploidy = result$ploidy,
            main = i, segments = result$segments[
                result$segments$chromosome == i, ],
            avg.depth.ratio = result$avg.depth.ratio, CNn = CNn,
            min.N.ratio = 1)
    }
    dev.off()

    pdf(geno.file, height = 5, width = 15)
    if (sum(!is.na(result$segments$A)) > 0) {
        genome.view(result$segments)
    }
    genome.view(result$segments, "CN")
    plotRawGenome(result$sequenza.extract, cellularity = result$cellularity,
        ploidy = result$ploidy, mirror.BAF = TRUE)
    dev.off()

    pdf(cn.file)
    barplot(round(result$cn.sizes / sum(result$cn.sizes) * 100),
        names = names(result$cn.sizes), las = 1, ylab = "Percentage (%)",
        xlab = "Copy number")
    dev.off()

    pdf(fit.file, width = 6, height = 6)
    baf.model.view(cellularity = result$cellularity, ploidy = result$ploidy,
        segs = result$segments[!result$segs.is.xy, , drop = FALSE])
    dev.off()

    if (!is.null(result$alternatives)) {
        pdf(afit.file)
        for (sol in 1:nrow(result$alternatives)) {
            baf.model.view(cellularity = result$alternatives$cellularity[sol],
                ploidy = result$alternatives$ploidy[sol],
                segs = result$segments[!result$segs.is.xy, , drop = FALSE])
        }
        dev.off()
    }

    invisible(result)
}
