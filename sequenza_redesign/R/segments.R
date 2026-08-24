extract_breaks <- function(data, data_het, ratio, baf, breaks, gamma, kmin,
    gamma.pcf, kmin.pcf, assembly, chromosome,
    method = c("het", "full", "fast")) {
    method_list <- c("het", "full", "fast")
    if (is.null(breaks)) {
        if (method %in% method_list) {
            if (method == "fast"){
                breaks <- breaks_fast(ratio_win = ratio, baf_win = baf,
                    gamma = gamma, kmin = kmin, chr = chromosome,
                    assembly = assembly)
            } else {
                breaks <- breaks_het(data = data_het, gamma = gamma,
                    kmin = kmin, assembly = assembly)
            }
            if (method == "full") {
                breaks <- breaks_full(data = data, gamma = gamma.pcf,
                    kmin = kmin.pcf, assembly, breaks.het = breaks)
            }
        } else {
            stop("Available methods are \'full\', \'het\' and \'fast\'.")
        }
    }
    breaks
}


breaks_het <- function(data, gamma, kmin, assembly){
    try(
        find.breaks(data, gamma = gamma, assembly = assembly,
            kmin = kmin, baf.thres = c(0, 0.5)),
    silent = FALSE)
}

breaks_full <- function(data, gamma, kmin,
    assembly, breaks.het = NULL) {
    merge.breaks <- function (breaks, breaks.het) {
        merged.breaks <- unique(sort(c(breaks$start.pos,
            breaks$end.pos, breaks.het$start.pos, breaks.het$end.pos)))
        merged.breaks <- merged.breaks[diff(merged.breaks) > 1]
        merged.start <- merged.breaks
        merged.start[-1] <- merged.start[-1] + 1
        breaks <- data.frame(chrom = unique(breaks$chrom),
            start.pos = merged.start[- (length(merged.start))],
            end.pos = merged.breaks[-1])
    }
    breaks <- find.breaks(data, gamma = gamma, kmin = kmin,
        assembly = assembly, seg.algo = "pcf")
    if (!is.null(breaks.het)) {
        chr.p <- merge.breaks(breaks[breaks$arm == "p", ],
            breaks.het[breaks.het$arm == "p", ])
        chr.q <- merge.breaks(breaks[breaks$arm == "q", ],
            breaks.het[breaks.het$arm == "q", ])
        breaks <- rbind(chr.p, chr.q)
    }
    breaks
}

breaks_fast <- function(ratio_win, baf_win, chr, gamma, kmin, assembly) {
    if (length(chr) != 1L) {
        stop("breaks_fast requires exactly one chromosome", call. = FALSE)
    }
    prefixed <- usesChrPrefix(chr)
    numeric.chr <- numericChrom(chr)
    BAF <- data.frame(chrom = numeric.chr,
        pos = c(baf_win[[1]]$start, tail(baf_win[[1]]$end, n = 1)),
        s1 = c(baf_win[[1]]$mean, tail(baf_win[[1]]$mean, n = 1)))
    logR <- data.frame(chrom = numeric.chr,
        pos = c(ratio_win[[1]]$start, tail(ratio_win[[1]]$end, n = 1)),
        s1 = c(log2(ratio_win[[1]]$mean),
            log2(tail(ratio_win[[1]]$mean, n = 1))))
    not.cover <- is.na(logR$s1) & is.na(BAF$s1)
    BAF  <- BAF[!not.cover, ]
    logR <- logR[!not.cover, ]
    logR.wins <- winsorize(logR, verbose = FALSE, assembly = assembly)
    allele.seg <- aspcf(logR = logR.wins, BAF = BAF,
        baf.thres = c(0, 0.5), verbose = FALSE,
        gamma = gamma, kmin = kmin, assembly = assembly)
    if (prefixed) {
        allele.seg$chrom <- formatChrom(allele.seg$chrom, prefix = TRUE)
    }
    breaks   <- allele.seg[, c("chrom", "start.pos", "end.pos")]
    not.uniq <- which(breaks$end.pos == c(breaks$start.pos[-1], 0))
    breaks$end.pos[not.uniq] <- breaks$end.pos[not.uniq] - 1
    breaks
}


find.breaks <- function(seqz.baf, gamma = 80, kmin = 10,
    baf.thres = c(0, 0.5), verbose = FALSE, seg.algo = "aspcf",
    assembly = "hg38", ...) {
    prefixed <- usesChrPrefix(seqz.baf$chromosome)
    chromosome <- numericChrom(seqz.baf$chromosome)
    logR = data.frame(chrom = chromosome,
        pos = seqz.baf$position,
        s1 = log2(seqz.baf$adjusted.ratio))
    logR.wins <- winsorize(logR, verbose = verbose, assembly = assembly)
    if (seg.algo == "aspcf"){
        BAF = data.frame(chrom = chromosome,
            pos = seqz.baf$position,
            s1 = seqz.baf$Bf)
        allele.seg <- aspcf(logR = logR.wins,
            BAF = BAF, baf.thres = baf.thres, verbose = verbose,
            gamma = gamma, kmin = kmin, assembly = assembly, ...)
    } else if (seg.algo == "pcf") {
        allele.seg <- pcf(data = logR.wins, verbose = verbose,
            gamma = gamma, kmin = kmin, assembly = assembly, ...)
    } else {
      stop("Segmentation algorithm must be either \'aspcf\' or \'pcf\'.")
    }
    if (prefixed) {
        allele.seg$chrom <- formatChrom(allele.seg$chrom, prefix = TRUE)
    }
    breaks   <- allele.seg[, c("chrom", "start.pos", "end.pos", "arm")]
    not.uniq <- which(breaks$end.pos == c(breaks$start.pos[-1],0))
    breaks$end.pos[not.uniq] <- breaks$end.pos[not.uniq] - 1
    breaks
}

segment.breaks <- function(seqz.tab, breaks, min.reads.baf = 1,
    weighted.mean = TRUE) {
    ratio.valid <- is.finite(seqz.tab$adjusted.ratio)
    if (weighted.mean) {
        ratio.valid <- ratio.valid & is.finite(seqz.tab$depth.normal) &
            seqz.tab$depth.normal > 0
        seqz.tab$w.r <- NA_real_
        seqz.tab$rw <- NA_real_
        seqz.tab$w.r[ratio.valid] <- sqrt(seqz.tab$depth.normal[ratio.valid])
        seqz.tab$rw[ratio.valid] <- seqz.tab$adjusted.ratio[ratio.valid] *
            seqz.tab$w.r[ratio.valid]
    }
    seqz.tab$ratio.valid <- ratio.valid

    finite.sd <- function(x) {
        value <- sd(x)
        if (is.finite(value)) value else NA_real_
    }
    finite.mean <- function(x) {
        if (length(x) == 0) return(NA_real_)
        value <- mean(x)
        if (is.finite(value)) value else NA_real_
    }
    validate.intervals <- function(intervals, chromosome) {
        if (nrow(intervals) == 0) {
            stop("no segment intervals for chromosome ", chromosome,
                call. = FALSE)
        }
        if (!is.numeric(intervals$start.pos) ||
            !is.numeric(intervals$end.pos)) {
            stop("segment interval coordinates must be numeric for chromosome ",
                chromosome, call. = FALSE)
        }
        if (any(!is.finite(intervals$start.pos)) ||
            any(!is.finite(intervals$end.pos))) {
            stop("segment interval coordinates must be finite for chromosome ",
                chromosome, call. = FALSE)
        }
        if (any(intervals$start.pos > intervals$end.pos)) {
            stop("segment interval start exceeds end for chromosome ",
                chromosome, call. = FALSE)
        }
        if (nrow(intervals) > 1) {
            if (any(diff(intervals$start.pos) <= 0)) {
                stop("segment intervals must be ordered by increasing start ",
                    "position for chromosome ", chromosome, call. = FALSE)
            }
            overlap <- which(intervals$start.pos[-1] <=
                intervals$end.pos[-nrow(intervals)])
            if (length(overlap) > 0) {
                first <- overlap[[1]]
                second <- first + 1L
                stop("overlapping segment intervals for chromosome ",
                    chromosome, ": [", intervals$start.pos[[first]], ", ",
                    intervals$end.pos[[first]], "] and [",
                    intervals$start.pos[[second]], ", ",
                    intervals$end.pos[[second]], "]", call. = FALSE)
            }
        }
        intervals
    }
    assign.intervals <- function(position, starts, ends) {
        assignment <- rep(NA_integer_, length(position))
        finite.index <- which(is.finite(position))
        if (length(finite.index) == 0) return(assignment)

        candidate <- findInterval(position[finite.index], starts)
        inside <- candidate > 0L
        inside[inside] <- position[finite.index[inside]] <=
            ends[candidate[inside]]
        assignment[finite.index[inside]] <- candidate[inside]
        assignment
    }

    required.break.columns <- c("chrom", "start.pos", "end.pos")
    missing.break.columns <- setdiff(required.break.columns, names(breaks))
    if (length(missing.break.columns) > 0) {
        stop("breaks is missing required columns: ",
            paste(missing.break.columns, collapse = ", "), call. = FALSE)
    }

    chr.order <- unique(seqz.tab$chromosome)
    seqz.tab <- split(seqz.tab, f = seqz.tab$chromosome)
    segments <- list()
    for (i in 1:length(seqz.tab)) {
        seqz.i <- seqz.tab[[i]]
        seqz.r.i <- seqz.i[seqz.i$ratio.valid, , drop = FALSE]
        baf.valid <- seqz.i$zygosity.normal %in% "het" &
            is.finite(seqz.i$Af) & is.finite(seqz.i$Bf) &
            is.finite(seqz.i$good.reads) & seqz.i$good.reads > 0 &
            seqz.i$good.reads >= min.reads.baf
        seqz.b.i <- seqz.i[baf.valid, , drop = FALSE]
        chromosome <- names(seqz.tab)[i]
        breaks.i <- breaks[breaks$chrom %in% chromosome,
            required.break.columns, drop = FALSE]
        breaks.i <- validate.intervals(breaks.i, chromosome)
        nb <- nrow(breaks.i)
        interval.levels <- seq_len(nb)
        fact.r.i <- factor(assign.intervals(seqz.r.i$position,
            breaks.i$start.pos, breaks.i$end.pos), levels = interval.levels)
        fact.b.i <- factor(assign.intervals(seqz.b.i$position,
            breaks.i$start.pos, breaks.i$end.pos), levels = interval.levels)
        ratio.split <- split(seqz.r.i$adjusted.ratio, f = fact.r.i)
        A.split <- split(seqz.b.i$Af, f = fact.b.i)
        B.split <- split(seqz.b.i$Bf, f = fact.b.i)
        d.split <- split(seqz.b.i$good.reads, f = fact.b.i)
        seg.i.s.r <- vapply(ratio.split, length, integer(1))
        seg.i.s.b <- vapply(B.split, length, integer(1))
        seg.i.r.sd <- vapply(ratio.split, finite.sd, numeric(1))
        seg.i.b.sd <- vapply(B.split, finite.sd, numeric(1))
        window.quantiles <- mapply(b_allele_freq, Af = A.split,
            Bf = B.split, good.reads = d.split, conf = 0.95)

        if (weighted.mean) {
            rw.split <- split(seqz.r.i$rw, f = fact.r.i)
            w.r.split <- split(seqz.r.i$w.r, f = fact.r.i)
            seg.i.rw <- vapply(rw.split, sum, numeric(1))
            seg.i.w.r <- vapply(w.r.split, sum, numeric(1))
            seg.i.r <- rep(NA_real_, length(seg.i.rw))
            valid.summary <- seg.i.s.r > 0 & is.finite(seg.i.rw) &
                is.finite(seg.i.w.r) & seg.i.w.r > 0
            seg.i.r[valid.summary] <- seg.i.rw[valid.summary] /
                seg.i.w.r[valid.summary]
        } else {
            seg.i.r <- vapply(ratio.split, finite.mean, numeric(1))
        }
        segments.i <- data.frame(chromosome = names(seqz.tab)[i],
            start.pos = breaks.i$start.pos,
            end.pos = breaks.i$end.pos,
            Bf = window.quantiles[2, ], N.BAF = seg.i.s.b,
            sd.BAF = seg.i.b.sd, depth.ratio = seg.i.r,
            N.ratio = seg.i.s.r, sd.ratio = seg.i.r.sd,
            stringsAsFactors = FALSE)
        segments[[i]] <- segments.i
    }
    segments <- do.call(rbind, segments[as.factor(chr.order)])
    row.names(segments) <- 1:nrow(segments)
    len.seg <- (segments$end.pos - segments$start.pos) / 1e6
    sufficient.density <- (segments$N.ratio / len.seg) >= 2
    keep <- is.na(segments$depth.ratio) |
        (!is.na(sufficient.density) & sufficient.density)
    segments[keep, , drop = FALSE]
}
