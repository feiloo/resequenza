sequenza.fit <- function(sequenza.extract, female = NULL,
    N.ratio.filter = 10, N.BAF.filter = 1, segment.filter = 3e6,
    mufreq.treshold = 0.10, XY = c(X = "chrX", Y = "chrY"),
    cellularity = seq(0.1, 1, 0.01), ploidy = seq(1, 7, 0.1),
    ratio.priority = FALSE, method = "baf",
    priors.table = data.frame(CN = 2, value = 2), chromosome.list = 1:24,
    mc.cores = getOption("mc.cores", 2L), sex = NULL) {

    sex.config <- sequenza.resolve.sex(sex = sex, female = female)
    sex <- sex.config$sex
    female <- sex.config$female
    XY <- sequenza.sex.chromosomes(XY)
    sequenza.extract <- sequenza.canonicalize.extract(sequenza.extract)
    chromosome.list <- sequenza.resolve.chromosome.list(
        sequenza.extract, chromosome.list
    )

    mut.all <- do.call(rbind,
        sequenza.extract$mutations[chromosome.list])
    mut.all <- na.exclude(mut.all)
    segs.all <- do.call(rbind,
        sequenza.extract$segments[chromosome.list])
    segs.len <- segs.all$end.pos - segs.all$start.pos
    avg.depth.ratio <- sequenza.extract$avg.depth.ratio
    excluded.chromosomes <- if (female) XY["Y"] else XY

    if (method == "baf") {
        segs.filt <- segs.all$N.ratio > N.ratio.filter &
            segs.all$N.BAF > N.BAF.filter
        segs.filt <- segs.len >= segment.filter & segs.filt
        segs.is.xy <- segs.all$chromosome %in% excluded.chromosomes
        filt.test  <- segs.filt & !segs.is.xy
        seg.test   <- segs.all[filt.test, ]
        seg.len.mb <- segs.len[filt.test] / 1e6
        fit.result <- baf.model.fit(Bf = seg.test$Bf,
            depth.ratio = seg.test$depth.ratio,
            sd.ratio = seg.test$sd.ratio, weight.ratio = seg.len.mb,
            sd.Bf = seg.test$sd.BAF, weight.Bf = seg.len.mb,
            avg.depth.ratio = avg.depth.ratio, cellularity = cellularity,
            ploidy = ploidy, priors.table = priors.table,
            mc.cores = mc.cores, ratio.priority = ratio.priority)
    } else if (method == "mufreq") {
        mut.filt <- mut.all$F >= mufreq.treshold
        mut.is.xy <- mut.all$chromosome %in% excluded.chromosomes
        filt.test  <- mut.filt & !mut.is.xy
        mut.test   <- mut.all[filt.test, ]
        w.mufreq   <- round(mut.test$good.reads, 0)
        fit.result <- mufreq.model.fit(mufreq = mut.test$F,
            depth.ratio = mut.test$adjusted.ratio,
            weight.ratio = 2 * w.mufreq, weight.mufreq = w.mufreq,
            avg.depth.ratio = avg.depth.ratio, cellularity = cellularity,
            ploidy = ploidy, priors.table = priors.table, mc.cores = mc.cores)
    } else {
      stop("The only available methods are \"baf\" and \"mufreq\"")
    }

    attr(fit.result, "sex") <- sex
    attr(fit.result, "sex.chromosomes") <- XY
    fit.result
}
