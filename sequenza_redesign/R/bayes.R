mufreq.dbinom <- function(mufreq, mufreq.model, depth.t,
    seq.errors = 0.01, ...) {
    mufreq.model[mufreq.model == 0] <- seq.errors
    n.success <- round(mufreq * depth.t, 0)
    dbinom(x = n.success, size = depth.t, prob = mufreq.model, ...)
}

mufreq.dpois <- function(mufreq, mufreq.model, depth.t,
    seq.errors = 0.01, ...) {
    mufreq.model[mufreq.model == 0] <- seq.errors
    n.success <- round(mufreq * depth.t, 0)
    dpois( x = n.success, lambda = mufreq.model * depth.t, ...)
}

baf.dbinom <- function(baf, baf.model, depth.t, ...) {
    n.success <- round(baf * depth.t, 0)
    dbinom( x = n.success, size = depth.t, prob = baf.model, ...)
}

baf.dpois <- function(baf, baf.model, depth.t, ...) {
    n.success <- round(baf * depth.t, 0)
    dpois( x = n.success, lambda = baf.model * depth.t, ...)
}

depth.ratio.dbinom <- function(size, depth.ratio, depth.ratio.model, ...) {
    n.success <- round(size * (depth.ratio / (1 + depth.ratio)), 0)
    prob <- depth.ratio.model / (1 + depth.ratio.model)
    dbinom( x = n.success, size = size, prob = prob, ...)
}

depth.ratio.dpois <- function(size, depth.ratio, depth.ratio.model, ...) {
    x <- round(size * depth.ratio, 0)
    dpois( x = x, lambda = depth.ratio.model * size, ...)
}



# Depth ratios are rounded to three decimal places during extraction. A
# one-part-per-thousand floor prevents smaller numerical SDs on either
# dimensionless model scale from representing unsupported near-certainty.
normalize.baf.evidence <- function(Bf, depth.ratio, sd.Bf, sd.ratio,
    weight.Bf, weight.ratio, uncertainty.floor = 0.001) {
    if (length(uncertainty.floor) != 1L || !is.numeric(uncertainty.floor) ||
        !is.finite(uncertainty.floor) || uncertainty.floor <= 0) {
        stop("uncertainty.floor must be one finite, strictly positive number",
            call. = FALSE)
    }

    evidence <- data.frame(
        Bf = Bf,
        depth.ratio = depth.ratio,
        sd.Bf = sd.Bf,
        sd.ratio = sd.ratio,
        weight.Bf = weight.Bf,
        weight.ratio = weight.ratio
    )
    observed.Bf <- !is.na(evidence$Bf)
    observed.ratio <- !is.na(evidence$depth.ratio)

    if (any(observed.Bf & !is.finite(evidence$Bf))) {
        stop("BAF observations must be finite or missing", call. = FALSE)
    }
    if (any(observed.ratio & (!is.finite(evidence$depth.ratio) |
        evidence$depth.ratio <= 0))) {
        stop("depth-ratio observations must be finite and strictly positive, ",
            "or missing", call. = FALSE)
    }
    if (any(observed.Bf & (!is.finite(evidence$weight.Bf) |
        evidence$weight.Bf <= 0))) {
        stop("BAF weights must be finite and strictly positive for observed ",
            "BAF values", call. = FALSE)
    }
    if (any(observed.ratio & (!is.finite(evidence$weight.ratio) |
        evidence$weight.ratio <= 0))) {
        stop("depth-ratio weights must be finite and strictly positive for ",
            "observed depth ratios", call. = FALSE)
    }

    normalize.one <- function(uncertainty, observed) {
        valid <- observed & is.finite(uncertainty) & uncertainty > 0
        pooled <- if (any(valid)) median(uncertainty[valid]) else NA_real_
        normalized <- rep(NA_real_, length(uncertainty))
        if (is.finite(pooled)) {
            normalized[observed] <- uncertainty[observed]
            replace <- observed & !valid
            normalized[replace] <- pooled
            normalized[observed] <- pmax(normalized[observed],
                uncertainty.floor)
        }
        list(value = normalized, use = observed & is.finite(normalized))
    }

    normalized.Bf <- normalize.one(evidence$sd.Bf, observed.Bf)
    normalized.ratio <- normalize.one(evidence$sd.ratio, observed.ratio)
    evidence$sd.Bf <- normalized.Bf$value
    evidence$sd.ratio <- normalized.ratio$value
    evidence$use.Bf <- normalized.Bf$use
    evidence$use.ratio <- normalized.ratio$use
    evidence
}

baf.bayes <- function(Bf, depth.ratio, cellularity, ploidy, avg.depth.ratio,
    sd.Bf = 0.1, sd.ratio = 0.5, weight.Bf = 1, weight.ratio = 1, CNt.min = 0,
    CNt.max = 7, CNn = 2, priors.table = data.frame(CN = CNt.min:CNt.max,
    value = 1), ratio.priority = FALSE) {

    baf.tab <- normalize.baf.evidence(Bf = Bf, depth.ratio = depth.ratio,
        sd.Bf = sd.Bf, sd.ratio = sd.ratio, weight.Bf = weight.Bf,
        weight.ratio = weight.ratio)
    baf.tab$ratio <- NA_real_
    baf.tab$ratio[baf.tab$use.ratio] <- log(
        baf.tab$depth.ratio[baf.tab$use.ratio])
    baf_types <- baf.types.matrix(CNt.min = CNt.min,
        CNt.max = CNt.max, CNn = CNn)
    model_baf <- baf.model.points(cellularity = cellularity,
        ploidy = ploidy, baf_types = baf_types,
        avg.depth.ratio = avg.depth.ratio)
    model.pts <- cbind(CNt =  baf_types$CNt, A = baf_types$CNt - baf_types$B,
        B = baf_types$B, model_baf)

    if (nrow(baf.tab) == 0L) {
        return(matrix(numeric(), nrow = 0L, ncol = 4L,
            dimnames = list(NULL, c("CNt", "A", "B", "LPP"))))
    }
    rows.x <- seq_len(nrow(baf.tab))
    priors <- rep(1, nrow(model.pts))
    for (i in seq_len(nrow(priors.table))) {
        priors[model.pts$CNt == priors.table$CN[i]] <- priors.table$value[i]
    }
    if (any(!is.finite(priors)) || any(priors < 0) ||
        !is.finite(sum(priors)) || sum(priors) <= 0) {
        stop("copy-number prior weights must be finite, non-negative, and ",
            "have a positive sum", call. = FALSE)
    }
    priors <- priors / sum(priors)
    log.priors <- log(priors)

    bayes.fit <- function (x, mat, model.pts, log.priors, ratio.priority) {
        test.ratio <- log(model.pts$depth.ratio)
        test.baf <- model.pts$BAF
        valid.model <- rep(TRUE, nrow(model.pts))
        log.likelihood <- rep(0, nrow(model.pts))
        score.r <- rep(NA_real_, nrow(model.pts))

        if (mat[x, ]$use.ratio) {
            score.r <- dt2(
                sd = mat[x, ]$sd.ratio / sqrt(mat[x, ]$weight.ratio),
                mean = mat[x, ]$ratio, x = test.ratio, df = 5, log = TRUE)
            finite.ratio <- is.finite(score.r)
            valid.model <- valid.model & finite.ratio
            log.likelihood[finite.ratio] <-
                log.likelihood[finite.ratio] + score.r[finite.ratio]
        }
        if (mat[x, ]$use.Bf) {
            score.b <- dt2(
                mean = mat[x, ]$Bf,
                sd = mat[x, ]$sd.Bf / sqrt(mat[x, ]$weight.Bf),
                x = test.baf, df = 5, log = TRUE)
            finite.Bf <- is.finite(score.b)
            valid.model <- valid.model & finite.Bf
            log.likelihood[finite.Bf] <-
                log.likelihood[finite.Bf] + score.b[finite.Bf]
        }
        if (!mat[x, ]$use.ratio && !mat[x, ]$use.Bf) {
            stop("CNV likelihood row ", x,
                " has no evaluable likelihood components", call. = FALSE)
        }

        post.model <- rep(NA_real_, nrow(model.pts))
        post.model[valid.model] <- log.likelihood[valid.model] +
            log.priors[valid.model]
        finite.posterior <- which(is.finite(post.model))
        if (length(finite.posterior) == 0L) {
            stop("CNV likelihood row ", x,
                " has no finite posterior score", call. = FALSE)
        }

        if (ratio.priority == FALSE) {
            max.lik <- finite.posterior[
                which.max(post.model[finite.posterior])]
            max.post <- c(as.numeric(model.pts[max.lik, 1:3]),
                post.model[max.lik])
        } else {
            if (!mat[x, ]$use.ratio) {
                stop("CNV likelihood row ", x, " cannot use ratio.priority ",
                    "without evaluable depth-ratio evidence", call. = FALSE)
            }
            ratio.posterior <- score.r + log.priors
            finite.ratio <- which(is.finite(ratio.posterior))
            if (length(finite.ratio) == 0L) {
                stop("CNV likelihood row ", x,
                    " has no finite depth-ratio posterior score",
                    call. = FALSE)
            }
            max.ratio <- finite.ratio[
                which.max(ratio.posterior[finite.ratio])]
            res.cn <- model.pts$CNt[max.ratio]
            idx.pts <- model.pts$CNt == res.cn & is.finite(post.model)
            model.lik <- cbind(model.pts[idx.pts, 1:3], post.model[idx.pts])
            if (nrow(model.lik) == 0L) {
                stop("CNV likelihood row ", x,
                    " has no finite posterior score for the selected copy ",
                    "number", call. = FALSE)
            }
            max.post <- unname(unlist(
                model.lik[which.max(model.lik[, 4]), , drop = FALSE],
                use.names = FALSE))
        }
        if (!mat[x, ]$use.Bf) {
            max.post[2:3] <- NA
        }
        if (!is.finite(max.post[4])) {
            stop("CNV likelihood row ", x,
                " selected a nonfinite posterior score", call. = FALSE)
        }
        max.post
    }
    bafs.L <- mapply(FUN = bayes.fit, rows.x, MoreArgs = list(mat = baf.tab,
        model.pts = model.pts, log.priors = log.priors,
        ratio.priority = ratio.priority), SIMPLIFY = FALSE)
    bafs.L <- do.call(rbind, bafs.L)
    colnames(bafs.L) <- c("CNt", "A", "B", "LPP")
    bafs.L
}

baf.model.fit <- function(cellularity = seq(0.3, 1, by = 0.01),
    ploidy = seq(1, 7, by = 0.1), mc.cores = getOption("mc.cores", 2L), ...) {

    result <- expand.grid(ploidy = ploidy, cellularity = cellularity,
        KEEP.OUT.ATTRS = FALSE)

    fit.cp <- function(ii) {
        L.model <- baf.bayes(cellularity = result$cellularity[ii],
            ploidy = result$ploidy[ii], ...)
        sum(L.model[,4])
    }
    bayes.res <- pblapply(X = 1:nrow(result), FUN = fit.cp,
        cl = mc.cores)
    result$LPP <- unlist(bayes.res)
    if (any(!is.finite(result$LPP))) {
        stop("baf.model.fit produced a nonfinite posterior score",
            call. = FALSE)
    }
    z <- tapply(result$LPP, list(result$ploidy, result$cellularity), mean)
    x <- as.numeric(rownames(z))
    y <- as.numeric(colnames(z))
    max.lik <- max(result$LPP, na.rm = TRUE)
    LogSumLik <- log(sum(exp(result$LPP - max.lik))) + max.lik
    znorm <- exp(z - LogSumLik)
    list(ploidy = x, cellularity = y, lpp = znorm)
}

mufreq.bayes <- function(mufreq, depth.ratio, cellularity,
    ploidy, avg.depth.ratio, weight.mufreq = 100, weight.ratio = 100,
    CNt.min = 1, CNt.max = 7, CNn = 2,
    priors.table = data.frame(CN = CNt.min:CNt.max, value = 1)) {
    mufreq.tab <- data.frame(F = mufreq, ratio = depth.ratio,
        weight.mufreq = weight.mufreq, weight.ratio = weight.ratio)
    mufreq_types <- mufreq.types.matrix(CNt.min = CNt.min,
        CNt.max = CNt.max, CNn = CNn)
    model.pts <- mufreq.model.points(cellularity = cellularity,
        ploidy = ploidy, mufreq_types = mufreq_types,
        avg.depth.ratio = avg.depth.ratio)
    model.pts <- cbind(mufreq_types, model.pts)
    rows.x <- 1:nrow(mufreq.tab)
    priors <- rep(1, nrow(model.pts))
    for (i in 1:nrow(priors.table)) {
        priors[model.pts$CNt ==
            priors.table$CN[i]] <- priors.table$value[i]
    }
    priors <- priors / sum(priors)
    bayes.fit <- function (x, mat, model.pts, priors) {
        test.ratio <- model.pts$depth.ratio
        test.mufrq <- model.pts$mufreqs
        min.offset <- 1e-323
        score.r <- depth.ratio.dbinom(size = mat[x, ]$weight.ratio,
            depth.ratio = mat[x, ]$ratio, test.ratio)
        score.m <- mufreq.dbinom(mufreq = mat[x, ]$F,
            depth.t = mat[x, ]$weight.mufreq, test.mufrq)
        score.r <- score.r * priors
        score.m <- score.m
        post.model <- score.r * score.m
        post.model[post.model == 0] <- min.offset
        res.cn <- model.pts$CNt[which.max(score.r)]
        idx.pts <- model.pts$CNt == res.cn
        model.lik <- cbind(model.pts[idx.pts, 1:3], log(post.model[idx.pts]))
        if (is.null(dim(model.lik))) {
            max.post <- model.lik
        } else {
            max.post <- model.lik[which.max(model.lik[,4]),]
        }
        max.post
    }
    types.L <- mapply(FUN = bayes.fit, rows.x, MoreArgs = list(
        mat = mufreq.tab, model.pts = model.pts,
        priors = priors), SIMPLIFY = FALSE)
   types.L <- do.call(rbind, types.L)
   colnames(types.L) <- c("CNn", "CNt", "Mt", "LPP")
   types.L
}

mufreq.model.fit <- function(cellularity = seq(0.3, 1, by = 0.01),
    ploidy = seq(1, 7, by = 0.1),  mc.cores = getOption("mc.cores", 2L), ...) {
   result <- expand.grid(ploidy = ploidy, cellularity = cellularity,
        KEEP.OUT.ATTRS = FALSE)
    fit.cp <- function(ii) {
        L.model <- mufreq.bayes(cellularity = result$cellularity[ii],
            ploidy = result$ploidy[ii], ...)
        sum(L.model[, 4])
    }
    bayes.res <- pblapply(X = 1:nrow(result), FUN = fit.cp,
        cl = mc.cores)
    result$LPP <- unlist(bayes.res)
    z <- tapply(result$LPP, list(result$ploidy, result$cellularity), mean)
    x <- as.numeric(rownames(z))
    y <- as.numeric(colnames(z))
    max.lik <- max(result$LPP, na.rm = TRUE)
    LogSumLik <- log(sum(exp(result$LPP - max.lik))) + max.lik
    znorm <- exp(z - LogSumLik)
    list(ploidy = x, cellularity = y, lpp = znorm)
}
