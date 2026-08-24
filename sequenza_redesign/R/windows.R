empty.window.summary <- function() {
    data.frame(
        start = double(),
        end = double(),
        mean = double(),
        q0 = double(),
        q1 = double(),
        N = integer(),
        stringsAsFactors = FALSE
    )
}

validate.window.parameters <- function(window, overlap, start.coord) {
    is.whole.number <- function(value) {
        length(value) == 1L && is.numeric(value) && is.finite(value) &&
            value == floor(value)
    }

    if (!is.whole.number(window) || window <= 0) {
        stop("window must be a positive integer", call. = FALSE)
    }
    if (!is.whole.number(overlap) || overlap < 0) {
        stop("overlap must be a non-negative integer", call. = FALSE)
    }
    if (!is.null(start.coord) && !is.whole.number(start.coord)) {
        stop("start.coord must be NULL or a finite integer", call. = FALSE)
    }

    overlap <- as.integer(overlap)
    window.offset <- window - round(window * (overlap / (overlap + 1)))
    if (!is.finite(window.offset) || window.offset < 1) {
        stop("overlap is too large for the requested window size",
            call. = FALSE)
    }

    list(
        window = as.double(window),
        overlap = overlap,
        window.offset = as.double(window.offset),
        start.coord = if (is.null(start.coord)) NULL else as.double(start.coord)
    )
}

validate.window.lengths <- function(lengths, labels) {
    if (length(unique(lengths)) != 1L) {
        stop("window inputs must have equal lengths: ",
            paste(paste0(labels, "=", lengths), collapse = ", "),
            call. = FALSE)
    }
}

make.window.layout <- function(positions, parameters, chromosome) {
    finite.positions <- positions[is.finite(positions)]
    if (length(finite.positions) == 0L) {
        return(list(bounds = empty.window.summary()[, c("start", "end")],
            members = list()))
    }

    range.end <- max(finite.positions)
    range.start <- if (is.null(parameters$start.coord)) {
        min(finite.positions)
    } else {
        parameters$start.coord
    }
    if (range.start > range.end) {
        stop("start.coord exceeds the maximum finite position for chromosome ",
            chromosome, call. = FALSE)
    }

    span <- range.end - range.start
    if (span <= parameters$window) {
        window.starts <- range.start
        window.ends <- range.end
    } else {
        beam.coords <- seq.int(range.start, range.end,
            by = parameters$window.offset)
        if (tail(beam.coords, 1) < range.end) {
            beam.coords <- c(beam.coords, range.end)
        }
        n.windows <- length(beam.coords) - parameters$overlap - 1L
        if (n.windows <= 0L) {
            window.starts <- range.start
            window.ends <- range.end
        } else {
            window.index <- seq_len(n.windows)
            window.starts <- beam.coords[window.index]
            window.ends <- beam.coords[
                window.index + parameters$overlap + 1L]
        }
    }

    members <- lapply(seq_along(window.starts), function(index) {
        lower.bound <- if (index == 1L) {
            positions >= window.starts[[index]]
        } else {
            positions > window.starts[[index]]
        }
        which(is.finite(positions) & lower.bound &
            positions <= window.ends[[index]])
    })

    list(
        bounds = data.frame(
            start = as.double(window.starts),
            end = as.double(window.ends),
            stringsAsFactors = FALSE
        ),
        members = members
    )
}

split_window_data <- function(data, chromosomes) {
    if (length(chromosomes) == 0L) return(list())
    chromosome.labels <- as.character(chromosomes)
    if (anyNA(chromosome.labels) || any(!nzchar(chromosome.labels))) {
        stop("chromosomes must contain non-missing labels", call. = FALSE)
    }
    chromosome.order <- unique(chromosome.labels)
    split(data, factor(chromosome.labels, levels = chromosome.order),
        drop = TRUE)
}

windowValues <- function(x, positions, chromosomes, window = 1e6,
    overlap = 0, weight = rep.int(x = 1, times = length(x)),
    start.coord = 1) {
    validate.window.lengths(
        c(length(x), length(positions), length(chromosomes), length(weight)),
        c("x", "positions", "chromosomes", "weight")
    )
    parameters <- validate.window.parameters(window, overlap, start.coord)
    if (length(x) == 0L) return(list())

    data.by.chromosome <- split_window_data(data.frame(
        pos = positions,
        x = x,
        weight = sqrt(weight),
        stringsAsFactors = FALSE
    ), chromosomes)

    summaries <- lapply(names(data.by.chromosome), function(chromosome) {
        data.one.chromosome <- data.by.chromosome[[chromosome]]
        layout <- make.window.layout(data.one.chromosome$pos, parameters,
            chromosome)
        if (nrow(layout$bounds) == 0L) return(empty.window.summary())

        x.window <- lapply(layout$members, function(index) {
            data.one.chromosome$x[index]
        })
        weight.window <- lapply(layout$members, function(index) {
            data.one.chromosome$weight[index]
        })
        window.means <- vapply(seq_along(x.window), function(index) {
            if (length(x.window[[index]]) == 0L) return(NA_real_)
            value <- weighted.mean(x.window[[index]], weight.window[[index]])
            if (is.nan(value)) NA_real_ else value
        }, numeric(1))
        window.quantiles <- vapply(x.window, function(values) {
            if (length(values) == 0L || all(is.na(values))) {
                return(c(NA_real_, NA_real_))
            }
            as.numeric(quantile(values, probs = c(0.25, 0.75),
                na.rm = TRUE, names = FALSE))
        }, numeric(2))

        data.frame(
            start = layout$bounds$start,
            end = layout$bounds$end,
            mean = window.means,
            q0 = window.quantiles[1, ],
            q1 = window.quantiles[2, ],
            N = lengths(x.window),
            stringsAsFactors = FALSE
        )
    })
    setNames(summaries, names(data.by.chromosome))
}

windowBf <- function(Af, Bf, good.reads, positions, chromosomes,
    window = 1e6, overlap = 0, start.coord = 1, conf = 0.95) {
    validate.window.lengths(
        c(length(Af), length(Bf), length(good.reads), length(positions),
            length(chromosomes)),
        c("Af", "Bf", "good.reads", "positions", "chromosomes")
    )
    parameters <- validate.window.parameters(window, overlap, start.coord)
    if (length(Af) == 0L) return(list())

    data.by.chromosome <- split_window_data(data.frame(
        pos = positions,
        Af = Af,
        Bf = Bf,
        good.reads = good.reads,
        stringsAsFactors = FALSE
    ), chromosomes)

    summaries <- lapply(names(data.by.chromosome), function(chromosome) {
        data.one.chromosome <- data.by.chromosome[[chromosome]]
        layout <- make.window.layout(data.one.chromosome$pos, parameters,
            chromosome)
        if (nrow(layout$bounds) == 0L) return(empty.window.summary())

        A.window <- lapply(layout$members, function(index) {
            data.one.chromosome$Af[index]
        })
        B.window <- lapply(layout$members, function(index) {
            data.one.chromosome$Bf[index]
        })
        d.window <- lapply(layout$members, function(index) {
            data.one.chromosome$good.reads[index]
        })
        window.quantiles <- vapply(seq_along(B.window), function(index) {
            b_allele_freq(
                Af = A.window[[index]],
                Bf = B.window[[index]],
                good.reads = d.window[[index]],
                conf = conf
            )
        }, numeric(3))

        data.frame(
            start = layout$bounds$start,
            end = layout$bounds$end,
            mean = window.quantiles[2, ],
            q0 = window.quantiles[1, ],
            q1 = window.quantiles[3, ],
            N = lengths(B.window),
            stringsAsFactors = FALSE
        )
    })
    setNames(summaries, names(data.by.chromosome))
}
