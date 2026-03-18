pblapply <- function(X, FUN, ..., cl = NULL) {
    use_multicore <- is.numeric(cl) && length(cl) == 1 && !is.na(cl) &&
        cl > 1 && .Platform$OS.type != "windows"

    if (use_multicore) {
        return(parallel::mclapply(
            X = X, FUN = FUN, ..., mc.cores = as.integer(cl)))
    }

    total <- length(X)
    if (total == 0) {
        return(list())
    }

    pb <- txtProgressBar(min = 0, max = total, style = 3)
    on.exit(close(pb), add = TRUE)

    lapply(seq_along(X), FUN = function(i) {
        setTxtProgressBar(pb, i)
        FUN(X[[i]], ...)
    })
}
