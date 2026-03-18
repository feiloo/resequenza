pblapply <- function(X, FUN, ..., cl = NULL) {
    use_parallel <- is.numeric(cl) && length(cl) == 1 && !is.na(cl) && cl > 1

    if (use_parallel) {
        cl <- as.integer(cl)
        if (.Platform$OS.type != "windows") {
            return(parallel::mclapply(
                X = X, FUN = FUN, ..., mc.cores = cl))
        }

        cluster <- parallel::makeCluster(cl)
        on.exit(parallel::stopCluster(cluster), add = TRUE)

        pkg_name <- tryCatch(utils::packageName(), error = function(e) "")
        if (nzchar(pkg_name)) {
            parallel::clusterCall(cluster, function(pkg) {
                loadNamespace(pkg)
                NULL
            }, pkg = pkg_name)
        }

        return(parallel::parLapply(cluster, X = X, fun = FUN, ...))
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
