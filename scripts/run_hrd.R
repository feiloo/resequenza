#!/usr/bin/env Rscript
# Checkout compatibility entry: use an installed package, never source a scorer.
tryCatch({
    lib <- Sys.getenv("SCARHRD_R_LIB", unset = "")
    if (nzchar(lib)) {
        lib <- normalizePath(lib, mustWork = TRUE)
        .libPaths(c(lib, .libPaths()))
        available <- requireNamespace("scarHRDcore", quietly = TRUE, lib.loc = lib)
    } else {
        available <- requireNamespace("scarHRDcore", quietly = TRUE)
    }
    if (!available) stop("scarHRDcore is not installed; run ./install_hrd.sh --prefix DIR, ",
        "then set SCARHRD_R_LIB=DIR/lib/R/library or use DIR/bin/hrd-score")
    if (nzchar(lib) && !identical(normalizePath(getNamespaceInfo(
        asNamespace("scarHRDcore"), "path")), normalizePath(file.path(lib, "scarHRDcore")))) {
        stop("a different scarHRDcore namespace was preloaded")
    }
    scarHRDcore::hrd_cli(commandArgs(trailingOnly = TRUE))
}, error = function(e) {
    message("Error: ", conditionMessage(e))
    quit(status = 1L, save = "no")
})
