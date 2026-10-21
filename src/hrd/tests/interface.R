# Installed public API and launcher checks; no repository paths or add-on packages.
local({
ns <- asNamespace("scarHRDcore")
stopifnot(identical(sort(getNamespaceExports(ns)), sort(c("hrd_score",
    "hrd_read_segments", "hrd_from_sequenza", "hrd_from_ascat", "hrd_cli", "hrd_install_cli"))))
version <- as.character(getNamespaceVersion(ns))
stopifnot(identical(trimws(utils::capture.output(scarHRDcore::hrd_cli("--version"))),
    paste("scarHRDcore", version)))
expect_error <- function(expr, pattern) {
    message <- tryCatch({ force(expr); "NO ERROR" }, error = conditionMessage)
    stopifnot(grepl(pattern, message, fixed = TRUE))
}
expect_error(scarHRDcore::hrd_cli(character()), "--input is required")
stopifnot(file.exists(file.path(getNamespaceInfo(ns, "path"), "UPSTREAM-LICENSE")))

if (.Platform$OS.type == "unix") {
    work <- tempfile("hrd interface ' ~+~ ")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE), add = TRUE)
    bin <- file.path(work, "bin with spaces")
    launcher <- scarHRDcore::hrd_install_cli(bin)
    stopifnot(file.access(launcher, 1L) == 0L)
    output <- file.path(work, "version.txt")
    status <- system2(launcher, "--version", stdout = output, stderr = output)
    stopifnot(status == 0L, identical(trimws(readLines(output)), paste("scarHRDcore", version)))
    before <- tools::md5sum(launcher)
    expect_error(scarHRDcore::hrd_install_cli(bin), "already exists")
    stopifnot(identical(tools::md5sum(launcher), before))
    scarHRDcore::hrd_install_cli(bin, overwrite = TRUE)
    stopifnot(identical(tools::md5sum(launcher), before))
    expect_error(scarHRDcore::hrd_install_cli(bin, overwrite = NA), "TRUE or FALSE")
    expect_error(scarHRDcore::hrd_install_cli(character()), "non-empty")
    expect_error(scarHRDcore::hrd_install_cli(file.path(getNamespaceInfo(ns, "path"), "exec"),
        overwrite = TRUE), "installed R entry point")
    bad_bin <- file.path(work, "bad bin")
    dir.create(bad_bin)
    stopifnot(file.symlink(launcher, file.path(bad_bin, "hrd-score")))
    expect_error(scarHRDcore::hrd_install_cli(bad_bin, overwrite = TRUE), "symlink or directory")
    stopifnot(identical(tools::md5sum(launcher), before))
    dir_bin <- file.path(work, "dir bin")
    dir.create(file.path(dir_bin, "hrd-score"), recursive = TRUE)
    expect_error(scarHRDcore::hrd_install_cli(dir_bin, overwrite = TRUE), "symlink or directory")
    cat("PASS installed API, provenance notice, CLI launcher, overwrite and symlink guards\n")
} else {
    expect_error(scarHRDcore::hrd_install_cli(tempdir()), "POSIX")
    cat("PASS installed API; shell launcher explicitly unavailable on non-POSIX systems\n")
}
})
