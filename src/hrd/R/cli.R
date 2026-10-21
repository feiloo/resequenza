hrd_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
    help <- paste(
        "Usage: hrd-score --input FILE --format generic|sequenza|ascat --assembly hg38|hg19",
        "                  [--sample-id ID] [--output FILE] [--force]",
        "                  [--coordinates 1-based-closed|0-based-half-open]",
        "                  [--allow-partial]",
        "",
        "Segment-only HRD-LOH, TAI, LST and their sum; not a clinical classifier.",
        "Generic TSV: SampleID Chromosome Start_position End_position total_cn A_cn B_cn",
        "Sequenza TSV: chromosome start.pos end.pos CNt A B; requires --sample-id.",
        "ASCAT TSV: sample chr startpos endpos nMajor nMinor; no --sample-id.",
        "Use final allele calls; total CN = nMajor + nMinor. No purity/ploidy file needed.",
        "All 22 human autosomes required unless --allow-partial (explicitly labelled).",
        "X/Y excluded. Unknown contigs, invalid/overlapping intervals, missing/fractional",
        "autosomal CN calls and inconsistent allele totals are errors.",
        "Assembly is required; GRCh37/GRCh38 aliases accepted. Default coordinates:",
        "1-based closed. For BED-like input explicitly use 0-based-half-open.",
        "Without --output, write TSV to stdout. Existing output requires --force.",
        "Output parent must exist. Atomic publish; --force uses same-directory rename.",
        "No Sequenza installation, fitting, plots, network access or add-on R packages.",
        sep = "\n")
    if (identical(args, "--version")) {
        cat("scarHRDcore", .hrd_package_version(), "\n")
        return(invisible(NULL))
    }
    if (length(args) == 1L && args %in% c("--help", "-h")) {
        cat(help, "\n")
        return(invisible(NULL))
    }
    values <- c("--input", "--format", "--assembly", "--sample-id", "--output", "--coordinates")
    flags <- c("--allow-partial", "--force")
    opts <- list()
    while (length(args)) {
        name <- args[1L]
        if (!name %in% c(values, flags)) stop("unknown argument: ", name, call. = FALSE)
        if (!is.null(opts[[name]])) stop("duplicate argument: ", name, call. = FALSE)
        if (name %in% flags) {
            opts[[name]] <- TRUE
            args <- args[-1L]
        } else {
            if (length(args) < 2L || startsWith(args[2L], "--") || !nzchar(args[2L])) {
                stop("missing value for ", name, call. = FALSE)
            }
            opts[[name]] <- args[2L]
            args <- args[-c(1L, 2L)]
        }
    }
    for (required in c("--input", "--format", "--assembly")) {
        if (is.null(opts[[required]])) stop(required, " is required; see --help", call. = FALSE)
    }
    coords <- opts[["--coordinates"]]
    if (is.null(coords)) coords <- "1-based-closed"
    input <- normalizePath(opts[["--input"]], mustWork = TRUE)
    output <- opts[["--output"]]
    if (isTRUE(opts[["--force"]]) && is.null(output)) {
        stop("--force requires --output", call. = FALSE)
    }
    if (!is.null(output)) {
        parent <- normalizePath(dirname(output), mustWork = TRUE)
        if (!dir.exists(parent)) stop("output parent is not a directory", call. = FALSE)
        output <- file.path(parent, basename(output))
        link <- Sys.readlink(output)
        if ((!is.na(link) && nzchar(link)) || dir.exists(output)) {
            stop("output cannot be a symlink or directory", call. = FALSE)
        }
        if (identical(input, output)) stop("output cannot overwrite input", call. = FALSE)
        if (file.exists(output) && !isTRUE(opts[["--force"]])) {
            stop("output already exists; use --force to replace it: ", output, call. = FALSE)
        }
    }
    before <- unname(tools::md5sum(input))
    if (is.na(before)) stop("cannot hash input", call. = FALSE)
    segments <- hrd_read_segments(input, format = opts[["--format"]],
        sample_id = opts[["--sample-id"]])
    result <- hrd_score(segments, opts[["--assembly"]],
        allow_partial = isTRUE(opts[["--allow-partial"]]), coordinates = coords)
    if (!identical(before, unname(tools::md5sum(input)))) {
        stop("input changed while scoring; no output committed", call. = FALSE)
    }
    result$input_format <- opts[["--format"]]
    result$input_coordinates <- coords
    result$input_md5 <- before
    result$engine_md5 <- .hrd_engine_md5
    result$package_version <- .hrd_package_version()
    write_result <- function(path) utils::write.table(result, file = path,
        sep = "\t", quote = TRUE, qmethod = "double", row.names = FALSE, na = "NA")
    if (is.null(output)) {
        write_result(stdout())
    } else {
        temporary <- tempfile(pattern = paste0(".", basename(output), "."), tmpdir = parent)
        on.exit(unlink(temporary), add = TRUE)
        write_result(temporary)
        # link() atomically publishes a complete file without replacing a racing
        # writer's output. The --force path explicitly authorizes replacement.
        committed <- if (isTRUE(opts[["--force"]])) file.rename(temporary, output) else
            file.link(temporary, output)
        if (!committed) stop("cannot commit output (already exists or filesystem error): ",
            output, call. = FALSE)
        message("HRD scores written: ", output)
    }
    invisible(result)
}
