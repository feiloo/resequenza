seqz.partition.chromosomes <- function() {
    paste0("chr", c(1:22, "X", "Y"))
}

normalize.seqz.chromosome <- function(chr_name) {
    chr_name <- as.character(chr_name)
    chr_name <- strsplit(chr_name, split = ":", fixed = TRUE)[[1]][1]
    if (!grepl("^chr", chr_name)) {
        chr_name <- paste0("chr", chr_name)
    }
    chr_name
}

seqz.partition.path <- function(prefix, chromosome) {
    paste0(prefix, "_", chromosome)
}

seqz.partition.files <- function(prefix, strict = TRUE) {
    chromosomes <- seqz.partition.chromosomes()
    files <- setNames(
        vapply(chromosomes, FUN = function(chr_i) {
            seqz.partition.path(prefix, chr_i)
        }, FUN.VALUE = character(1)),
        chromosomes)
    sizes <- suppressWarnings(file.info(files)$size)
    sizes[is.na(sizes)] <- 0
    present <- file.exists(files) & sizes > 0
    missing <- names(files)[!present]

    if (strict && length(missing) > 0) {
        stop(
            paste0(
                "Missing partitioned seqz chromosome files for prefix '",
                prefix, "': ", paste(missing, collapse = ", "),
                ". Expected files with pattern <prefix>_chrXX."
            )
        )
    }

    files[present]
}

is.seqz.partition.prefix <- function(prefix) {
    length(seqz.partition.files(prefix, strict = FALSE)) > 0
}

read.seqz.partition <- function(prefix, chr_name, col_names, col_types, ...) {
    files <- seqz.partition.files(prefix, strict = TRUE)
    chr_name <- normalize.seqz.chromosome(chr_name)
    if (!(chr_name %in% names(files))) {
        stop(
            paste0(
                "Chromosome '", chr_name,
                "' not available for partitioned seqz prefix '", prefix, "'."
            )
        )
    }
    read_tsv(file = files[[chr_name]], col_types = col_types, skip = 1,
        n_max = Inf, col_names = col_names, progress = FALSE, ...)
}

read.seqz <- function(file, n_lines = NULL, col_types = "ciciidddcddccc",
    chr_name = NULL, buffer = 33554432, parallel = 1,
    col_names = c("chromosome", "position", "base.ref", "depth.normal",
                  "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
                  "GC.percent", "good.reads", "AB.normal", "AB.tumor",
                  "tumor.strand"), ...) {

    if (is.seqz.partition.prefix(file)) {
        if (is.null(chr_name)) {
            stop(
                paste0(
                    "Partitioned seqz input requires chr_name. ",
                    "Use sequenza.extract('<prefix>') so chromosomes are ",
                    "loaded one by one."
                )
            )
        }
        if (!is.null(n_lines)) {
            stop("n_lines is not supported for partitioned seqz inputs.")
        }
        return(read.seqz.partition(
            prefix = file, chr_name = chr_name,
            col_names = col_names, col_types = col_types, ...))
    }

    if (is.null(n_lines)) {
        skip <- 1
        n_max <- Inf
    } else {
        n_lines <- round(sort(n_lines), 0)
        skip <- n_lines[1]

        n_max <- n_lines[2] - skip + 1
    }
    if (!is.null(chr_name)) {
        chr_name <- as.character(chr_name)
        tbi <- file.exists(paste(file, "tbi", sep = "."))
        if (tbi) {
            read.seqz.tbi(file, split_chr_coord(chr_name),
                col_names, col_types)
        } else {
            read.seqz.chr(file, chr_name = chr_name, col_types = col_types,
                col_names = col_names, buffer = buffer, parallel = parallel)
        }
    } else {
        read_tsv(file = file, col_types = col_types, skip = skip,
            n_max = n_max, col_names = col_names, progress = FALSE, ...)
    }
}

read.seqz.chr <- function(file, chr_name, col_names,
    col_types, buffer, parallel) {
    con <- gzfile(file, "rb")
    suppressWarnings(skip_line <- readLines(con, n = 1))
    remove(skip_line)
    parse_chunck <- function(x, chr_name, col_names, col_types) {
        x <- read_tsv(file = paste(mstrsplit(x), collapse = "\n"),
            col_types = col_types, skip = 0, n_max = Inf,
            col_names = col_names, progress = FALSE)
        x[x$chromosome == chr_name, ]
    }
    chunk_apply_args <- list(
        input = con, FUN = parse_chunck, chr_name = chr_name,
        col_names = col_names, col_types = col_types, CH.MAX.SIZE = buffer)
    # Newer iotools versions may drop/rename `parallel`; only pass when supported.
    if ("parallel" %in% names(formals(chunk.apply))) {
        chunk_apply_args$parallel <- parallel
    }
    res <- do.call(chunk.apply, chunk_apply_args)
    close(con)
    res
}

read.seqz.tbi <- function(file, chr_name, col_names, col_types) {
    res <- tabix.read(file, chr_name)
    res <- read_tsv(file = paste(mstrsplit(res), collapse = "\n"),
        col_types = col_types, skip = 0, n_max = Inf,
        col_names = col_names, progress = FALSE)
}
