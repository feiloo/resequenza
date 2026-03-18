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
    chr_name = NULL,
    col_names = c("chromosome", "position", "base.ref", "depth.normal",
                  "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
                  "GC.percent", "good.reads", "AB.normal", "AB.tumor",
                  "tumor.strand"), ...) {
    if (!is.seqz.partition.prefix(file)) {
        stop(
            paste0(
                "read.seqz only supports partitioned seqz prefixes produced ",
                "by sequenza_core. Expected files with pattern <prefix>_chrXX."
            )
        )
    }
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
    read.seqz.partition(
        prefix = file, chr_name = chr_name,
        col_names = col_names, col_types = col_types, ...)
}
