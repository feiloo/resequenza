seqz.partition.chromosomes <- function() {
    paste0("chr", c(1:22, "X", "Y"))
}

seqz.partition.manifest.format <- function() {
    "sequenza-partition-manifest-v1"
}

seqz.partition.manifest.path <- function(prefix) {
    paste0(prefix, ".partitions.tsv")
}

seqz.partition.header <- function() {
    paste(
        c("chromosome", "position", "base.ref", "depth.normal",
          "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
          "GC.percent", "good.reads", "AB.normal", "AB.tumor",
          "tumor.strand"),
        collapse = "\t"
    )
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

seqz.partition.validate.text <- function(values, label) {
    values <- as.character(values)
    if (any(grepl("[\t\r\n]", values))) {
        stop(label, " must not contain tabs or line breaks.", call. = FALSE)
    }
    invisible(values)
}

write.seqz.partition.manifest <- function(prefix, native_result) {
    required <- c(
        "selection_mode", "selected_chromosomes", "normal_chromosomes",
        "tumor_chromosomes", "ignored_normal_contigs",
        "ignored_tumor_contigs", "partition_data_rows",
        "partition_byte_sizes"
    )
    missing_fields <- setdiff(required, names(native_result))
    if (length(missing_fields) > 0L) {
        stop("Native result is missing partition fields: ",
            paste(missing_fields, collapse = ", "), call. = FALSE)
    }

    prefix <- as.character(prefix)
    if (length(prefix) != 1L || is.na(prefix) || !nzchar(prefix)) {
        stop("prefix must be one nonempty path.", call. = FALSE)
    }
    seqz.partition.validate.text(prefix, "prefix")
    canonical <- seqz.partition.chromosomes()
    selected <- as.character(native_result$selected_chromosomes)
    normal <- as.character(native_result$normal_chromosomes)
    tumor <- as.character(native_result$tumor_chromosomes)
    ignored_normal <- as.character(native_result$ignored_normal_contigs)
    ignored_tumor <- as.character(native_result$ignored_tumor_contigs)
    data_rows <- as.numeric(native_result$partition_data_rows)
    native_byte_sizes <- as.numeric(native_result$partition_byte_sizes)
    selection_mode <- as.character(native_result$selection_mode)

    if (length(selection_mode) != 1L ||
        !(selection_mode %in% c("intersection", "canonical24", "explicit"))) {
        stop("Native result has an invalid selection_mode.", call. = FALSE)
    }
    for (item in list(
            selected = selected, normal = normal, tumor = tumor,
            ignored_normal = ignored_normal, ignored_tumor = ignored_tumor)) {
        seqz.partition.validate.text(item, "Chromosome and contig labels")
    }
    if (length(selected) == 0L || anyDuplicated(selected) ||
        !all(selected %in% canonical)) {
        stop("Native result has an invalid selected chromosome set.",
            call. = FALSE)
    }
    if (anyDuplicated(normal) || !all(normal %in% canonical) ||
        anyDuplicated(tumor) || !all(tumor %in% canonical)) {
        stop("Native result has invalid input chromosome sets.", call. = FALSE)
    }
    if (!identical(selected, canonical[canonical %in% selected])) {
        stop("Native selected chromosomes are not in canonical order.",
            call. = FALSE)
    }
    if (length(data_rows) != length(selected) ||
        length(native_byte_sizes) != length(selected) ||
        any(!is.finite(data_rows)) || any(data_rows < 0) ||
        any(data_rows != floor(data_rows)) ||
        any(!is.finite(native_byte_sizes)) || any(native_byte_sizes <= 0) ||
        any(native_byte_sizes != floor(native_byte_sizes))) {
        stop("Native result has invalid partition row counts or byte sizes.",
            call. = FALSE)
    }

    selected_paths <- setNames(
        vapply(selected, function(chr_i) seqz.partition.path(prefix, chr_i),
            FUN.VALUE = character(1)),
        selected
    )
    file_info <- file.info(selected_paths)
    if (any(!file.exists(selected_paths)) || any(is.na(file_info$size)) ||
        any(file_info$isdir) || any(file_info$size <= 0)) {
        bad <- names(selected_paths)[
            !file.exists(selected_paths) | is.na(file_info$size) |
                file_info$isdir | file_info$size <= 0
        ]
        stop("Selected seqz partitions are missing or empty: ",
            paste(bad, collapse = ", "), call. = FALSE)
    }
    headers <- vapply(selected_paths, function(path_i) {
        readLines(path_i, n = 1L, warn = FALSE)
    }, FUN.VALUE = character(1))
    bad_headers <- names(headers)[headers != seqz.partition.header()]
    if (length(bad_headers) > 0L) {
        stop("Selected seqz partitions have an invalid header: ",
            paste(bad_headers, collapse = ", "), call. = FALSE)
    }
    byte_sizes <- as.double(file_info$size)
    names(byte_sizes) <- names(selected_paths)
    if (!identical(unname(byte_sizes), unname(native_byte_sizes))) {
        stop("Native partition byte sizes do not match committed files.",
            call. = FALSE)
    }
    names(data_rows) <- names(selected_paths)
    row_counts <- setNames(rep(NA_real_, length(canonical)), canonical)
    sizes <- row_counts
    row_counts[selected] <- data_rows
    sizes[selected] <- byte_sizes

    known_presence <- !identical(selection_mode, "explicit")
    canonical_rows <- data.frame(
        format = rep(seqz.partition.manifest.format(), length(canonical)),
        selection_mode = rep(selection_mode, length(canonical)),
        record_type = rep("canonical", length(canonical)),
        chromosome = canonical,
        normal_present = if (known_presence) canonical %in% normal else NA,
        tumor_present = if (known_presence) canonical %in% tumor else NA,
        selected = canonical %in% selected,
        analyzable = !is.na(row_counts) & row_counts > 0,
        file = ifelse(
            canonical %in% selected,
            basename(vapply(canonical, function(chr_i) {
                seqz.partition.path(prefix, chr_i)
            }, FUN.VALUE = character(1))),
            ""
        ),
        data_rows = ifelse(is.na(row_counts), "",
            format(row_counts, scientific = FALSE, trim = TRUE)),
        byte_size = ifelse(is.na(sizes), "",
            format(sizes, scientific = FALSE, trim = TRUE)),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    ignored_rows <- function(record_type, labels) {
        if (length(labels) == 0L) {
            return(NULL)
        }
        data.frame(
            format = rep(seqz.partition.manifest.format(), length(labels)),
            selection_mode = rep(selection_mode, length(labels)),
            record_type = rep(record_type, length(labels)),
            chromosome = labels,
            normal_present = rep(NA, length(labels)),
            tumor_present = rep(NA, length(labels)),
            selected = rep(FALSE, length(labels)),
            analyzable = rep(FALSE, length(labels)),
            file = rep("", length(labels)),
            data_rows = rep("", length(labels)),
            byte_size = rep("", length(labels)),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
    manifest <- rbind(
        canonical_rows,
        ignored_rows("ignored_normal", ignored_normal),
        ignored_rows("ignored_tumor", ignored_tumor)
    )

    manifest_path <- seqz.partition.manifest.path(prefix)
    manifest_dir <- dirname(manifest_path)
    if (!dir.exists(manifest_dir)) {
        stop("Partition manifest directory does not exist: ", manifest_dir,
            call. = FALSE)
    }
    temp_path <- tempfile(
        pattern = paste0(basename(manifest_path), ".tmp."),
        tmpdir = manifest_dir
    )
    on.exit(unlink(temp_path), add = TRUE)
    utils::write.table(
        manifest,
        file = temp_path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = TRUE,
        na = "",
        eol = "\n"
    )
    if (file.exists(manifest_path) && !file.remove(manifest_path)) {
        stop("Cannot replace partition manifest: ", manifest_path,
            call. = FALSE)
    }
    if (!file.rename(temp_path, manifest_path)) {
        stop("Cannot atomically publish partition manifest: ", manifest_path,
            call. = FALSE)
    }
    attr(manifest, "path") <- manifest_path
    manifest
}

parse.seqz.manifest.logical <- function(values, label, allow_blank = FALSE) {
    allowed <- c("TRUE", "FALSE")
    if (allow_blank) {
        allowed <- c(allowed, "")
    }
    if (!all(values %in% allowed)) {
        stop("Invalid logical values in partition manifest column '", label,
            "'.", call. = FALSE)
    }
    out <- rep(NA, length(values))
    out[values == "TRUE"] <- TRUE
    out[values == "FALSE"] <- FALSE
    out
}

read.seqz.partition.manifest.checked <- function(prefix,
    validate_files = TRUE) {
    manifest_path <- seqz.partition.manifest.path(prefix)
    if (!file.exists(manifest_path)) {
        stop("Partition manifest not found: ", manifest_path, call. = FALSE)
    }
    expected_columns <- c(
        "format", "selection_mode", "record_type", "chromosome",
        "normal_present", "tumor_present", "selected", "analyzable",
        "file", "data_rows", "byte_size"
    )
    manifest <- utils::read.delim(
        manifest_path,
        header = TRUE,
        sep = "\t",
        quote = "",
        comment.char = "",
        colClasses = "character",
        check.names = FALSE,
        na.strings = character(),
        stringsAsFactors = FALSE
    )
    if (!identical(names(manifest), expected_columns)) {
        stop("Invalid partition manifest columns in: ", manifest_path,
            call. = FALSE)
    }
    if (nrow(manifest) < length(seqz.partition.chromosomes()) ||
        !all(manifest$format == seqz.partition.manifest.format())) {
        stop("Invalid partition manifest format in: ", manifest_path,
            call. = FALSE)
    }
    seqz.partition.validate.text(manifest$chromosome,
        "Partition manifest chromosome labels")

    modes <- unique(manifest$selection_mode)
    if (length(modes) != 1L ||
        !(modes %in% c("intersection", "canonical24", "explicit"))) {
        stop("Invalid partition selection mode in: ", manifest_path,
            call. = FALSE)
    }
    if (!all(manifest$record_type %in%
            c("canonical", "ignored_normal", "ignored_tumor"))) {
        stop("Invalid partition manifest record type in: ", manifest_path,
            call. = FALSE)
    }

    canonical <- seqz.partition.chromosomes()
    canonical_rows <- manifest[manifest$record_type == "canonical", ,
        drop = FALSE]
    if (!identical(canonical_rows$chromosome, canonical)) {
        stop("Partition manifest must contain each canonical chromosome once ",
            "and in canonical order.", call. = FALSE)
    }
    canonical_rows$selected <- parse.seqz.manifest.logical(
        canonical_rows$selected, "selected")
    canonical_rows$analyzable <- parse.seqz.manifest.logical(
        canonical_rows$analyzable, "analyzable")
    allow_unknown_presence <- identical(modes, "explicit")
    canonical_rows$normal_present <- parse.seqz.manifest.logical(
        canonical_rows$normal_present, "normal_present",
        allow_blank = allow_unknown_presence)
    canonical_rows$tumor_present <- parse.seqz.manifest.logical(
        canonical_rows$tumor_present, "tumor_present",
        allow_blank = allow_unknown_presence)

    if (!any(canonical_rows$selected)) {
        stop("Partition manifest selects no chromosomes.", call. = FALSE)
    }
    if (modes %in% c("intersection", "canonical24") &&
        !identical(
            canonical_rows$selected,
            canonical_rows$normal_present & canonical_rows$tumor_present)) {
        stop("Partition manifest selection does not match the canonical input ",
            "chromosome intersection.", call. = FALSE)
    }
    autosomes <- seq_len(22L)
    if (identical(modes, "canonical24") &&
        (!all(canonical_rows$selected[autosomes]) ||
         !all(canonical_rows$normal_present[autosomes]) ||
         !all(canonical_rows$tumor_present[autosomes]))) {
        stop("canonical24 requires chr1..chr22 in both inputs; chrX and chrY ",
            "are optional.", call. = FALSE)
    }

    selected_rows <- canonical_rows$selected
    number_pattern <- "^[0-9]+$"
    if (any(!grepl(number_pattern, canonical_rows$data_rows[selected_rows])) ||
        any(!grepl(number_pattern, canonical_rows$byte_size[selected_rows])) ||
        any(nzchar(canonical_rows$file[!selected_rows])) ||
        any(nzchar(canonical_rows$data_rows[!selected_rows])) ||
        any(nzchar(canonical_rows$byte_size[!selected_rows]))) {
        stop("Invalid selected/unselected partition metadata in: ",
            manifest_path, call. = FALSE)
    }
    canonical_rows$data_rows <- suppressWarnings(
        as.numeric(canonical_rows$data_rows))
    canonical_rows$byte_size <- suppressWarnings(
        as.numeric(canonical_rows$byte_size))
    if (any(canonical_rows$analyzable !=
            (selected_rows & !is.na(canonical_rows$data_rows) &
             canonical_rows$data_rows > 0))) {
        stop("Partition manifest analyzable flags do not match row counts.",
            call. = FALSE)
    }

    expected_files <- basename(vapply(canonical, function(chr_i) {
        seqz.partition.path(prefix, chr_i)
    }, FUN.VALUE = character(1)))
    if (!identical(
            canonical_rows$file[selected_rows],
            expected_files[selected_rows])) {
        stop("Partition manifest file names do not match the output prefix.",
            call. = FALSE)
    }
    if (validate_files) {
        partition_paths <- vapply(canonical, function(chr_i) {
            seqz.partition.path(prefix, chr_i)
        }, FUN.VALUE = character(1))
        selected_paths <- partition_paths[selected_rows]
        selected_info <- file.info(selected_paths)
        if (any(!file.exists(selected_paths)) ||
            any(is.na(selected_info$size)) || any(selected_info$isdir) ||
            any(as.double(selected_info$size) !=
                canonical_rows$byte_size[selected_rows])) {
            stop("Selected partition files are missing or have changed since ",
                "the manifest was written.", call. = FALSE)
        }
        if (any(file.exists(partition_paths[!selected_rows]))) {
            stop("Unselected canonical partition files exist beside manifest: ",
                paste(canonical[!selected_rows][
                    file.exists(partition_paths[!selected_rows])],
                    collapse = ", "), call. = FALSE)
        }
        headers <- vapply(selected_paths, function(path_i) {
            readLines(path_i, n = 1L, warn = FALSE)
        }, FUN.VALUE = character(1))
        if (any(headers != seqz.partition.header())) {
            stop("Selected partition files have an invalid seqz header.",
                call. = FALSE)
        }
    }

    ignored_rows <- manifest$record_type != "canonical"
    if (any(parse.seqz.manifest.logical(
            manifest$selected[ignored_rows], "selected")) ||
        any(parse.seqz.manifest.logical(
            manifest$analyzable[ignored_rows], "analyzable")) ||
        any(nzchar(manifest$file[ignored_rows])) ||
        any(nzchar(manifest$data_rows[ignored_rows])) ||
        any(nzchar(manifest$byte_size[ignored_rows]))) {
        stop("Ignored-contig manifest records contain partition metadata.",
            call. = FALSE)
    }

    attr(canonical_rows, "path") <- manifest_path
    attr(canonical_rows, "selection_mode") <- modes
    attr(canonical_rows, "ignored_normal_contigs") <-
        manifest$chromosome[manifest$record_type == "ignored_normal"]
    attr(canonical_rows, "ignored_tumor_contigs") <-
        manifest$chromosome[manifest$record_type == "ignored_tumor"]
    canonical_rows
}

read.seqz.partition.manifest <- function(prefix, strict = TRUE,
    validate_files = TRUE) {
    tryCatch(
        read.seqz.partition.manifest.checked(prefix,
            validate_files = validate_files),
        error = function(error) {
            if (strict) {
                stop(conditionMessage(error), call. = FALSE)
            }
            NULL
        }
    )
}

seqz.partition.files <- function(prefix, strict = TRUE, data_only = FALSE,
    validate_files = TRUE) {
    manifest <- read.seqz.partition.manifest(prefix, strict = strict,
        validate_files = validate_files)
    if (is.null(manifest)) {
        return(setNames(character(), character()))
    }
    available <- manifest$selected
    if (data_only) {
        available <- available & manifest$analyzable
    }
    chromosomes <- manifest$chromosome[available]
    setNames(
        vapply(chromosomes, function(chr_i) {
            seqz.partition.path(prefix, chr_i)
        }, FUN.VALUE = character(1)),
        chromosomes
    )
}

is.seqz.partition.prefix <- function(prefix) {
    !is.null(read.seqz.partition.manifest(prefix, strict = FALSE))
}

seqz.colspec.to.colclasses <- function(col_types) {
    if (!is.character(col_types) || length(col_types) != 1L) {
        stop("col_types must be a single compact column type string.")
    }

    spec <- strsplit(col_types, split = "", fixed = TRUE)[[1]]
    mapping <- c(
        c = "character",
        i = "integer",
        d = "numeric",
        n = "numeric",
        l = "logical",
        T = "POSIXct",
        D = "Date",
        t = "character",
        `_` = "NULL",
        `-` = "NULL",
        `?` = NA_character_
    )

    bad <- spec[!(spec %in% names(mapping))]
    if (length(bad) > 0L) {
        stop("Unsupported col_types value(s): ", paste(unique(bad),
            collapse = ", "), call. = FALSE)
    }

    unname(mapping[spec])
}

empty.seqz.tsv <- function(col_types, col_names) {
    col_classes <- seqz.colspec.to.colclasses(col_types)
    keep <- is.na(col_classes) | col_classes != "NULL"
    empty_column <- function(class_name) {
        if (is.na(class_name)) {
            return(logical())
        }
        switch(
            class_name,
            character = character(),
            integer = integer(),
            numeric = numeric(),
            logical = logical(),
            POSIXct = as.POSIXct(character()),
            Date = as.Date(character()),
            stop("Unsupported empty column class: ", class_name,
                call. = FALSE)
        )
    }
    columns <- lapply(col_classes[keep], empty_column)
    x <- as.data.frame(columns, stringsAsFactors = FALSE,
        check.names = FALSE)
    if (is.character(col_names)) {
        if (length(col_names) != length(col_classes)) {
            stop("col_names length must match col_types length.")
        }
        names(x) <- col_names[keep]
    } else if (identical(col_names, FALSE)) {
        names(x) <- paste0("X", which(keep))
    }
    x
}

read.seqz.tsv <- function(file, col_types, skip = 0L, n_max = Inf,
    col_names = TRUE, progress = FALSE, ...) {
    col_classes <- seqz.colspec.to.colclasses(col_types)
    keep <- is.na(col_classes) | col_classes != "NULL"
    nrows <- -1L
    if (!is.null(n_max) && is.finite(n_max)) {
        nrows <- as.integer(n_max)
    }

    x <- utils::read.delim(
        file = file,
        sep = "\t",
        header = identical(col_names, TRUE),
        skip = skip,
        nrows = nrows,
        colClasses = col_classes,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        comment.char = "",
        quote = "",
        ...
    )

    if (is.character(col_names)) {
        if (length(col_names) != length(col_classes)) {
            stop("col_names length must match col_types length.")
        }
        names(x) <- col_names[keep]
    } else if (identical(col_names, FALSE)) {
        names(x) <- paste0("X", which(keep))
    }

    x
}

read.seqz.partition <- function(prefix, chr_name, col_names, col_types, ...) {
    manifest <- read.seqz.partition.manifest(prefix, strict = TRUE)
    chr_name <- normalize.seqz.chromosome(chr_name)
    row_i <- manifest[manifest$chromosome == chr_name, , drop = FALSE]
    if (nrow(row_i) != 1L || !row_i$selected) {
        stop(
            paste0(
                "Chromosome '", chr_name,
                "' not available for partitioned seqz prefix '", prefix, "'."
            )
        )
    }
    if (!row_i$analyzable) {
        return(empty.seqz.tsv(col_types = col_types, col_names = col_names))
    }
    path <- seqz.partition.path(prefix, chr_name)
    read.seqz.tsv(file = path, col_types = col_types, skip = 1,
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
