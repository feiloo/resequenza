# Segment-only derivative of scarHRD, MIT, Copyright (c) 2020 Zsofia Sztupinszki.
# See LICENSE and UPSTREAM.md in this directory. No Sequenza or add-on R packages.

.hrd_upstream_commit <- "c98f8bc42ed0810393a98677d415114360616725"
.hrd_method <- "scarHRD-segments-v1"

.hrd_assembly <- function(assembly) {
    aliases <- c(hg38 = "grch38", grch38 = "grch38", hg19 = "grch37",
        hg37 = "grch37", grch37 = "grch37")
    if (length(assembly) != 1L || is.na(assembly) ||
        !tolower(assembly) %in% names(aliases)) {
        stop("assembly must be explicitly set to grch38/hg38 or grch37/hg19",
            call. = FALSE)
    }
    unname(aliases[tolower(assembly)])
}

.hrd_centromeres <- function(assembly) {
    # Exact human autosome values from the pinned upstream R/sysdata.rda.
    if (.hrd_assembly(assembly) == "grch38") {
        start <- c(1217, 918, 878, 482, 461, 585, 581, 432, 422, 380, 510,
            332, 165, 161, 175, 353, 227, 154, 242, 257, 109, 137) * 1e5
        end <- c(1251, 960, 940, 518, 514, 626, 621, 472, 455, 416, 558,
            378, 189, 182, 205, 384, 274, 215, 281, 304, 130, 174) * 1e5
    } else {
        start <- c(1215, 905, 879, 482, 461, 587, 580, 431, 473, 380, 516,
            333, 163, 161, 158, 346, 222, 154, 244, 256, 109, 122) * 1e5
        end <- c(1289, 968, 939, 527, 507, 633, 617, 481, 507, 423, 557,
            382, 195, 191, 207, 386, 258, 190, 286, 294, 143, 179) * 1e5
    }
    data.frame(start = start, end = end, row.names = paste0("chr", 1:22))
}

.hrd_columns <- c("SampleID", "Chromosome", "Start_position", "End_position",
    "total_cn", "A_cn", "B_cn")

.hrd_require_columns <- function(x, columns) {
    if (!is.data.frame(x) || !nrow(x)) {
        stop("segments must be a non-empty data frame", call. = FALSE)
    }
    if (anyDuplicated(names(x))) stop("duplicate column names", call. = FALSE)
    missing <- setdiff(columns, names(x))
    if (length(missing)) stop("missing columns: ", paste(missing, collapse = ", "),
        call. = FALSE)
}

# Convert a Sequenza/resequenza result table, NOT seqz or raw BAF/depth data.
# Sex-chromosome allele calls can be NA; scoring excludes X and Y explicitly.
hrd_from_sequenza <- function(segments, sample_id) {
    .hrd_require_columns(segments,
        c("chromosome", "start.pos", "end.pos", "CNt", "A", "B"))
    if (length(sample_id) != 1L || is.na(sample_id) || !nzchar(sample_id)) {
        stop("sequenza input requires one non-empty sample_id", call. = FALSE)
    }
    data.frame(SampleID = as.character(sample_id), Chromosome = segments$chromosome,
        Start_position = segments$start.pos, End_position = segments$end.pos,
        total_cn = segments$CNt, A_cn = segments$A, B_cn = segments$B,
        stringsAsFactors = FALSE)
}

# Final ASCAT allele calls; sample identities and coordinates are kept as given.
# Keep the original allele columns so shared scoring validation rejects invalid
# autosomal calls even when their sum happens to be a valid integer.
hrd_from_ascat <- function(segments) {
    .hrd_require_columns(segments,
        c("sample", "chr", "startpos", "endpos", "nMajor", "nMinor"))
    major <- suppressWarnings(as.numeric(as.character(segments$nMajor)))
    minor <- suppressWarnings(as.numeric(as.character(segments$nMinor)))
    data.frame(SampleID = as.character(segments$sample), Chromosome = segments$chr,
        Start_position = segments$startpos, End_position = segments$endpos,
        total_cn = major + minor, A_cn = segments$nMajor, B_cn = segments$nMinor,
        stringsAsFactors = FALSE)
}

# Read only explicit named-column TSV schemas; do not guess the caller/assembly.
hrd_read_segments <- function(path, format = "generic", sample_id = NULL) {
    if (length(format) != 1L || !format %in% c("generic", "sequenza", "ascat")) {
        stop("format must be generic, sequenza or ascat", call. = FALSE)
    }
    if (length(path) != 1L || is.na(path) || !file.exists(path) ||
        isTRUE(file.info(path)$isdir)) stop("input file does not exist", call. = FALSE)
    counts <- utils::count.fields(path, sep = "\t", quote = "\"",
        comment.char = "", blank.lines.skip = FALSE)
    if (length(counts) < 2L || anyNA(counts) || any(counts != counts[1L])) {
        stop("input must be a non-empty rectangular TSV (no multiline fields)",
            call. = FALSE)
    }
    x <- utils::read.delim(path, colClasses = "character", check.names = FALSE,
        row.names = NULL, fill = FALSE, comment.char = "", quote = "\"",
        na.strings = c("NA", ""))
    if (format == "sequenza") return(hrd_from_sequenza(x, sample_id))
    if (!is.null(sample_id)) {
        stop("sample_id is only for sequenza input; generic/ascat input supplies sample identifiers",
            call. = FALSE)
    }
    if (format == "ascat") return(hrd_from_ascat(x))
    .hrd_require_columns(x, .hrd_columns)
    x[, .hrd_columns, drop = FALSE]
}

.hrd_number <- function(x, name, minimum = 0, maximum = 2^53 - 1) {
    value <- suppressWarnings(as.numeric(as.character(x)))
    bad <- !is.finite(value) | value != floor(value) | value < minimum |
        value > maximum
    if (any(bad)) stop(name, " must contain finite integers in [", minimum,
        ", ", maximum, "]; invalid row ", which(bad)[1L], call. = FALSE)
    value
}

.hrd_normalize <- function(segments, coordinates) {
    .hrd_require_columns(segments, .hrd_columns)
    if (length(coordinates) != 1L || is.na(coordinates) ||
        !coordinates %in% c("1-based-closed", "0-based-half-open")) {
        stop("coordinates must be 1-based-closed or 0-based-half-open", call. = FALSE)
    }
    x <- segments[, .hrd_columns, drop = FALSE]
    x$SampleID <- as.character(x$SampleID)
    if (anyNA(x$SampleID) || any(!nzchar(trimws(x$SampleID))) ||
        any(trimws(x$SampleID) != x$SampleID) ||
        any(grepl("[[:cntrl:]]", x$SampleID))) {
        stop("SampleID must be non-empty without control or surrounding whitespace",
            call. = FALSE)
    }
    chrom <- toupper(sub("^chr", "", as.character(x$Chromosome), ignore.case = TRUE))
    chrom[!is.na(chrom) & chrom == "23"] <- "X"
    chrom[!is.na(chrom) & chrom == "24"] <- "Y"
    if (anyNA(chrom) || any(!chrom %in% c(as.character(1:22), "X", "Y"))) {
        stop("unsupported chromosome; only human 1..22, X/Y (or 23/24) are accepted",
            call. = FALSE)
    }
    x$Chromosome <- paste0("chr", chrom)
    x$Start_position <- .hrd_number(x$Start_position, "Start_position",
        minimum = if (coordinates == "1-based-closed") 1 else 0)
    x$End_position <- .hrd_number(x$End_position, "End_position", minimum = 1)
    if (coordinates == "0-based-half-open") x$Start_position <- x$Start_position + 1
    if (any(x$Start_position > x$End_position)) {
        stop("reversed or empty interval at row ",
            which(x$Start_position > x$End_position)[1L], call. = FALSE)
    }
    # Keep X/Y long enough to report excluded rows. Their missing allele calls
    # must not cause an autosome-only scorer to reject valid male CNV results.
    autosomes <- !chrom %in% c("X", "Y")
    for (column in c("total_cn", "A_cn", "B_cn")) {
        values <- rep(NA_real_, nrow(x))
        values[autosomes] <- .hrd_number(x[[column]][autosomes], column,
            maximum = 200)
        x[[column]] <- values
    }
    if (any(x$total_cn[autosomes] != x$A_cn[autosomes] + x$B_cn[autosomes])) {
        stop("total_cn must equal A_cn + B_cn on every autosomal segment",
            call. = FALSE)
    }
    major <- pmax(x$A_cn, x$B_cn)
    x$B_cn <- pmin(x$A_cn, x$B_cn)
    x$A_cn <- major
    x <- x[order(x$SampleID, match(x$Chromosome, paste0("chr", c(1:22, "X", "Y"))),
        x$Start_position, x$End_position, method = "radix"), , drop = FALSE]
    if (nrow(x) > 1L) {
        previous <- seq_len(nrow(x) - 1L)
        next_row <- previous + 1L
        overlap <- x$SampleID[previous] == x$SampleID[next_row] &
            x$Chromosome[previous] == x$Chromosome[next_row] &
            x$Start_position[next_row] <= x$End_position[previous]
        if (any(overlap)) {
            i <- which(overlap)[1L]
            stop("overlapping intervals for ", x$SampleID[i], " / ",
                x$Chromosome[i], call. = FALSE)
        }
    }
    rownames(x) <- NULL
    x
}

# Upstream merges successive equal allele states even across unobserved gaps.
# This intentionally preserves the historical scorer's segmentation assumptions.
.hrd_merge <- function(x) {
    n <- nrow(x)
    if (n < 2L) return(x)
    first <- c(TRUE, x$A_cn[-1L] != x$A_cn[-n] | x$B_cn[-1L] != x$B_cn[-n])
    out <- x[first, , drop = FALSE]
    out$End_position <- x$End_position[c(which(first)[-1L] - 1L, n)]
    out
}

.hrd_loh <- function(chromosomes) {
    sum(vapply(chromosomes, function(x) {
        if (all(x$B_cn == 0)) return(0L) # whole observed chromosome LOH
        x$A_cn <- pmin(x$A_cn, 1)
        x <- .hrd_merge(x)
        sum(x$B_cn == 0 & x$A_cn != 0 & x$End_position - x$Start_position > 15e6)
    }, integer(1)))
}

.hrd_tai <- function(chromosomes, centromeres) {
    chromosomes <- lapply(chromosomes, function(x) {
        .hrd_merge(x[x$End_position - x$Start_position >= 1e6, , drop = FALSE])
    })
    # Upstream modal-CN ties follow first occurrence sample-wide. Normalized
    # chromosome/position order makes that rule deterministic for shuffled input.
    totals <- unique(unlist(lapply(chromosomes, function(x) x$total_cn)))
    totals <- totals[totals != 0]
    sum(vapply(names(chromosomes), function(chrom) {
        x <- chromosomes[[chrom]]
        if (nrow(x) < 2L || !any(x$total_cn > 0)) return(0L)
        lengths <- x$End_position - x$Start_position
        weights <- vapply(totals, function(cn) sum(lengths[x$total_cn == cn]), numeric(1))
        modal_cn <- totals[which.max(weights)]
        ai <- if (modal_cn == 1 || modal_cn %% 2 == 0) {
            x$A_cn != x$B_cn
        } else {
            !(x$total_cn == modal_cn & x$B_cn != 0)
        }
        as.integer(ai[1L] && x$End_position[1L] < centromeres[chrom, "start"]) +
            as.integer(ai[nrow(x)] &&
                x$Start_position[nrow(x)] > centromeres[chrom, "end"])
    }, integer(1)))
}

.hrd_arm_lst <- function(x) {
    short <- which(x$End_position - x$Start_position < 3e6)
    while (length(short)) {
        x <- .hrd_merge(x[-short[1L], , drop = FALSE])
        short <- which(x$End_position - x$Start_position < 3e6)
    }
    n <- nrow(x)
    if (n < 2L) return(0L)
    large <- x$End_position - x$Start_position >= 10e6
    sum(large[-1L] & large[-n] & x$Start_position[-1L] - x$End_position[-n] < 3e6)
}

.hrd_lst <- function(chromosomes, centromeres) {
    sum(vapply(names(chromosomes), function(chrom) {
        x <- chromosomes[[chrom]]
        if (nrow(x) < 2L) return(0L)
        p <- .hrd_merge(x[x$Start_position <= centromeres[chrom, "start"], , drop = FALSE])
        q <- .hrd_merge(x[x$End_position >= centromeres[chrom, "end"], , drop = FALSE])
        # Preserve upstream arm-boundary extension, including across gaps.
        if (nrow(p)) p$End_position[nrow(p)] <- centromeres[chrom, "start"]
        if (nrow(q)) q$Start_position[1L] <- centromeres[chrom, "end"]
        .hrd_arm_lst(p) + .hrd_arm_lst(q)
    }, integer(1)))
}

# Public, side-effect-free scoring API. See README.md for the contract and limits.
hrd_score <- function(segments, assembly, allow_partial = FALSE,
    coordinates = "1-based-closed") {
    assembly <- .hrd_assembly(assembly)
    if (!is.logical(allow_partial) || length(allow_partial) != 1L || is.na(allow_partial)) {
        stop("allow_partial must be TRUE or FALSE", call. = FALSE)
    }
    x <- .hrd_normalize(segments, coordinates)
    centromeres <- .hrd_centromeres(assembly)
    results <- lapply(unique(x$SampleID), function(sample) {
        s <- x[x$SampleID == sample, , drop = FALSE]
        sex_rows <- s$Chromosome %in% c("chrX", "chrY")
        a <- s[!sex_rows, , drop = FALSE]
        if (!nrow(a)) stop("no autosomal segments for ", sample, call. = FALSE)
        missing <- setdiff(rownames(centromeres), a$Chromosome)
        if (length(missing) && !allow_partial) {
            stop("missing autosomes for ", sample, ": ", paste(missing, collapse = ","),
                "; partial scores require allow_partial=TRUE / --allow-partial",
                call. = FALSE)
        }
        if (length(missing)) warning("partial autosome score for ", sample,
            "; not a genome-wide HRD score", call. = FALSE)
        chromosomes <- lapply(unique(a$Chromosome), function(chrom) {
            .hrd_merge(a[a$Chromosome == chrom, , drop = FALSE])
        })
        names(chromosomes) <- unique(a$Chromosome)
        loh <- .hrd_loh(chromosomes)
        tai <- .hrd_tai(chromosomes, centromeres)
        lst <- .hrd_lst(chromosomes, centromeres)
        data.frame(SampleID = sample, HRD_LOH = loh, TAI = tai, LST = lst,
            HRD_sum = loh + tai + lst, assembly = assembly,
            scope = if (length(missing)) "partial_autosomes" else "all_autosomes",
            n_autosomes = length(chromosomes), missing_autosomes = paste(missing, collapse = ","),
            n_input_segments = nrow(s), n_autosomal_segments = nrow(a),
            n_excluded_sex_segments = sum(sex_rows), method = .hrd_method,
            upstream_commit = .hrd_upstream_commit, stringsAsFactors = FALSE)
    })
    do.call(rbind, results)
}
