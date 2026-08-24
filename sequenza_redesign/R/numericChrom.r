####################################################################
## Author: Gro Nilsen, Knut Liestl and Ole Christian Lingjrde.
## Maintainer: Gro Nilsen <gronilse@ifi.uio.no>
## License: Artistic 2.0
## Vendored from copynumber
## Reference: Nilsen and Liestl et al. (2012), BMC Genomics
####################################################################

# Convert documented canonical chromosome labels to numeric chromosome IDs.

##Input:
### chrom: vector with chromosomes; numeric or character

## Output:
### chrom: numeric vector with chromosome numbers

##Required by:
### getArms
### checkSegments
### multipcf
### selectSegments
### selectData
### fastPcf
### pcf
### checkAndRetrievePlotInput
### plotFreq
### plotHeatmap
### plotWeightedFreq
### winsorize
### aspcf
### adjustSeg
### checkChrom

##Requires:
### none


.numericChromIds <- function(chrom) {
  original <- chrom
  if (is.factor(chrom)) {
    chrom <- as.character(chrom)
  }

  if (is.numeric(chrom)) {
    numeric.chrom <- as.numeric(chrom)
  } else {
    if (!is.character(chrom)) {
      stop("chromosome labels must be numeric, character, or factor",
        call. = FALSE)
    }

    has.prefix <- grepl("^chr", chrom)
    labels <- sub("^chr", "", chrom)
    numeric.chrom <- rep(NA_real_, length(labels))

    autosome <- grepl("^([1-9]|1[0-9]|2[0-4])$", labels)
    numeric.chrom[autosome] <- as.numeric(labels[autosome])
    numeric.chrom[labels %in% c("x", "X")] <- 23
    numeric.chrom[labels %in% c("y", "Y")] <- 24

    # chr23/chr24 are not canonical aliases for chrX/chrY.
    numeric.chrom[has.prefix & labels %in% c("23", "24")] <- NA_real_
  }

  invalid <- is.na(numeric.chrom) | !is.finite(numeric.chrom) |
    numeric.chrom != floor(numeric.chrom) |
    numeric.chrom < 1 | numeric.chrom > 24
  if (any(invalid)) {
    invalid.labels <- as.character(original[invalid])
    invalid.labels[is.na(invalid.labels)] <- "<NA>"
    invalid.labels <- paste(sprintf("'%s'", unique(invalid.labels)),
      collapse = ", ")
    stop(sprintf(
      paste0("unsupported chromosome label(s): %s. Expected numeric IDs ",
        "1..24 or chr1..chr22, chrX, chrY"),
      invalid.labels), call. = FALSE)
  }

  numeric.chrom
}

usesChrPrefix <- function(chrom) {
  if (is.factor(chrom)) {
    chrom <- as.character(chrom)
  }
  if (is.numeric(chrom)) {
    return(FALSE)
  }
  if (!is.character(chrom) || length(chrom) == 0) {
    stop("chromosome labels must be a non-empty vector", call. = FALSE)
  }

  prefixed <- grepl("^chr", chrom)
  if (any(prefixed) && !all(prefixed)) {
    stop("chromosome labels must use one consistent chr-prefix convention",
      call. = FALSE)
  }
  all(prefixed)
}

canonicalChrom <- function(chrom) {
  if (length(chrom) == 0L) {
    return(character())
  }

  # This validation is intentionally separate from parsing. Inputs may use
  # either documented alias family, but one data set may not mix the two.
  usesChrPrefix(chrom)
  numeric.chrom <- .numericChromIds(chrom)
  labels <- as.character(as.integer(numeric.chrom))
  labels[numeric.chrom == 23] <- "X"
  labels[numeric.chrom == 24] <- "Y"
  paste0("chr", labels)
}

numericChrom <- function(chrom) {
  canonical <- canonicalChrom(chrom)
  labels <- sub("^chr", "", canonical)
  labels[labels == "X"] <- "23"
  labels[labels == "Y"] <- "24"
  as.numeric(labels)
}

formatChrom <- function(chrom, prefix = FALSE) {
  canonical <- canonicalChrom(chrom)
  if (prefix) canonical else sub("^chr", "", canonical)
}

sequenza.resolve.sex <- function(sex = NULL, female = NULL) {
  if (is.null(sex) && is.null(female)) {
    stop(
      "sex must be explicitly specified as exactly 'female' or 'male'",
      call. = FALSE
    )
  }

  if (!is.null(sex)) {
    if (!is.character(sex) || length(sex) != 1L || is.na(sex) ||
        !(sex %in% c("female", "male"))) {
      stop("sex must be exactly one of 'female' or 'male'", call. = FALSE)
    }
  }

  if (!is.null(female)) {
    if (!is.logical(female) || length(female) != 1L || is.na(female)) {
      stop("female must be one non-missing logical value", call. = FALSE)
    }
    legacy.sex <- if (female) "female" else "male"
    if (!is.null(sex) && !identical(sex, legacy.sex)) {
      stop(
        "sex conflicts with the explicitly supplied legacy female argument",
        call. = FALSE
      )
    }
    sex <- legacy.sex
  }

  list(sex = sex, female = identical(sex, "female"))
}

sequenza.sex.chromosomes <- function(XY = c(X = "chrX", Y = "chrY")) {
  if (length(XY) != 2L) {
    stop("XY must contain exactly the X and Y chromosome labels",
      call. = FALSE)
  }
  if (!is.null(names(XY)) && all(c("X", "Y") %in% names(XY))) {
    XY <- XY[c("X", "Y")]
  }
  canonical <- canonicalChrom(XY)
  if (!identical(unname(canonical), c("chrX", "chrY"))) {
    stop("XY must identify X followed by Y", call. = FALSE)
  }
  setNames(unname(canonical), c("X", "Y"))
}

sequenza.named.chromosome.list <- function(x, label) {
  if (is.null(x) || length(x) == 0L || is.null(names(x))) {
    return(x)
  }
  if (any(is.na(names(x))) || any(!nzchar(names(x)))) {
    stop(label, " has missing chromosome names", call. = FALSE)
  }
  canonical.names <- canonicalChrom(names(x))
  if (anyDuplicated(canonical.names)) {
    stop(label, " has duplicate canonical chromosome names", call. = FALSE)
  }
  names(x) <- canonical.names
  x
}

sequenza.extract.chromosome.labels <- function(sequenza.extract) {
  labels <- character()
  add <- function(values) {
    if (length(values) > 0L) {
      labels <<- c(labels, unique(as.character(values)))
    }
  }
  add(sequenza.extract$chromosomes)

  top.level <- c("segments", "mutations", "BAF", "ratio", "raw_ratio",
    "segments_samples")
  for (component in top.level) {
    tables <- sequenza.extract[[component]]
    if (!is.null(tables)) {
      add(names(tables))
      for (table in tables) {
        if (is.data.frame(table) && "chromosome" %in% names(table)) {
          add(table$chromosome)
        }
      }
    }
  }

  if (!is.null(sequenza.extract$depths)) {
    for (depth.type in sequenza.extract$depths) {
      for (tables in depth.type) {
        add(names(tables))
      }
    }
  }
  labels
}

sequenza.canonicalize.extract <- function(sequenza.extract) {
  labels <- sequenza.extract.chromosome.labels(sequenza.extract)
  if (length(labels) > 0L) {
    # Validate the prefix convention across the complete extraction object,
    # rather than allowing different components to normalize independently.
    canonicalChrom(labels)
  }

  top.level <- c("segments", "mutations", "BAF", "ratio", "raw_ratio",
    "segments_samples")
  for (component in top.level) {
    tables <- sequenza.extract[[component]]
    if (is.null(tables)) {
      next
    }
    tables <- sequenza.named.chromosome.list(tables, component)
    for (i in seq_along(tables)) {
      if (is.data.frame(tables[[i]]) &&
          "chromosome" %in% names(tables[[i]])) {
        tables[[i]]$chromosome <- canonicalChrom(
          tables[[i]]$chromosome
        )
      }
    }
    sequenza.extract[[component]] <- tables
  }

  if (!is.null(sequenza.extract$depths)) {
    for (depth.name in names(sequenza.extract$depths)) {
      depth.type <- sequenza.extract$depths[[depth.name]]
      for (sample.name in names(depth.type)) {
        depth.type[[sample.name]] <- sequenza.named.chromosome.list(
          depth.type[[sample.name]],
          paste(depth.name, sample.name, "depth windows")
        )
      }
      sequenza.extract$depths[[depth.name]] <- depth.type
    }
  }

  if (!is.null(sequenza.extract$chromosomes)) {
    sequenza.extract$chromosomes <- canonicalChrom(
      sequenza.extract$chromosomes
    )
  }
  sequenza.extract
}

sequenza.resolve.chromosome.list <- function(sequenza.extract,
    chromosome.list) {
  if (is.null(chromosome.list)) {
    chromosome.list <- names(sequenza.extract$segments)
  }
  canonicalChrom(chromosome.list)
}
