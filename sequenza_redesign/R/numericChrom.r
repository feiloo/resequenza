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


numericChrom <- function(chrom) {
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

formatChrom <- function(chrom, prefix = FALSE) {
  numeric.chrom <- numericChrom(chrom)
  labels <- as.character(as.integer(numeric.chrom))
  labels[numeric.chrom == 23] <- "X"
  labels[numeric.chrom == 24] <- "Y"
  if (prefix) {
    labels <- paste0("chr", labels)
  }
  labels
}
