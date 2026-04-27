####################################################################
## Author: Gro Nilsen, Knut Liestl and Ole Christian Lingjrde.
## Maintainer: Gro Nilsen <gronilse@ifi.uio.no>
## License: Artistic 2.0
## Vendored from copynumber
## Reference: Nilsen and Liestl et al. (2012), BMC Genomics
####################################################################

#Function that finds p-arm stopping positions based on minimized cytoband information

##Input:
### cyto.data: dataframe with chromosome, end, band, and arm columns
### unit: the unit used to represent positions in data to be plotted (bp,kbp,mbp)

##Output:
### pstop: a vector giving the stopping positions for each p-arm (adjusted to match unit)

##Required by:
### getArms
### addChromlines
### getGlobPos
### getGlobal.xlim
### adjustSeg

##Requires : none

getArmandChromStop <- function(cyto.data, unit){

	if (!all(c("chromosome", "end", "arm") %in% names(cyto.data))) {
		stop("cyto.data must contain chromosome, end, and arm columns", call. = FALSE)
	}

	chrom <- cyto.data$chromosome
	use.chrom <- gsub("chr","",chrom)
	use.chrom[use.chrom=="X"] <- "23"
	use.chrom[use.chrom=="Y"] <- "24"
	num.chrom <- as.integer(use.chrom)

	p.rows <- cyto.data$arm == "p"
	if (anyNA(p.rows) || !any(p.rows)) {
		stop("cyto.data does not contain p-arm rows", call. = FALSE)
	}

	pos.pstop <- tapply(
		as.integer(cyto.data$end[p.rows]),
		num.chrom[p.rows],
		max
	)
	pstop <- rep(NA_real_, 24)
	pstop[as.integer(names(pos.pstop))] <- as.numeric(pos.pstop)
	if (anyNA(pstop)) {
		stop("cyto.data must contain p-arm boundaries for chr1..chr22, chrX, and chrY", call. = FALSE)
	}

	#Factor used to convert positions into desired unit
	f <- switch(unit,
		bp = 1,
		kbp = 10^(-3),
		mbp = 10^(-6),
		stop("unit must be one of bp, kbp, or mbp", call. = FALSE))

	return(list(pstop=pstop*f))

}
