\name{read.seqz}
\alias{read.seqz}
\alias{read.acgt}
\title{Read a seqz or acgt format file}

\description{
    Reads a partitioned seqz prefix produced by \code{sequenza_core} into R.
}

\usage{
    read.seqz(file, n_lines = NULL, col_types = "ciciidddcddccc", chr_name = NULL,
        col_names = c("chromosome", "position", "base.ref", "depth.normal",
            "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
            "GC.percent", "good.reads", "AB.normal", "AB.tumor",
            "tumor.strand"),...)
}

\arguments{
    \item{file}{partitioned seqz prefix. The package expects files with
        pattern \code{<prefix>_chrXX}, as produced by \code{sequenza_core}.}
    \item{col_types}{a compact string describing the classes of each column
        in the input file. The default value corresponds to the columns of a
        seqz file and is parsed by the package's base-R TSV reader.}
    \item{chr_name}{if specified, only the selected chromosome will be
        extracted instead of the entire file. The value must resolve to one
        of the partition chromosomes, for example \code{"chr5"} or \code{5}.}
    \item{n_lines}{vector of length 2 specifying the first and last line to
        read from the file. This argument is not supported for partitioned
        seqz inputs and will raise an error if specified.}
    \item{col_names}{names of the columns of the seqz file. The default
        corresponds to the column names of a seqz file.}
    \item{...}{additional arguments passed to the base-R TSV reader.}
}

\details{
    \code{read.seqz} only supports the partitioned \code{seqz} layout produced
    by the redesigned preprocessing path. The \code{file} argument must be a
    prefix whose chromosome partitions are stored as \code{<prefix>_chrXX}.
    The specific content of a \code{seqz} file is explained in the \code{value}
    section.
}

\format{
    A seqz file is a tab-separated text file with 14 columns and a header row.
    The first 3 columns are derived from the original \code{pileup}
    file and contain:
    \describe{
        \item{chromosome}{the chromosome name}
        \item{position}{the base position}
        \item{base.ref}{the base in the reference genome.
            Note that this is NOT necessarily the same base as in
            the normal specimen.}
    The remaining 10 columns contain the following information:
        \item{depth.normal}{read depth observed in the normal sample}
        \item{depth.tumor}{read depth observed in the tumor sample}
        \item{depth.ratio}{ratio of \code{depth.tumor} and \code{depth.normal}}
        \item{Af}{A-allele frequency observed in the tumor sample}
        \item{Bf}{B-allele frequency observed in the tumor sample in
            heterozygous positions}
        \item{zygosity.normal}{zygosity of the reference sample. "hom"
            corresponds to AA or BB, whereas "het" corresponds to AB or BA}
        \item{GC.percent}{GC-content (percent), calculated from the reference
            genome in fixed nucleotide windows }
        \item{good.reads}{number of reads that passed the quality threshold
            (threshold specified in the pre-processing software), in the
            tumor specimen}
        \item{AB.normal}{base(s) found in the germline sample; for heterozygous
            positions AB are sorted using the values of Af and Bf respectively}
        \item{AB.tumor}{base(s) found in the tumor sample not present in the
            normal specimen. The field include all the variants found in the
            tumor alignment, separated by a colon. Each variant contains the
            base and the observed frequency}
        \item{tumor.strand}{frequency of the variant nucleotides detected on
            the forward orientation. The field have a consistent structure with
            \code{AB.tumor}, indicating the fraction, relative to the total
            number of reads presenting the specific variant, orientated
            in the forward direction}
    }
}

\seealso{
  \code{read.delim}.
}

\examples{
   \dontrun{

    seqz_prefix <- "/path/to/sample.small.seqz"

    ## Read chromosome 1 from a partitioned seqz prefix.
    seqz_data <- read.seqz(seqz_prefix, chr_name = "chr1")

   }
}
