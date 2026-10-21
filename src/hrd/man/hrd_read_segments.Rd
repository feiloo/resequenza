\name{hrd_read_segments}
\alias{hrd_read_segments}
\alias{hrd_from_sequenza}
\alias{hrd_from_ascat}
\title{Read or Adapt an Allele-Specific Segment Table}
\usage{
hrd_read_segments(path, format = "generic", sample_id = NULL)
hrd_from_sequenza(segments, sample_id)
hrd_from_ascat(segments)
}
\arguments{
  \item{path}{Path to a rectangular, header-bearing TSV file. Quoted fields
  are supported, multiline fields are not.}
  \item{format}{\code{generic} for the named-column \code{hrd_score} schema,
  \code{sequenza} for a final Sequenza/resequenza segment table (not seqz), or
  \code{ascat} for a final ASCAT segment table.}
  \item{sample_id}{Required single sample identifier for Sequenza input.
  Generic and ASCAT input contain their own \code{SampleID} or \code{sample}
  columns; supplying an override is an error.}
  \item{segments}{Sequenza/resequenza data frame containing \code{chromosome},
  \code{start.pos}, \code{end.pos}, \code{CNt}, \code{A} and \code{B}; or an
  ASCAT data frame containing \code{sample}, \code{chr}, \code{startpos},
  \code{endpos}, \code{nMajor} and \code{nMinor}. Extra columns are ignored.}
}
\description{Maps explicit named columns to the generic allele-specific schema.
Does not load Sequenza or ASCAT, infer an assembly, refit calls or repair invalid data.}
\details{ASCAT total copy number is computed as \code{nMajor + nMinor}; the
original allele calls, coordinates and sample identities are preserved. Use the
final integer allele calls, including balanced segments; no rounding or
purity/ploidy adjustment is applied. A purity/ploidy summary is not a segment
table and is not used. All shared scoring validation and autosome requirements
still apply.}
\value{A data frame with the seven generic columns accepted by
\code{\link{hrd_score}}. Numerical and interval validation occurs when scoring.}
\examples{
s <- data.frame(chromosome = "chr1", start.pos = 1, end.pos = 100000000,
  CNt = 2, A = 1, B = 1)
hrd_from_sequenza(s, "example")
a <- data.frame(sample = "example", chr = "chr1", startpos = 1,
  endpos = 100000000, nMajor = 1, nMinor = 1)
hrd_from_ascat(a)
}
