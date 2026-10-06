\name{hrd_read_segments}
\alias{hrd_read_segments}
\alias{hrd_from_sequenza}
\title{Read or Adapt an Allele-Specific Segment Table}
\usage{
hrd_read_segments(path, format = "generic", sample_id = NULL)
hrd_from_sequenza(segments, sample_id)
}
\arguments{
  \item{path}{Path to a rectangular, header-bearing TSV file. Quoted fields
  are supported, multiline fields are not.}
  \item{format}{\code{generic} for the named-column \code{hrd_score} schema or
  \code{sequenza} for a final Sequenza/resequenza segment table, not seqz.}
  \item{sample_id}{Required single sample identifier for Sequenza input.
  Generic input contains its own \code{SampleID} column and cannot override it.}
  \item{segments}{Sequenza/resequenza data frame containing \code{chromosome},
  \code{start.pos}, \code{end.pos}, \code{CNt}, \code{A} and \code{B}.}
}
\description{Maps explicit named columns to the generic allele-specific schema.
Does not load Sequenza, infer an assembly, refit calls or repair invalid data.}
\value{A data frame with the seven generic columns accepted by
\code{\link{hrd_score}}. Numerical and interval validation occurs when scoring.}
\examples{
s <- data.frame(chromosome = "chr1", start.pos = 1, end.pos = 100000000,
  CNt = 2, A = 1, B = 1)
hrd_from_sequenza(s, "example")
}
