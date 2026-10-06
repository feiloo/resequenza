\name{hrd_score}
\alias{hrd_score}
\title{Score Genomic Scars from Allele-Specific Segments}
\usage{
hrd_score(segments, assembly, allow_partial = FALSE,
  coordinates = "1-based-closed")
}
\arguments{
  \item{segments}{A non-empty data frame with named columns \code{SampleID},
  \code{Chromosome}, \code{Start_position}, \code{End_position},
  \code{total_cn}, \code{A_cn}, and \code{B_cn}. Extra columns are ignored.}
  \item{assembly}{Explicit human assembly: \code{grch38}/\code{hg38} or
  \code{grch37}/\code{hg19}/\code{hg37}, case-insensitive.}
  \item{allow_partial}{Allow missing autosomes with a warning and an explicit
  partial-scope label. Partial results are not genome-wide HRD scores.}
  \item{coordinates}{\code{1-based-closed} (default) or
  \code{0-based-half-open}; coordinates are integer base pairs.}
}
\description{Calculates HRD-LOH, telomeric allelic imbalance (TAI), large-scale
transitions (LST), and their unadjusted sum using a segment-only scarHRD derivative.
No copy-number fitting, file writes or clinical classification are performed.}
\details{
Autosomal copy numbers must be finite integers in 0 to 200 with total equal to
the two allele counts. Alleles are unordered; rows are sorted deterministically.
Chromosome labels 1 to 22, X/Y or 23/24, optionally prefixed with chr, are accepted.
X/Y are excluded and their allele calls may be missing. Unknown contigs,
overlapping/reversed intervals and invalid autosomal calls fail. All 22 autosomes
are required unless \code{allow_partial} is true. Missing sample identifiers fail.

Threshold lengths follow upstream's end minus start convention, not inclusive
base counts. LOH spans must exceed 15 Mb and whole observed chromosome LOH and
homozygous deletion are excluded. TAI uses spans at least 1 Mb and a
length-weighted modal-total-CN rule per chromosome. Modal ties follow first
occurrence in canonical sample-wide chromosome/position order. LST removes
spans shorter than 3 Mb, remerges states, and counts pairs at least 10 Mb long
separated by strictly less than 3 Mb, within chromosome arms.

Inherited assumptions are retained: equal allele states merge across gaps;
LST extends innermost arm segments to centromere edges; TAI uses first/last
observed segments as telomeric proxies. Autosome presence does not certify
coverage. Supply genome-wide WES/WGS segmentation, not sparse panel/gene calls.
No clinical cutoff or biological validity is implied.
}
\value{One row per sample containing \code{HRD_LOH}, \code{TAI}, \code{LST},
\code{HRD_sum}, assembly, scope, missing-autosome and segment counts, method
version and upstream commit.}
\examples{
s <- data.frame(SampleID = "example", Chromosome = "chr1",
  Start_position = c(1, 20000002), End_position = c(20000001, 200000000),
  total_cn = c(2, 2), A_cn = c(2, 1), B_cn = c(0, 1))
# Deliberately chromosome-restricted example, not a genome-wide HRD score:
suppressWarnings(hrd_score(s, "hg38", allow_partial = TRUE))
}
