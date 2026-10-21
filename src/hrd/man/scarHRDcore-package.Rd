\name{scarHRDcore-package}
\alias{scarHRDcore-package}
\alias{scarHRDcore}
\docType{package}
\title{Independent Segment-Only Genomic Scar Scoring}
\description{A pure-R derivative of scarHRD for human allele-specific
copy-number segments. No Sequenza, data.table, native compiler, external
reference download or clinical classification is required or supplied.}
\details{
Derived from sztup/scarHRD commit
\code{c98f8bc42ed0810393a98677d415114360616725}, upstream version 0.1.1.
Authors of the upstream method/code are Zsofia Sztupinszki and Nicolai Birkbak.
The full upstream MIT notice is installed as \code{UPSTREAM-LICENSE}, and
detailed source identities/scope differences as \code{UPSTREAM.md}.
Both human centromere tables are embedded from that pinned upstream revision.

This is not the original scarHRD package or a drop-in wrapper replacement.
It corrects the upstream generic wrapper's total-CN column mapping and
multi-sample result handling, normalizes ordering/chromosome labels, rejects
malformed intervals and handles empty arms explicitly. Upstream's core scoring
thresholds and gap/telomeric-proxy assumptions are retained. No seqz fitting or
ploidy-adjusted classifier is implemented.

Final Sequenza and ASCAT segment tables can be mapped to the generic schema
without installing either caller. ASCAT purity/ploidy summaries are not needed.

See \code{\link{hrd_score}}, \code{\link{hrd_read_segments}} and
\code{\link{hrd_cli}}. Validation against upstream functions is regression
evidence, not proof of biological or clinical accuracy.
}
