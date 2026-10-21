\name{hrd_cli}
\alias{hrd_cli}
\alias{hrd_install_cli}
\title{Command-Line Scoring and Launcher Installation}
\usage{
hrd_cli(args = commandArgs(trailingOnly = TRUE))
hrd_install_cli(bin_dir, overwrite = FALSE)
}
\arguments{
  \item{args}{Character vector of CLI arguments; use \code{"--help"} or
  \code{"--version"} for information.}
  \item{bin_dir}{Directory in which to create a POSIX \code{hrd-score} launcher.}
  \item{overwrite}{Explicitly replace an existing regular launcher file.
  Symlinks, directories and the installed R entry point cannot be replaced.}
}
\description{The CLI uses the same installed scoring API as R callers.
The installer creates a small shell launcher for the current package instance.}
\details{
Required CLI options are \code{--input}, \code{--format} and \code{--assembly}.
Formats are \code{generic}, \code{sequenza} and \code{ascat}; see
\code{\link{hrd_read_segments}} for their named-column schemas.
Sequenza input also requires \code{--sample-id}. Optional switches are
\code{--output}, \code{--force}, \code{--coordinates} and \code{--allow-partial}.
Without \code{--output}, TSV goes to stdout; messages go to stderr. File output
is atomically published via a no-overwrite hard link, or rename with
\code{--force}. The filesystem must support that operation. Failure preserves
any previous output. The R function signals errors; the executable translates
errors to exit status 1.

CLI output includes source-engine MD5, package version, input MD5, input format
and coordinates as provenance. MD5 is a content identity, not a security claim.
The engine hash identifies the scoring/adapter source at build time, not an
installed lazy-load database. Scientific behavior is described in
\code{\link{hrd_score}}.

The generated launcher requires a POSIX shell and Rscript on PATH and embeds
the absolute path to this package's R library. It pins that library
without relying on the checkout, working directory, or R library environment
variables. Regenerate the launcher if the installed library is moved. Library
API and direct \code{Rscript --vanilla <package>/exec/hrd-score} usage do not
require a generated shell launcher; direct invocation requires the package on
the R library search path or \code{SCARHRD_R_LIB} set explicitly.
No root privileges are needed for a writable
user library and bin directory.
}
\value{\code{hrd_cli} invisibly returns the score data frame, or NULL for help
and version. \code{hrd_install_cli} invisibly returns the launcher path.}
\examples{
hrd_cli("--version")
}
