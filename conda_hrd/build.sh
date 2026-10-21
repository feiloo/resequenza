#!/usr/bin/env bash
set -euo pipefail

"$PREFIX/bin/Rscript" --vanilla -e '
    meta <- read.dcf("DESCRIPTION")
    stopifnot(meta[1L, "Package"] == "scarHRDcore",
              meta[1L, "Version"] == Sys.getenv("PKG_VERSION"),
              meta[1L, "NeedsCompilation"] == "no")
    source("R/provenance.R")
    actual <- unname(tools::md5sum("R/hrd.R"))
    if (!identical(actual, .hrd_engine_md5))
        stop("scoring source fingerprint mismatch: expected ", .hrd_engine_md5,
             ", actual ", actual, "; review version/provenance explicitly")
'
"$PREFIX/bin/R" CMD INSTALL --library="$PREFIX/lib/R/library" .
install -m 755 "$RECIPE_DIR/hrd-score" "$PREFIX/bin/hrd-score"
