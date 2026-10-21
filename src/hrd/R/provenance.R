# Fingerprint of scoring/adapter source R/hrd.R (0.2.0 adds the ASCAT adapter).
# Packaging tests verify it against source; this is not an installed-file hash.
.hrd_engine_md5 <- "e8ca2468bce1f1ea6ea83b64f1c884b3"

.hrd_package_path <- function() {
    # Resolve this namespace, not a possibly different version on .libPaths().
    getNamespaceInfo(asNamespace("scarHRDcore"), "path")
}

.hrd_package_version <- function() {
    as.character(getNamespaceVersion("scarHRDcore"))
}
