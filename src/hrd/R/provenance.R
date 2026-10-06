# Fingerprint of the unchanged, pre-packaging scoring/adapter source R/hrd.R.
# Packaging tests verify it against source; this is not an installed-file hash.
.hrd_engine_md5 <- "365f400c17490f2b365f28478e55b53b"

.hrd_package_path <- function() {
    # Resolve this namespace, not a possibly different version on .libPaths().
    getNamespaceInfo(asNamespace("scarHRDcore"), "path")
}

.hrd_package_version <- function() {
    as.character(getNamespaceVersion("scarHRDcore"))
}
