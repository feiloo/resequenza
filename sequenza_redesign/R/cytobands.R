get_cytobands <- function(assembly) {
    if (!identical(assembly, "hg38")) {
        stop(
            "sequenza_redesign packages cytobands only for assembly='hg38'",
            call. = FALSE
        )
    }
    .hg38_cytobands_minimal
}

