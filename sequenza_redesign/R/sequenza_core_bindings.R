sequenza_core_run_mpile2seqz_binning <- function(
    normal,
    tumor,
    out_prefix,
    reference,
    tabix = "tabix",
    regions = character(),
    verbose = FALSE,
    ignore_nonchr_contigs = FALSE,
    chromosome_selection = c("intersection", "canonical24"),
    nproc = 1L,
    depth_sum = 20L,
    qlimit = 53L,
    hom_t = 0.9,
    het_t = 0.25,
    het_f = -0.2,
    window = 50L,
    gc_window = 50L,
    samtools = "samtools",
    reference_profile = c("none", "grch38")) {
  chromosome_selection <- match.arg(chromosome_selection)
  reference_profile <- match.arg(reference_profile)
  out_prefix <- as.character(out_prefix)
  if (length(out_prefix) != 1L || is.na(out_prefix) || !nzchar(out_prefix)) {
    stop("out_prefix must be one nonempty path.", call. = FALSE)
  }
  old_manifest <- seqz.partition.manifest.path(out_prefix)
  if (file.exists(old_manifest) && !file.remove(old_manifest)) {
    stop("Cannot remove stale partition manifest: ", old_manifest,
      call. = FALSE)
  }

  result <- .Call(
    `_sequenza_sequenza_core_run_mpile2seqz_binning`,
    as.character(normal),
    as.character(tumor),
    as.character(tabix),
    as.character(out_prefix),
    as.character(reference),
    as.character(regions),
    as.logical(verbose),
    as.logical(ignore_nonchr_contigs),
    as.character(chromosome_selection),
    as.integer(nproc),
    as.integer(depth_sum),
    as.integer(qlimit),
    as.double(hom_t),
    as.double(het_t),
    as.double(het_f),
    as.integer(window),
    as.integer(gc_window),
    as.character(samtools),
    as.character(reference_profile)
  )

  manifest <- write.seqz.partition.manifest(out_prefix, result)
  result$manifest <- attr(manifest, "path")
  empty_partitions <- manifest$chromosome[
    manifest$record_type == "canonical" & manifest$selected &
      !manifest$analyzable
  ]
  if (length(empty_partitions) > 0L) {
    result$warnings <- c(
      result$warnings,
      paste0(
        "Selected partition(s) contain no seqz data rows and will be skipped ",
        "during analysis: ", paste(empty_partitions, collapse = ", ")
      )
    )
  }
  result
}
