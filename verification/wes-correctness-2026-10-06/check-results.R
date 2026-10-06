# Independent read-only audit of WES result mathematics; no sequenza code loaded.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript check-results.R RUN_DIR RAW_GC_HIST LEGACY_RESULT_DIR")
run <- normalizePath(args[[1]], mustWork = TRUE)
histogram <- args[[2]]
legacy <- normalizePath(args[[3]], mustWork = TRUE)
report_dir <- dirname(run)
prefix <- file.path(run, "seqz", "tumor_vs_normal.small.seqz")
result_dir <- file.path(run, "results")
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
result <- function(suffix) read_tsv(file.path(result_dir, paste0("tumor_vs_normal_", suffix)))
need <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
equal_numeric <- function(actual, expected, label, tolerance = 1e-10) {
    need(length(actual) == length(expected), paste(label, "length differs"))
    need(identical(is.na(actual), is.na(expected)), paste(label, "missingness differs"))
    ok <- !is.na(expected)
    need(all(is.finite(actual[ok])) && all(is.finite(expected[ok])), paste(label, "nonfinite value"))
    need(all(abs(actual[ok] - expected[ok]) <= tolerance * pmax(1, abs(expected[ok]))),
        paste(label, "numeric mismatch; maximum absolute error:",
            max(c(0, abs(actual[ok] - expected[ok])))))
}
summary <- list()
record <- function(key, value) {
    summary[[key]] <<- value
    cat(key, "=", value, "\n")
}
seg <- result("segments.txt")
mut <- result("mutations.txt")
meta_table <- result("metadata.tsv")
meta <- setNames(meta_table$value, meta_table$key)
manifest_table <- result("run_manifest.tsv")
manifest <- setNames(manifest_table$value, manifest_table$key)
need(meta[["sex"]] == "female" && manifest[["sex"]] == "female", "Wrong sex model")
need(manifest[["assembly"]] == "hg38" && manifest[["reference_profile"]] == "grch38", "Wrong reference profile")
need(nrow(seg) > 0 && all(is.finite(seg$LPP)), "Missing or nonfinite segment calls")
need(!any(seg$chromosome == "chrY") && !any(mut$chromosome == "chrY"), "Female result contains Y")
need(all(seg$CNn == 2) && all(mut$CNn == 2), "Wrong normal copy number")
need(all(seg$CNt >= 0 & seg$CNt <= 20 & seg$CNt == round(seg$CNt)), "Invalid total copy number")
known <- !is.na(seg$A) & !is.na(seg$B)
need(all(seg$A[known] + seg$B[known] == seg$CNt[known]) &&
    all(seg$A[known] >= seg$B[known]) && all(seg$B[known] >= 0), "Invalid allele copies")
need(identical(is.na(seg$A), is.na(seg$B)), "Partial allele no-call")
need(all(is.finite(mut$LPP)) && all(mut$Mt >= 0 & mut$Mt <= mut$CNt), "Invalid mutation copy calls")
record("segments", nrow(seg))
record("mutations", nrow(mut))
record("female_Y_segments", sum(seg$chromosome == "chrY"))
record("nonfinite_segment_scores", sum(!is.finite(seg$LPP)))

# Verify every raw GC/depth histogram count against the independent seqz scan.
gc <- result("gc_depth.tsv")
raw <- gc[gc$depth_type == "raw", c("sample", "gc", "depth", "count")]
expected_hist <- read_tsv(histogram)
key <- function(x) paste(x$sample, x$gc, x$depth, sep = "/")
need(!anyDuplicated(key(raw)) && !anyDuplicated(key(expected_hist)), "Duplicate histogram keys")
need(setequal(key(raw), key(expected_hist)), "Raw GC histogram keys differ")
equal_numeric(raw$count, expected_hist$count[match(key(raw), key(expected_hist))], "Raw GC histogram", 0)
means <- function(sample) {
    rows <- raw[raw$sample == sample, ]
    vapply(split(rows, rows$gc), function(x) sum(x$depth * x$count) / sum(x$count), numeric(1))
}
normal_mean <- means("normal")
tumor_mean <- means("tumor")
global_mean <- function(sample, type) {
    rows <- gc[gc$sample == sample & gc$depth_type == type, ]
    sum(rows$depth * rows$count) / sum(rows$count)
}
# Reconstruct normalized histogram counts as well, so the fitting model's
# average-depth factor does not rely on unchecked product normalization.
normalized_expected <- raw
for (sample in c("normal", "tumor")) {
    selected <- raw$sample == sample
    per_gc <- if (sample == "normal") normal_mean else tumor_mean
    normalized_expected$depth[selected] <- round(raw$depth[selected] /
        per_gc[as.character(raw$gc[selected])] * global_mean(sample, "raw"))
}
normalized_expected <- aggregate(count ~ sample + gc + depth,
    data = normalized_expected, FUN = sum)
normalized <- gc[gc$depth_type == "gc_normalized", c("sample", "gc", "depth", "count")]
need(!anyDuplicated(key(normalized)) && setequal(key(normalized), key(normalized_expected)),
    "Normalized GC histogram keys differ")
equal_numeric(normalized$count, normalized_expected$count[
    match(key(normalized), key(normalized_expected))], "Normalized GC histogram", 0)
record("normalized_gc_histogram_entries_verified", nrow(normalized))
expected_avg <- (global_mean("tumor", "gc_normalized") / global_mean("tumor", "raw")) /
    (global_mean("normal", "gc_normalized") / global_mean("normal", "raw"))
equal_numeric(as.numeric(meta[["avg_depth_ratio"]]), expected_avg, "Average normalized depth ratio")
record("raw_gc_histogram_entries_verified", nrow(raw))

warning_messages <- character()
baf_mode <- function(af, bf, weight) {
    if (length(bf) == 0L) return(NA_real_)
    if (length(bf) == 1L) return(bf[[1]])
    curve <- withCallingHandlers(
        density(c(bf, af), weights = c(weight, weight) / (2 * sum(weight))),
        warning = function(w) {
            warning_messages <<- c(warning_messages, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    peak <- curve$x[which.max(curve$y)]
    if (peak > 0.5) 1 - peak else peak
}
finite_sd <- function(x) if (length(x) < 2L) NA_real_ else sd(x)
details <- list()
for (chrom in unique(seg$chromosome)) {
    data <- read_tsv(paste0(prefix, "_", chrom))
    ratio <- round((data$depth.tumor / tumor_mean[as.character(data$GC.percent)]) /
                   (data$depth.normal / normal_mean[as.character(data$GC.percent)]), 3)
    intervals <- seg[seg$chromosome == chrom, ]
    need(all(is.finite(intervals$start.pos)) && all(is.finite(intervals$end.pos)) &&
        all(intervals$start.pos < intervals$end.pos), paste(chrom, "invalid interval"))
    if (nrow(intervals) > 1L)
        need(all(intervals$start.pos[-1] > head(intervals$end.pos, -1)), paste(chrom, "overlapping intervals"))
    for (i in seq_len(nrow(intervals))) {
        row <- intervals[i, ]
        in_segment <- data$position >= row$start.pos & data$position <= row$end.pos
        valid_ratio <- in_segment & is.finite(ratio) & is.finite(data$depth.normal) & data$depth.normal > 0
        valid_baf <- in_segment & data$zygosity.normal == "het" &
            is.finite(data$Af) & is.finite(data$Bf) & is.finite(data$good.reads) & data$good.reads >= 1
        weights <- sqrt(data$depth.normal[valid_ratio])
        expected_ratio <- if (sum(valid_ratio)) sum(ratio[valid_ratio] * weights) / sum(weights) else NA_real_
        expected_baf <- baf_mode(data$Af[valid_baf], data$Bf[valid_baf], data$good.reads[valid_baf])
        label <- paste(chrom, row$start.pos, row$end.pos, sep = ":")
        equal_numeric(row$N.ratio, sum(valid_ratio), paste(label, "N.ratio"), 0)
        equal_numeric(row$N.BAF, sum(valid_baf), paste(label, "N.BAF"), 0)
        equal_numeric(row$depth.ratio, expected_ratio, paste(label, "depth.ratio"))
        equal_numeric(row$sd.ratio, finite_sd(ratio[valid_ratio]), paste(label, "sd.ratio"))
        equal_numeric(row$sd.BAF, finite_sd(data$Bf[valid_baf]), paste(label, "sd.BAF"))
        equal_numeric(row$Bf, expected_baf, paste(label, "BAF density mode"))
        details[[length(details) + 1L]] <- data.frame(chromosome = chrom,
            start.pos = row$start.pos, end.pos = row$end.pos,
            ratio_observations_at_start = sum(valid_ratio & data$position == row$start.pos),
            baf_observations_at_start = sum(valid_baf & data$position == row$start.pos))
    }
    cat("Independent interval/statistics checks passed:", chrom, "\n")
}
details <- do.call(rbind, details)
write.table(details, file.path(report_dir, "segment-boundary-checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
record("segment_statistics_verified", nrow(details))
record("ratio_observations_at_segment_starts", sum(details$ratio_observations_at_start))
if (length(warning_messages)) {
    warnings <- as.data.frame(table(warning_messages), stringsAsFactors = FALSE)
    write.table(warnings, file.path(report_dir, "independent-density-warnings.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
    need(all(grepl("Selecting bandwidth \\*not\\* using 'weights'", warnings$warning_messages)),
         "Unexpected independent density warning")
}
record("weighted_density_bandwidth_warnings", length(warning_messages))

# Independently enumerate CN states and evaluate the specified t(df=5) score.
# No baf.bayes(), baf.model.fit(), model helpers, or package normalization are used.
normalize_sd <- function(observations, sds) {
    present <- !is.na(observations)
    available <- present & is.finite(sds) & sds > 0
    out <- rep(NA_real_, length(sds))
    if (any(available)) {
        out[present] <- sds[present]
        out[present & !available] <- median(sds[available])
        out[present] <- pmax(out[present], 0.001)
    }
    out
}
make_states <- function(max_cn) do.call(rbind, lapply(0:max_cn, function(cn)
    data.frame(CNt = cn, B = 0:floor(cn / 2))))
prepare <- function(rows, baf_weight) {
    list(rows = rows,
         ratio_scale = normalize_sd(rows$depth.ratio, rows$sd.ratio) /
             sqrt((rows$end.pos - rows$start.pos) / 1e6),
         baf_scale = normalize_sd(rows$Bf, rows$sd.BAF) / sqrt(baf_weight))
}
score <- function(evidence, states, cellularity, ploidy, diploid_prior = 1) {
    model_ratio <- expected_avg * ((1 - cellularity) + states$CNt * cellularity / 2) /
        ((1 - cellularity) + ploidy * cellularity / 2)
    model_baf <- (states$B * cellularity + 1 - cellularity) /
        (states$CNt * cellularity + 2 * (1 - cellularity))
    prior <- ifelse(states$CNt == 2, diploid_prior, 1)
    log_prior <- log(prior / sum(prior))
    out <- matrix(rep(log_prior, each = nrow(evidence$rows)),
                  nrow = nrow(evidence$rows))
    for (signal in c("ratio", "baf")) {
        observations <- if (signal == "ratio") log(evidence$rows$depth.ratio) else evidence$rows$Bf
        predictions <- if (signal == "ratio") log(model_ratio) else model_baf
        scale <- evidence[[paste0(signal, "_scale")]]
        present <- is.finite(scale) & !is.na(observations)
        if (any(present)) {
            z <- sweep(outer(observations[present], predictions,
                             function(observation, prediction) prediction - observation),
                       1L, scale[present], "/")
            values <- matrix(dt(as.vector(z), df = 5, log = TRUE),
                             nrow = sum(present))
            out[present, ] <- out[present, , drop = FALSE] + values
        }
    }
    out[!is.finite(out)] <- -Inf
    selected <- max.col(out, ties.method = "first")
    maximum <- out[cbind(seq_len(nrow(out)), selected)]
    need(all(is.finite(maximum)), "Independent model has no finite candidate")
    list(selected = selected, maximum = maximum)
}
states <- make_states(as.integer(meta[["CNt_max"]]))
final_evidence <- prepare(seg, rep(1, nrow(seg)))
calls <- score(final_evidence, states, as.numeric(meta[["cellularity"]]),
               as.numeric(meta[["ploidy"]]))
chosen <- states[calls$selected, ]
equal_numeric(seg$CNt, chosen$CNt, "Independent total CN", 0)
expected_b <- chosen$B
expected_a <- chosen$CNt - chosen$B
expected_a[!is.finite(final_evidence$baf_scale)] <- NA_real_
expected_b[!is.finite(final_evidence$baf_scale)] <- NA_real_
equal_numeric(seg$A, expected_a, "Independent major-allele CN", 0)
equal_numeric(seg$B, expected_b, "Independent minor-allele CN", 0)
equal_numeric(seg$LPP, calls$maximum, "Independent segment posterior", 1e-10)
record("segment_CN_states_and_scores_verified", nrow(seg))

grid <- result("cp_lpp_grid.tsv")
need(nrow(grid) > 0 && !anyDuplicated(grid[, c("ploidy", "cellularity")]) &&
    all(is.finite(grid$lpp)) && all(grid$lpp >= 0), "Invalid purity/ploidy grid")
fit_rows <- seg[seg$N.ratio > 10 & seg$N.BAF > 1 & seg$end.pos - seg$start.pos >= 3e6, ]
fit_evidence <- prepare(fit_rows, (fit_rows$end.pos - fit_rows$start.pos) / 1e6)
fit_states <- make_states(7)
log_support <- vapply(seq_len(nrow(grid)), function(i) sum(score(
    fit_evidence, fit_states, grid$cellularity[i], grid$ploidy[i],
    diploid_prior = 2)$maximum), numeric(1))
posterior <- exp(log_support - max(log_support))
posterior <- posterior / sum(posterior)
equal_numeric(grid$lpp, posterior, "Independent purity/ploidy posterior", 1e-9)
need(abs(sum(grid$lpp) - 1) < 1e-9, "Purity/ploidy posterior does not sum to one")
best <- which.max(posterior)
equal_numeric(as.numeric(meta[["cellularity"]]), grid$cellularity[best], "Selected cellularity")
equal_numeric(as.numeric(meta[["ploidy"]]), grid$ploidy[best], "Selected ploidy")
record("purity_ploidy_grid_points_verified", nrow(grid))
record("fit_segments", nrow(fit_rows))
record("cellularity", meta[["cellularity"]])
record("ploidy", meta[["ploidy"]])

# Historical comparison is diagnostic, not the correctness oracle.
old <- read_tsv(file.path(legacy, "tumor_vs_normal_segments.txt"))
interval_key <- function(x) paste(x$chromosome, x$start.pos, x$end.pos, sep = ":")
matched <- match(interval_key(seg), interval_key(old))
new_intervals <- which(is.na(matched))
old_intervals <- which(!interval_key(old) %in% interval_key(seg))
if (length(new_intervals) || length(old_intervals)) {
    need(all(seg$chromosome[new_intervals] == "chr15") &&
        all(old$chromosome[old_intervals] == "chr15"),
        "Unreviewed interval changes outside the chr15 PRE-001 ablation")
    ablation <- read_tsv(file.path(report_dir, "chr15-ablation.tsv"))
    for (which_data in c("corrected", "legacy")) {
        tested <- ablation[ablation$seqz_GC == which_data &
            ablation$normalization_histogram == which_data, ]
        observed <- if (which_data == "corrected") seg else old
        observed <- observed[observed$chromosome == "chr15", ]
        need(identical(paste(tested$start.pos, tested$end.pos),
            paste(observed$start.pos, observed$end.pos)),
            "Controlled GC ablation does not reproduce reviewed chr15 boundaries")
    }
}
shared <- which(!is.na(matched))
old_rows <- old[matched[shared], ]
equal_numeric(seg$N.ratio[shared] - old_rows$N.ratio,
              details$ratio_observations_at_start[shared], "CNV-004 ratio count delta", 0)
equal_numeric(seg$N.BAF[shared] - old_rows$N.BAF,
              details$baf_observations_at_start[shared], "CNV-004 BAF count delta", 0)
record("legacy_segments", nrow(old))
record("legacy_nonfinite_segment_scores", sum(!is.finite(old$LPP)))
record("legacy_only_Y_segments", sum(!interval_key(old) %in% interval_key(seg) & old$chromosome == "chrY"))
record("shared_legacy_intervals", length(shared))
record("GC_ablation_explained_new_intervals", length(new_intervals))
record("GC_ablation_explained_replaced_legacy_intervals", length(old_intervals))
record("changed_total_CN_on_shared_intervals", sum(seg$CNt[shared] != old_rows$CNt))
record("changed_allele_CN_on_shared_intervals", sum(seg$A[shared] != old_rows$A | seg$B[shared] != old_rows$B, na.rm = TRUE))
record("status", "PASS_WITH_RECORDED_DENSITY_WARNINGS")
write.table(data.frame(key = names(summary), value = unlist(summary)),
            file.path(report_dir, "result-checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
