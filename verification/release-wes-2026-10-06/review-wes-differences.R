# Small review table only; never replace a scientific baseline or result file.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: Rscript review-wes-differences.R OLD_RESULTS NEW_RESULTS REPORT")
read_segments <- function(directory) read.delim(file.path(directory,
    "tumor_vs_normal_segments.txt"), check.names = FALSE)
old <- read_segments(args[[1]])
new <- read_segments(args[[2]])
key <- function(x) paste(x$chromosome, x$start.pos, x$end.pos, sep = ":")
old_index <- match(key(new), key(old))
review <- data.frame(interval = key(new), old_interval_row = old_index,
    new_CN = new$CNt, old_CN = old$CNt[old_index],
    new_A = new$A, old_A = old$A[old_index], new_B = new$B, old_B = old$B[old_index],
    new_LPP = new$LPP, old_LPP = old$LPP[old_index],
    new_N_ratio = new$N.ratio, old_N_ratio = old$N.ratio[old_index],
    new_N_BAF = new$N.BAF, old_N_BAF = old$N.BAF[old_index],
    new_BAF = new$Bf, old_BAF = old$Bf[old_index],
    new_ratio = new$depth.ratio, old_ratio = old$depth.ratio[old_index],
    new_sd_BAF = new$sd.BAF, old_sd_BAF = old$sd.BAF[old_index])
changed <- is.na(old_index) | review$new_CN != review$old_CN |
    review$new_A != review$old_A | review$new_B != review$old_B | !is.finite(review$old_LPP)
stopifnot(!anyNA(changed), all(is.finite(new$LPP)))
write.table(review[changed, ], args[[3]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("Review rows (changed CN/alleles, formerly nonfinite, or changed interval):", sum(changed), "\n")
cat("Shared interval CN changes:", sum(review$new_CN != review$old_CN, na.rm = TRUE), "\n")
cat("Shared interval allele changes:", sum(review$new_A != review$old_A | review$new_B != review$old_B, na.rm = TRUE), "\n")
cat("Legacy nonfinite scores:", sum(!is.finite(old$LPP)), "; current:", sum(!is.finite(new$LPP)), "\n")
