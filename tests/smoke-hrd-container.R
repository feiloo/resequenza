# One non-zero, hand-calculated score in two input formats, not a parity suite.
stopifnot(file.access("/data", 2L) == 0L, nzchar(Sys.which("hrd-score")))
x <- data.frame(SampleID = "container-smoke",
    Chromosome = c("chr1", "chr1", paste0("chr", 1:22)),
    Start_position = c(1, 20000002, 200000001, rep(1, 21)),
    End_position = c(20000001, 200000000, 248000000, rep(150000000, 21)),
    total_cn = 2, A_cn = c(2, 1, 2, rep(1, 21)), B_cn = c(0, 1, 0, rep(1, 21)))
inputs <- list(generic = x, ascat = data.frame(sample = x$SampleID, chr = x$Chromosome,
    startpos = x$Start_position, endpos = x$End_position, nMajor = x$A_cn, nMinor = x$B_cn))
for (format in names(inputs)) {
    input <- paste0("/data/segments with spaces-", format, ".tsv")
    output <- paste0("/data/scores-", format, ".tsv")
    utils::write.table(inputs[[format]], input, sep = "\t", quote = FALSE, row.names = FALSE)
    before <- unname(tools::md5sum(input))
    status <- system2("hrd-score", shQuote(c("--input", input, "--format", format,
        "--assembly", "hg38", "--output", output)))
    stopifnot(status == 0L)
    result <- utils::read.delim(output)
    stopifnot(nrow(result) == 1L, result$scope == "all_autosomes", result$n_autosomes == 22L,
        identical(as.numeric(unlist(result[1L, c("HRD_LOH", "TAI", "LST", "HRD_sum")])), c(2, 2, 2, 6)),
        result$input_format == format,
        result$input_md5 == before, identical(unname(tools::md5sum(input)), before),
        result$package_version == as.character(utils::packageVersion("scarHRDcore")))
    cat("PASS real-container CLI (", format,
        "): 24 segments, all 22 autosomes; LOH/TAI/LST = 2/2/2, sum 6\n", sep = "")
}
