if (!requireNamespace("testthat", quietly = TRUE)) {
    stop("testthat is required: refusing to skip the sequenza test suite")
}

library(testthat)
library(sequenza)
test_results <- test_check("sequenza")
if (length(test_results) == 0L) {
    stop("no sequenza testthat tests were executed")
}
cat("[INFO] Executed", length(test_results), "sequenza testthat test blocks\n")
