if (requireNamespace("testthat", quietly = TRUE)) {
    library(testthat)
    library(sequenza)
    test_check("sequenza")
} else {
    message("testthat is not installed; skipping testthat tests")
}
