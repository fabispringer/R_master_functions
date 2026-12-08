# Load only p_to_symbol from functions_plotting.R (avoids plotting dependencies)
local({
  exprs <- parse(file.path("..", "..", "functions_plotting.R"))
  is_def <- vapply(exprs, function(e) {
    is.call(e) && length(e) >= 2 && identical(as.character(e[[2]]), "p_to_symbol")
  }, logical(1))
  eval(exprs[is_def][[1]], envir = globalenv())
})

test_that("p_to_symbol uses conventional 0.05 threshold by default", {
  p <- c(0.0005, 0.005, 0.03, 0.07, 0.2, NA)
  expect_identical(p_to_symbol(p), c("***", "**", "*", "n.s.", "n.s.", NA))
})

test_that("p_to_symbol boundaries are strict", {
  expect_identical(p_to_symbol(c(0.001, 0.01, 0.05)), c("**", "*", "n.s."))
})

test_that("p_to_symbol supports FDR 0.1 cutoffs", {
  expect_identical(p_to_symbol(c(0.07, 0.1), cutoffs = c(0.001, 0.01, 0.1)), c("*", "n.s."))
})

test_that("p_to_symbol rejects mismatched or unsorted cutoffs", {
  expect_error(p_to_symbol(0.01, cutoffs = c(0.05, 0.01, 0.001)))
  expect_error(p_to_symbol(0.01, cutoffs = c(0.01, 0.05)))
})
