test_that("zero is not a valid significance level or relative tolerance", {
  run <- function(...) ev_ttest(
    c(2, 3), prior = ev_prior("gaussian"),
    calibration_method = "deterministic", ...
  )

  expect_error(run(relative_tolerance = 0), "relative_tolerance")
  expect_error(run(alpha = 0), "0 < alpha < 1")
})

test_that("a calibration bracket starting at alpha warns without rejecting", {
  run <- function(alpha) ev_ttest(
    c(2, 3), prior = ev_prior("gaussian", location = 1, scale = 1),
    alpha = alpha, calibration_method = "deterministic", tolerance = 1e-3
  )

  # Use the computed lower endpoint so equality is exact.
  path <- run(0.05)$path
  lo <- path$calibration_lower[[1]]
  expect_gt(path$p_eville[[1]], lo)

  expect_warning(fit <- run(lo), "calibration bracket straddles alpha at n = 2")
  expect_equal(fit$calibration_ambiguous_n, 2L)
  expect_true(is.na(fit$stopping_times[["eVille"]]))
})
