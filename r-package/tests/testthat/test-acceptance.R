test_that("the Myeloid example reproduces the reported stopping times", {
  # RPL38 Myeloid scores in ascending ModelID order.
  x <- c(
    -1.380266, -2.145474, -1.582594, -2.657914, -1.217929,
    -1.053355, -1.876488, -1.416731, -2.050196, -1.623992,
    -1.453196, -1.941555, -2.143044, -0.972360, -1.698510
  )

  # Gaussian fit from the 16 source lineages; Myeloid was held out.
  prior <- ev_prior(
    "gaussian", location = -7.73753662, scale = 1.33929556,
    alternative = "less"
  )

  fit <- ev_ttest(
    x, mu = 0, prior = prior, alpha = 0.05,
    calibration_method = "deterministic"
  )

  path <- as.data.frame(fit)
  results <- summary(fit)$results

  expect_equal(path$n, 2:15)
  expect_equal(results$first_rejection[results$method == "eVille"], 3L)
  expect_equal(results$first_rejection[results$method == "Ville"], 7L)
})
