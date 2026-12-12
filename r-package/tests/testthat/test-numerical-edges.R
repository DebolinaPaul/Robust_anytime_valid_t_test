test_that("a valid first pair is enough; an invalid first pair cannot be skipped", {
  run <- function(x) ev_ttest(x, prior = ev_prior("gaussian"),
                              calibration_method = "deterministic")
  fit <- run(c(-1, 1))
  expect_equal(fit$path$n, 2L)
  expect_true(all(is.na(fit$stopping_times)))

  for (x in list(numeric(), 1, c(0, NA_real_), c(0, NaN), c(0, Inf)))
    expect_error(run(x), "finite|length")
  expect_error(run(c(1, 1, 2)), "variance")
})

test_that("equality at the first monitored p-value counts as rejection", {
  x <- c(2, 3)
  p <- ev_prior("gaussian")
  cal <- ev_calibration(p, method = "deterministic")
  first <- ev_ttest(x, p, calibration = cal)$path
  for (method in c("Ville", "eVille")) {
    alpha <- first[[if (method == "Ville") "p_ville" else "p_eville"]]
    expect_true(alpha > 0 && alpha < 1)
    at <- ev_ttest(x, p, alpha = alpha, calibration = cal)
    below <- ev_ttest(x, p, alpha = alpha - 1e-8, calibration = cal)
    expect_equal(unname(at$stopping_times[method]), 2L)
    expect_true(is.na(below$stopping_times[method]))
  }
})

test_that("nearly constant data retain the analytic Lebesgue evidence in extreme units", {
  x <- 1 + (0:7) * 2^-30
  n <- length(x)
  t <- sqrt(n) * mean(x) / sd(x)
  oracle <- 0.5 * log(2*pi / n) + (n/2) * log1p(t^2 / (n - 1))
  for (a in c(2^-500, 1, 2^500)) {
    got <- ev_log_mixture(a*x, ev_prior("lebesgue"))
    expect_true(is.finite(got))
    expect_lt(abs(got - oracle), 1e-6)
  }
})

test_that("a shifted one-sided horseshoe integrates through its density spike", {
  t <- -1.8708684117893888
  x <- c((t - 1)/2, (t + 1)/2)  # two observations with t-statistic t
  left  <- ev_prior("horseshoe", location = -3, scale = 1, alternative = "less")
  right <- ev_prior("horseshoe", location =  3, scale = 1, alternative = "greater")
  # Independent noncentral-t likelihood integration against the conditional prior.
  expected <- 0.1840738020484
  expect_lt(abs(ev_log_mixture(x, left) - expected), 2e-9)
  expect_lt(abs(ev_log_mixture(-x, right) - expected), 2e-9)
})

test_that("Monte Carlo brackets contain the empirical mean even at tiny p-values", {
  # Fixed null quantiles make a reproducible numerical fixture, not a null-size study.
  u <- qt(((1:129) - 0.5)/129, df = 1)
  cal <- ev_calibration(ev_prior("gaussian", scale = 1), method = "monte_carlo",
                        null_t = u, tolerance = 1e-8)
  # Closed-form Gaussian evidence at n=2 and t=u, with prior N(0,1).
  M2 <- sqrt(3) / (1 + 2/(1 + u^2))
  cval <- c(1.2, 2, 1e8)
  empirical <- vapply(cval, function(c) mean(pmin(1, M2/c)), numeric(1))
  got <- ev_pvalues(log(cval), cal, relative_tolerance = 1e-3)
  expect_true(all(got$mc_lower <= empirical + 1e-14))
  expect_true(all(got$mc_upper >= empirical - 1e-14))
  expect_true(all(got$mc_upper - got$mc_lower <= 1.01e-3 * empirical + 1e-14))
})
