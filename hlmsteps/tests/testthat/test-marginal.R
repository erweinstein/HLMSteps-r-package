# Population-average (marginalized) coefficients from full-ML fits (R/marginal.R)
mdat <- function() {
  set.seed(7); J <- 30; n <- 6
  id <- rep(seq_len(J), each = n); x <- rnorm(J * n); w <- rep(rep(c(0, 1), length.out = J), each = n)
  mu <- exp(0.3 + 0.4 * x - 0.2 * w + rnorm(J, 0, 0.6)[id])
  ynb <- rnbinom(J * n, size = 1.5, mu = mu); yzip <- ifelse(runif(J * n) < plogis(-0.8 + 0.6 * x), 0, rpois(J * n, mu))
  hlm_data(data.frame(id = id, x = x, ynb = ynb, yzip = yzip), data.frame(id = seq_len(J), w = rep(c(0, 1), length.out = J)), id2 = "id")
}

test_that("a Poisson random-intercept model's marginalized intercept is gamma + tau / 2", {
  d <- mdat()
  f <- run_model(estimation(outcome_distribution(level2(level1(hlm_model(d, "ynb"), "x"), "intercept", "w"), "poisson"), method = "AGQ"))
  pa <- f$population_average
  expect_true(isTRUE(pa$marginal))
  expect_equal(unname(pa$gamma), unname(f$gamma + c(f$tau2[1, 1] / 2, 0, 0)), tolerance = 1e-8)
  out <- capture.output(print(f))
  expect_true(any(grepl("Population-average model, marginalized from the unit-specific estimates", out, fixed = TRUE)))
  expect_true(isTRUE(hlm_results(f)$pa_marginal))
})

test_that("marginal means agree with GLMMadaptive's marginal_coefs()", {
  d <- mdat()
  nb <- estimation(outcome_distribution(level2(level2(level1(hlm_model(d, "ynb"), "x"), "intercept", "w"), "x", random = TRUE), "negbin"), method = "AGQ", points = 15)
  f <- run_model(nb)
  # GLMMadaptive 0.9.9: mixed_model(ynb ~ x + w, random = ~ x | id, negative.binomial(), nAGQ = 15) gives these
  # estimates, and marginal_coefs(M = 1e6) at them 0.5079839, -0.0111478, 0.3168191 (Monte Carlo); the product rule's
  # values at the same estimates
  D <- matrix(c(0.26654505843, -0.05273229817, -0.05273229817, 0.19115618156), 2)
  m <- unname(hlmsteps:::.marg_coef(c(0.287048219460, 0.001440391555, 0.347778880137), D, hlmsteps:::.marg_design(f$spec, f$build, "negbin", 2)))
  expect_equal(m, c(0.5079839, -0.0111478, 0.3168191), tolerance = 2e-3)
  expect_equal(m, c(0.507539, -0.01082254, 0.3169154), tolerance = 1e-6)
  # with a random intercept in the zero model
  z <- run_model(estimation(zero_inflation(outcome_distribution(level1(hlm_model(d, "yzip"), "x"), "zip"), "x", random = TRUE), method = "AGQ", points = 15))
  expect_length(z$population_average$gamma, 2)
  expect_true(all(is.finite(diag(z$population_average$vcov))))
})
