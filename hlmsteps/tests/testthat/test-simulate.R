x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("simulate_model() recovers the values that made the data", {
  f <- run_model(hlm_model(hsb(), "mathach") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE))
  s <- simulate_model(f, nsim = 12, gamma = c("01" = 0))
  expect_equal(s$fixed$true, unname(replace(f$gamma, 2, 0)))
  expect_true(all(abs(s$fixed$bias) < 3 * s$fixed$sd / sqrt(12) + 1e-8))
  expect_equal(s$variance$true, c(diag(f$tau2), f$sigma2), ignore_attr = TRUE)
  expect_true(all(s$fixed$coverage >= 0.75))
  expect_lt(s$fixed$power[2], 0.5)        # no sector effect
  expect_equal(nrow(s$estimates), 12)
  # the same seed, the same data sets
  expect_equal(simulate_model(f, nsim = 2)$estimates, simulate_model(f, nsim = 2)$estimates)
  # variances with the fit's correlation
  t2 <- simulate_model(f, nsim = 1, tau = c(4, 1))$variance$true
  expect_equal(t2[1:2], c(4, 1))
  expect_error(simulate_model(f, gamma = 1:2), "all 3 fixed effects")
  expect_error(simulate_model(f, gamma = c("99" = 1)), "no fixed effect named 99")
  expect_error(simulate_model(f, tau = c(-1, 1)), "at least 0")
  expect_error(simulate_model(f, nsim = 0), "whole number")
})

test_that("simulate_model() refuses what it doesn't simulate", {
  f <- run_model(hlm_model(hsb(), "mathach") |> level1("ses") |> level2("intercept", random = TRUE) |> sampling_weights(level2 = "size"))
  expect_error(simulate_model(f), "two-level linear models and Bernoulli")
  expect_equal(hlmsteps:::.sim_chol(matrix(c(4, 2, 2, 1), 2)), matrix(c(2, 1, 0, 0), 2))
})
