# Ordinal, multinomial and count outcomes by full ML (adaptive quadrature or the Laplace
# approximation at each unit's posterior mode; R/chan.R and its Rust twin, chan.rs)

sim_counts <- function(J = 30, n = 6, seed = 7) {
  set.seed(seed)
  id <- rep(seq_len(J), each = n); x <- rnorm(J * n); w <- rep(rbinom(J, 1, 0.5), each = n)
  u <- rnorm(J, 0, 0.6)[id]
  mu <- exp(0.3 + 0.4 * x - 0.2 * w + u)
  ynb <- rnbinom(J * n, size = 1.5, mu = mu)
  yzip <- ifelse(runif(J * n) < plogis(-0.8 + 0.6 * x), 0, rpois(J * n, mu))
  hlm_data(data.frame(id = id, x = x, ynb = ynb, yzip = yzip), data.frame(id = seq_len(J), w = rep(c(0, 1), length.out = J)), id2 = "id")
}

sim_ordinal <- function(J = 30, n = 8, seed = 3) {
  set.seed(seed)
  id <- rep(seq_len(J), each = n); x <- rnorm(J * n); u <- rnorm(J, 0, 0.8)[id]
  eta <- 0.7 * x + u + rlogis(J * n)
  y <- cut(eta, c(-Inf, -0.5, 0.8, Inf), labels = FALSE) - 1
  hlm_data(data.frame(id = id, x = x, y = y), data.frame(id = seq_len(J), w = rnorm(J)), id2 = "id")
}

both <- function(s) {
  skip_if_not(hlmsteps:::.rust_available())
  old <- options(hlmsteps.backend = "rust"); on.exit(options(old))
  a <- run_model(s)
  options(hlmsteps.backend = "r")
  b <- run_model(s)
  list(rust = a, r = b)
}

test_that("negative binomial: the R and Rust versions agree", {
  d <- sim_counts()
  s <- level1(hlm_model(d, "ynb"), "x"); s <- outcome_distribution(s, "negbin"); s <- level2(s, "intercept", "w")
  f <- both(s)
  expect_equal(f$rust$deviance, f$r$deviance, tolerance = 1e-8)
  expect_equal(unname(f$rust$gamma), unname(f$r$gamma), tolerance = 1e-6)
  expect_equal(unname(f$rust$count$fixed_all), unname(f$r$count$fixed_all), tolerance = 1e-6)
  out <- capture.output(print(f$rust))
  expect_true(any(grepl("Dispersion (negative binomial", out, fixed = TRUE)))
  expect_true(any(grepl("Converged after", out)))
})

test_that("zero-inflated Poisson: the model for the excess zeros", {
  d <- sim_counts()
  s <- level1(hlm_model(d, "yzip"), "x"); s <- outcome_distribution(s, "zip"); s <- zero_inflation(s, "x")
  f <- both(s)
  expect_equal(f$rust$deviance, f$r$deviance, tolerance = 1e-8)
  r <- hlm_results(f$rust)
  expect_length(r$count_model$zero, 2)
  expect_null(r$count_model$alpha)
  out <- capture.output(print(f$rust))
  expect_true(any(grepl("Model for the excess zeros: logit(pi) = ", out, fixed = TRUE)))
  # a constant probability of a structural zero
  s0 <- level1(hlm_model(d, "yzip"), "x"); s0 <- outcome_distribution(s0, "zip")
  out0 <- capture.output(print(run_model(s0)))
  expect_false(any(grepl("*  ", out0[grepl("logit(pi)", out0, fixed = TRUE)], fixed = TRUE)))
})

test_that("ordinal and multinomial outcomes by AGQ: the R and Rust versions agree", {
  d <- sim_ordinal()
  s <- level1(hlm_model(d, "y"), "x"); s <- outcome_distribution(s, "ordinal"); s <- level2(s, "intercept", "w")
  s <- estimation(s, method = "AGQ", points = 7)
  f <- both(s)
  expect_equal(f$rust$deviance, f$r$deviance, tolerance = 1e-8)
  expect_equal(unname(f$rust$gamma), unname(f$r$gamma), tolerance = 1e-6)
  s2 <- level1(hlm_model(d, "y"), "x"); s2 <- outcome_distribution(s2, "multinomial"); s2 <- estimation(s2, method = "AGQ", points = 5)
  f2 <- both(s2)
  expect_equal(f2$rust$deviance, f2$r$deviance, tolerance = 1e-8)
  expect_equal(unname(f2$rust$gamma), unname(f2$r$gamma), tolerance = 1e-6)
})

test_that("the Laplace approximation converges, its SEs from the approximation itself", {
  d <- sim_ordinal()
  s <- level1(hlm_model(d, "y"), "x"); s <- outcome_distribution(s, "ordinal"); s <- estimation(s, method = "Laplace")
  f <- both(s)
  expect_true(f$rust$converged)
  expect_equal(f$rust$deviance, f$r$deviance, tolerance = 1e-7)
  expect_equal(sqrt(diag(f$rust$vcov)), sqrt(diag(f$r$vcov)), tolerance = 1e-4)
  # near the 15-point fit
  a <- run_model(estimation(s, method = "AGQ", points = 15))
  expect_lt(abs(f$rust$deviance - a$deviance), 2)
})

test_that("count families' refusals", {
  d <- sim_counts()
  expect_error(outcome_distribution(hlm_model(d, "x"), "negbin"), "must be a count")
  s <- outcome_distribution(level1(hlm_model(d, "ynb"), "x"), "negbin")
  expect_error(zero_inflation(s, "x"), "zero-inflated outcomes")
})
