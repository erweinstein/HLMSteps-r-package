# logspline_fit(): the Rust port and its R twin against the CRAN package logspline
# (whose C code both follow operation for operation, so the fits agree to rounding)

sets <- function() {
  set.seed(7)
  list(list(x = rnorm(500)), list(x = rt(1000, 3)), list(x = rgamma(300, 2)),
       list(x = c(rnorm(400), rnorm(200, 4, .5))), list(x = runif(400), lbound = 0, ubound = 1),
       list(x = rexp(500), lbound = 0), list(x = round(rnorm(800, 10, 2), 1)), list(x = -rexp(400), ubound = 0),
       list(x = rcauchy(300)))
}
fit_ls <- function(s, f) do.call(f, c(list(s$x), s[c("lbound", "ubound")][!vapply(s[c("lbound", "ubound")], is.null, TRUE)]))

test_that("logspline_fit() gives logspline::logspline()'s fits", {
  skip_if_not_installed("logspline")
  for (s in sets()) {
    a <- suppressWarnings(fit_ls(s, logspline::logspline))
    b <- fit_ls(s, logspline_fit)
    expect_equal(b$knots, a$knots, tolerance = 1e-10)
    expect_equal(c(b$coef.pol, b$coef.kts), c(a$coef.pol, a$coef.kts), tolerance = 1e-10)
    expect_equal(unname(b$logl), unname(a$logl), tolerance = 1e-10)
    q <- seq(min(s$x) - 1, max(s$x) + 1, length.out = 9); p <- c(0.001, 0.05, 0.5, 0.95, 0.999)
    # (far in a Cauchy sample's tail the cubic terms cancel, and the coefficients' last bits
    # show at 1e-9)
    expect_equal(logspline_density(q, b), logspline::dlogspline(q, a), tolerance = 1e-8)
    expect_equal(logspline_cdf(q, b), logspline::plogspline(q, a), tolerance = 1e-10)
    expect_equal(logspline_quantile(p, b), logspline::qlogspline(p, a), tolerance = 1e-10)
  }
})

test_that("logspline_fit(): the Rust port and the R twin agree exactly", {
  skip_if_not(.use_rust())
  for (s in sets()[c(1, 3, 5, 6, 9)]) {
    a <- fit_ls(s, logspline_fit)
    withr::with_options(list(hlmsteps.backend = "r"), {
      b <- fit_ls(s, logspline_fit)
      q <- seq(min(s$x), max(s$x), length.out = 7)
      expect_equal(logspline_cdf(q, b), logspline_cdf(q, a), tolerance = 1e-12)
      expect_equal(logspline_quantile(c(0.01, 0.5, 0.99), b), logspline_quantile(c(0.01, 0.5, 0.99), a), tolerance = 1e-12)
    })
    expect_identical(b$knots, a$knots)
    expect_equal(c(b$coef.pol, b$coef.kts), c(a$coef.pol, a$coef.kts), tolerance = 1e-14)
  }
  # the density integrates to 1, and an error where logspline() falls back on oldlogspline()
  f <- logspline_fit(sets()[[3]]$x)
  expect_equal(integrate(function(q) logspline_density(q, f), -Inf, Inf)$value, 1, tolerance = 1e-6)
  expect_error(logspline_fit(rnorm(5)), "not enough data")
  expect_error(logspline_fit(c(1, 2, 1, 2, 1, 2, 1, 2, 1, 2)), "Not enough unique values")
})

test_that("posterior densities and logspline Bayes factors", {
  skip_if_not(.use_rust())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("meanses", "sector"), random = TRUE) |>
    level2("ses", "meanses", random = FALSE)
  b <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 200, seed = 2))
  pd <- posterior_density(b, c("sigma2", "tau2[INTRCPT,INTRCPT]"))
  expect_equal(sort(unique(pd$parameter)), c("sigma2", "tau2[INTRCPT,INTRCPT]"))
  for (p in unique(pd$parameter)) {
    z <- pd[pd$parameter == p, ]
    expect_true(all(z$density >= 0)); expect_equal(nrow(z), 101)
  }
  bf <- bayes_factors(b)
  # only the cross-level interaction has 0 within its draws; there the three estimates agree
  expect_equal(which(is.finite(bf$log_bf10_ls)), 5L)
  expect_lt(abs(bf$log_bf10_ls[5] - bf$log_bf10_rb[5]), 0.3)
  expect_lt(abs(bf$log_bf10_ls[5] - bf$log_bf10[5]), 0.3)
})
