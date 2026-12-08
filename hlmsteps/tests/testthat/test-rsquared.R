# Rights and Sterba's R-squared measures (Dec 8, 2026). Reference: r2mlm 0.3.8's r2mlm()
# on the same model fitted by lme4 1.1-35 (ML): mathach ~ 1 + ses_c + sector + meanses_c +
# ses_c:sector + (1 + ses_c | id), ses_c centered within schools, meanses_c at its mean.

x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("r_squared() agrees with r2mlm", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("sector", "meanses"), random = TRUE) |>
    level2("ses", "sector", random = TRUE)
  r <- r_squared(run_model(estimation(s, "ML")))
  expect_true(r$centered); expect_equal(r$within, c("10", "11")); expect_equal(r$between, c("01", "02"))
  expect_equal(unname(r$decomposition[, "total"]), c(0.048450374, 0.127700163, 0.002258973, 0.048796902, 0.772793589), tolerance = 2e-5)
  expect_equal(unname(r$decomposition[c(1, 3, 5), "within"]), c(0.058834488, 0.002743127, 0.938422386), tolerance = 2e-5)
  expect_equal(unname(r$decomposition[c(2, 4), "between"]), c(0.7235257, 0.2764743), tolerance = 2e-5)
  expect_equal(unname(r$r2[c("f", "fv", "fvm"), "total"]), c(0.176150536, 0.178409509, 0.227206411), tolerance = 2e-5)
  expect_equal(sum(r$decomposition[, "total"]), 1)
  expect_output(print(r), "Rights & Sterba")
})

test_that("r_squared() without group-mean centering gives the total decomposition only", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", "grand") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE))
  r <- r_squared(f)
  expect_false(r$centered)
  expect_equal(rownames(r$decomposition), c("fixed", "slope variation", "mean variation", "sigma2"))
  expect_equal(sum(r$decomposition[, "total"]), 1)
  # by hand: the fixed part is gamma' var(X) gamma, the rest from T, the random covariates' moments and sigma^2
  b <- f$build; g <- unname(f$gamma); Tm <- unname(f$tau2)
  fx <- drop(crossprod(g, stats::var(b$X) %*% g)); Sz <- stats::var(b$Z2); mz <- colMeans(b$Z2)
  tot <- fx + sum(Tm * Sz) + drop(crossprod(mz, Tm %*% mz)) + f$sigma2
  expect_equal(r$decomposition["fixed", "total"], fx / tot)
  expect_output(print(r), "aren't centered")
  # refused where it doesn't apply
  sb <- hlm_model(d, "minority") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", random = TRUE)
  expect_error(r_squared(run_model(sb)), "Rights and Sterba")
  # the run's results carry them
  res <- hlm_results(f)
  expect_equal(res$r2$decomposition[[1]]$total, r$decomposition[1, 1])
})
