x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("predict_profile() combines the fixed effects and their covariance", {
  f <- run_model(hlm_model(hsb(), "mathach") |> level1("ses", center = "group") |>
                   level2("intercept", c("sector", "meanses"), random = TRUE) |> level2("ses", "sector"))
  p <- predict_profile(f, list(ses = 1, sector = 1, meanses = 0.5), list(ses = 0, sector = 0))
  g <- f$gamma; c1 <- c(1, 1, 0.5, 1, 1); c2 <- c(1, 0, 0, 0, 0)
  expect_equal(p$table$eta, c(sum(c1 * g), sum(c2 * g)))
  expect_equal(p$table$se[1], sqrt(drop(c1 %*% f$vcov %*% c1)))
  expect_equal(p$difference$se, sqrt(drop((c1 - c2) %*% f$vcov %*% (c1 - c2))))
  expect_error(predict_profile(f, list(nope = 1)), "not a predictor")
})

test_that("Bernoulli predictions give probabilities and odds ratios", {
  f <- run_model(hlm_model(hsb(), "female") |> outcome_distribution("bernoulli") |> level1("ses") |>
                   level2("intercept", "sector", random = TRUE))
  p <- predict_profile(f, list(sector = 1), list(sector = 0))
  expect_equal(p$table$mean, plogis(p$table$eta))
  expect_equal(p$difference$ratio, exp(unname(f$gamma[2])))
  expect_false(anyNA(p$table$eta_pa))
})
