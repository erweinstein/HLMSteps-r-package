x <- function(f) system.file("extdata", f, package = "hlmsteps")
ema <- function() hlm_data(read.csv(x("ema1.csv")), read.csv(x("ema2.csv")), id2 = "id")

test_that("with constant variances the location-scale model is the ordinary model", {
  s <- hlm_model(ema(), "mood") |> level1("alone") |> level2("intercept", random = TRUE)
  m <- location_scale(s, random_scale = FALSE, points = 5)
  f <- run_model(estimation(s, "ML"))
  expect_equal(m$deviance, f$deviance, tolerance = 1e-8)
  expect_equal(m$mean$estimate, unname(f$gamma), tolerance = 1e-5)
  expect_equal(exp(m$between$estimate), f$tau2[1, 1], tolerance = 1e-5, ignore_attr = TRUE)
  expect_equal(exp(m$within$estimate), f$sigma2, tolerance = 1e-5)
  expect_equal(m$standard$df, 0)
})

test_that("the location-scale model recovers a within-unit variance effect", {
  d <- ema(); keep <- d$l2$id <= 60
  d2 <- hlm_data(d$l1[d$l1$id %in% d$l2$id[keep], ], d$l2[keep, ], id2 = "id")
  s <- hlm_model(d2, "mood") |> level1("alone") |> level2("intercept", random = TRUE)
  m <- location_scale(s, within = "alone", association = FALSE, points = 5)
  expect_gt(m$within$estimate[2], 0.1)               # 0.3 in the simulation
  expect_gt(m$scale$estimate[1], 0.2)                # sigma_omega 0.5
  expect_lt(m$deviance, m$standard$deviance)
  expect_equal(nrow(m$units), 60)
  expect_error(location_scale(s, between = "alone"), "takes level-2 variables")
  expect_error(location_scale(level2(s, "alone", random = TRUE)), "random intercept only")
})
