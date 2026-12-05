g <- function() read.csv(system.file("extdata", "rel_gstudy.csv", package = "hlmsteps"))

test_that("the G study's mean squares and reliability follow Shin & Raudenbush (2012)", {
  d <- g()
  r <- reliability_gstudy(d, "score", "setting", "rater", "block")
  a <- anova(lm(score ~ factor(block) + factor(setting) + factor(rater) + factor(setting):factor(rater), data = d))
  expect_equal(r$anova$MS, unname(a$`Mean Sq`))
  expect_equal(c(r$n, r$J, r$K, r$B), c(5, 10, 4, 6))
  expect_equal(r$reliability, 1 - r$anova$MS[4] / r$anova$MS[2])
  expect_equal(c(r$df1, r$df2), c(54, 162))
  # the interval inverts the F distribution of (1 - lambda) / (1 - lambda_hat)
  u <- 1 - r$reliability
  expect_equal(r$ci, 1 - u * qf(c(0.975, 0.025), 54, 162))
  expect_equal(r$p, pf(0.5 / u, 54, 162, lower.tail = FALSE))
  # the components' reliability at the G study's own design is the ANOVA estimate
  vc <- r$components
  expect_equal(unname(vc[["setting"]] / (vc[["setting"]] + vc[["setting_rater"]] / 4 + vc[["item"]] / 20)), r$reliability)
})

test_that("reliability_plan() gives the paper's reliabilities and solves for a size", {
  # Section 4: lambda(5, 1), lambda(10, 1), lambda(15, 1) = 0.37, 0.42, 0.45
  l <- vapply(c(5, 10, 15), function(n) reliability_plan(0.11, 0.11, 0.39, n = n, K = 1, J = 20, B = 6, K_test = 4)$lambda, 0)
  expect_equal(round(l, 2), c(0.37, 0.42, 0.45))
  p <- reliability_plan(0.11, 0.11, 0.39, n = 10, K = 4, J = 20, B = NULL, power = 0.9)
  expect_true(p$power >= 0.9)
  q <- reliability_plan(0.11, 0.11, 0.39, n = 10, K = 4, J = 20, B = p$B - 1)
  expect_true(q$power < 0.9)
  # the detectable reliability has exactly the power asked for
  x <- reliability_plan(0.11, 0.11, 0.39, n = 5, K = 4, J = 20, B = 3)
  df <- c(57, 171)
  expect_equal(pf(qf(0.95, df[1], df[2]) * (1 - x$detectable) / 0.5, df[1], df[2], lower.tail = FALSE), 0.8)
  expect_error(reliability_plan(0.11, 0.5, 0.39, n = NULL, K = 2, J = 20, B = 3), "can.t pass")
  expect_error(reliability_plan(0.11, 0.11, 0.39, n = 5, K = 1, J = 20), "at least 2 raters")
})

test_that("reliability_gstudy() refuses unbalanced designs", {
  d <- g()
  expect_error(reliability_gstudy(d[-1, ], "score", "setting", "rater", "block"), "same number of items")
  expect_error(reliability_gstudy(d[!(d$block == 1 & d$setting == unique(d$setting)[1]), ], "score", "setting", "rater", "block"), "same number of settings")
  expect_error(reliability_gstudy(d, "score", "nope", "rater"), "no variable named nope")
})
