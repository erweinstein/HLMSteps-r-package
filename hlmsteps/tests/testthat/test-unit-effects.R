x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("unit_effects() ranks, thresholds and constrained Bayes estimates", {
  f <- run_model(hlm_model(hsb(), "mathach") |> level1("ses", center = "group") |>
                   level2("intercept", c("sector", "meanses"), random = TRUE) |> level2("ses", "sector", random = TRUE))
  u <- unit_effects(f, scale = "random effect")
  r <- residuals(f)
  expect_equal(sort(u$eb), sort(r$EBINTRCPT1))
  # expected ranks run from 1 to J and add up to J(J + 1)/2
  expect_equal(sum(u$expected_rank), 160 * 161 / 2)
  # not exactly the order of the estimates, since less certain units are pulled toward the middle
  expect_gt(cor(u$eb, -u$expected_rank, method = "spearman"), 0.95)
  expect_equal(range(u$percentile), c(0, 100), tolerance = 0.1)
  # the constrained Bayes estimates' spread is the true effects' estimated spread
  expect_equal(unname(attr(u, "spread")["constrained_bayes"]), sqrt(f$tau2[1, 1]), tolerance = 0.02)
  expect_true(attr(u, "spread")["eb"] < attr(u, "spread")["constrained_bayes"])
  # on the coefficient scale the estimates are EC = FV + EB
  v <- unit_effects(f)
  expect_equal(sort(v$eb), sort(r$ECINTRCPT1))
  w <- unit_effects(f, "ses", threshold = 2)
  expect_equal(w$p_above, 1 - pnorm((2 - w$eb) / w$sd))
  expect_error(unit_effects(f, "nope"), "not a random coefficient")
})
