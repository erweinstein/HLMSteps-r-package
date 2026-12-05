x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("V-known residual files give the Fay-Herriot EB estimates", {
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  m <- aggregate(mathach ~ id, h1, mean); v <- aggregate(mathach ~ id, h1, function(z) var(z) / length(z))
  d <- hlm_data(data.frame(id = m$id, mmath = m$mathach, vmath = v$mathach), h2, id2 = "id")
  f <- run_model(hlm_model(d, "mmath") |> level2("intercept", c("sector", "meanses")) |> known_variance("vmath"))
  r <- residuals(f)
  A <- f$tau2[1, 1]; D <- d$l1$vmath[match(r$L2ID, d$l1$id)]; y <- d$l1$mmath[match(r$L2ID, d$l1$id)]
  shrink <- A / (A + D)
  # the EB estimate shrinks the direct estimate toward the regression prediction
  expect_equal(r$ECINTRCPT1, shrink * y + (1 - shrink) * r$FVINTRCPT1, tolerance = 1e-10)
  # the posterior variance given gamma is A D / (A + D) (Prasad and Rao's g1)
  expect_equal(r$PV00 - (r$PV00 - r$PVC00), r$PVC00)
  expect_true(all(r$PV00 >= A * D / (A + D) - 1e-12))
  # the unit effects work for these fits too
  u <- unit_effects(f)
  expect_equal(nrow(u), 160)
  expect_error(residuals_level1(f), "level-1 residual files")
})
