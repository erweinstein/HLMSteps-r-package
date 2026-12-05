x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("the three-level meta-analysis matches metafor", {
  skip_if_not_installed("metadat")
  d <- metadat::dat.konstantopoulos2011
  hd <- hlm_data(d[, c("district", "school", "year", "yi", "vi")], data.frame(district = unique(d$district)), id2 = "district")
  s <- hlm_model(hd, "yi") |> level2("intercept", random = TRUE)
  m <- meta_analysis(s, "vi")
  expect_equal(c(m$tau, m$sigma2_w), c(0.0650619, 0.0327365), tolerance = 1e-5)
  expect_equal(m$fixed$estimate, 0.1847132, tolerance = 1e-6)
  expect_equal(m$fixed$se, 0.0845559, tolerance = 1e-5)
  # without within-study heterogeneity it is the V-known model
  f <- run_model(s |> known_variance("vi"))
  expect_equal(m$tests$deviance[1], f$deviance, tolerance = 1e-8)
})

test_that("the example's moderators come out", {
  d <- hlm_data(read.csv(x("meta1.csv")), read.csv(x("meta2.csv")), id2 = "study")
  m <- meta_analysis(hlm_model(d, "es") |> level1("reading") |> level2("intercept", "randomized", random = TRUE), "v", method = "ML")
  expect_equal(nrow(m$fixed), 3); expect_equal(m$k, 127); expect_equal(m$J, 40)
  expect_equal(sum(m$i2), 1)
  expect_error(meta_analysis(hlm_model(d, "es") |> level1("reading") |> level2("reading", random = TRUE), "v"), "random intercept only")
})
