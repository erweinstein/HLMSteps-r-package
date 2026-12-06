# Variance as a function of a predictor (Dec 6, 2026)
test_that("a random slope's variance is quadratic in the predictor", {
  f <- function(n) utils::read.csv(system.file("extdata", n, package = "hlmsteps"))
  d <- hlm_data(f("hsb1.csv"), f("hsb2.csv"), id2 = "id")
  s <- level2(level1(hlm_model(d, "mathach"), "ses", "group"), "ses", random = TRUE)
  fit <- run_model(s)
  v <- variance_function(fit, "ses", values = c(-1, 0, 2))
  T2 <- fit$tau2
  expect_equal(v$level2, T2[1, 1] + 2 * c(-1, 0, 2) * T2[1, 2] + c(-1, 0, 2)^2 * T2[2, 2])
  expect_equal(v$level1, rep(fit$sigma2, 3))
  expect_equal(v$share_level2 + v$share_level1, rep(1, 3))
  expect_output(print(v), "Variance as a function of SES")
  # the level-1 variance log-linear in its predictors
  g <- run_model(level1_variance(estimation(s, method = "ML"), "ses"))
  w <- variance_function(g, "ses", values = c(-1, 1))
  expect_equal(w$level1, exp(g$hetero$coef[1] + c(-1, 1) * g$hetero$coef[2]), ignore_attr = TRUE)
})

test_that("multiple-membership variances are scaled by the sums of squared weights", {
  x <- function(k) utils::read.csv(system.file("extdata", paste0("mmmc_", k, ".csv"), package = "hlmsteps"))
  d <- hlm_data_mm(x("students"), c("school1", "school2"), c("wsch1", "wsch2"), x("schools"), "school",
                   more = mm_classification(c("la1", "la2"), c("wla1", "wla2"), x("las"), "la"))
  s <- level2_mm(level1_mm(hlm_model_mm(d, "score"), "ks2", "grand"), "ks2", members_random = TRUE)
  m <- run_mm(s, lrt = FALSE)
  v1 <- variance_function(m, "ks2", values = 1)
  v2 <- variance_function(m, "ks2", values = 1, sum_w2 = 0.5)
  expect_equal(v2$SCHOOL, v1$SCHOOL / 2)
  expect_equal(v1$LA, m$tau_more$LA[1, 1] * mean(rowSums(m$build$more$LA$W^2)))
})
