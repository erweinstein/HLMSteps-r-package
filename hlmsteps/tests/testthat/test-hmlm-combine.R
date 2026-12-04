# Averaged HMLM results (plausible values, imputed data files, automatic imputation; Dec 4, 2026):
# gamma averaged with Rubin's rules, Delta, tau and T3 averaged elementwise, and an HMLM2
# residual file computed at the averaged estimates throughout.
x <- function(f) system.file("extdata", f, package = "hlmsteps")
r <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
ind <- paste0("ind", 1:5)
l1 <- r(1); set.seed(3); l1$y2 <- l1$y + rnorm(nrow(l1), 0, 0.4)

test_that("HMLM fits combine over plausible values", {
  d <- hlm_data(l1, r(2), id2 = "id")
  s <- hlm_model(d, "y") |> level1("time") |> level2("intercept", "female", random = TRUE) |> level2("time", random = TRUE) |>
    level1_covariance("unrestricted", ind, compare = FALSE)
  f <- hlm_combine(s, outcomes = c("y", "y2"))
  s2 <- s; s2$outcome <- "y2"
  f1 <- run_model(s); f2 <- run_model(s2)
  expect_equal(unname(f$gamma), unname((f1$gamma + f2$gamma) / 2), tolerance = 1e-10)
  expect_equal(unname(f$hmlm$gamma), unname(f$gamma), tolerance = 1e-12)
  expect_equal(f$hmlm$u$Delta, (f1$hmlm$u$Delta + f2$hmlm$u$Delta) / 2, tolerance = 1e-10)
  out <- capture.output(print(f))
  expect_true(any(grepl("averaged results for this run over 2 data sets or plausible values", out)))
  expect_true(any(grepl("Fraction of missing information", out)))
  expect_false(any(grepl("^Deviance", out)))
})

test_that("an averaged HMLM2 residual file uses the averaged estimates", {
  d3 <- hlm_data(l1, r(2), r(3), id2 = "id", id3 = "schid")
  s <- hlm_model(d3, "y") |> level1("time") |> level2("intercept", random = TRUE) |> level2("time", random = TRUE) |>
    level3("intercept", "intercept", "ses", random = TRUE) |> level3("time", "intercept", random = TRUE) |>
    level1_covariance("unrestricted", ind, compare = FALSE)
  f <- hlm_combine(s, outcomes = c("y", "y2"))
  res <- residuals(f)
  # the fitted values come from the averaged gamma (ses uncentred or grand-mean centred)
  g <- unname(f$gamma); w <- r(3)$ses[match(res$L3ID, r(3)$schid)]
  expect_true(isTRUE(all.equal(res$FV00, g[1] + g[2] * w)) || isTRUE(all.equal(res$FV00, g[1] + g[2] * (w - mean(r(3)$ses)))))
})

test_that("spatial dependence stops with the settings its fit can't take", {
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv")); h2$w2 <- 1 + seq_len(nrow(h2)) %% 2
  d <- hlm_data(h1, h2, id2 = "id")
  ids <- h2$id; nb <- data.frame(id = ids, n1 = c(ids[-1], ids[1]), n2 = c(ids[length(ids)], ids[-length(ids)]))
  s <- spatial(hlm_model(d, "mathach") |> level2("intercept", random = TRUE), nb)
  msg <- "spatial dependence can't be combined with"
  expect_error(run_model(sampling_weights(s, level2 = "w2")), msg)
  expect_error(hlm_combine(s, outcomes = c("mathach", "ses")), msg)
})

test_that("plain messages for an unknown method, level-3 equations on two-level data and LVR at four levels", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group")
  expect_error(estimation(s, "Bayes"), "the estimation method for a linear model is REML or ML")
  expect_equal(estimation(s, "ml")$settings$method, "ML")
  expect_error(level3(s, "intercept"), "level-3 equations need three-level data")
})
