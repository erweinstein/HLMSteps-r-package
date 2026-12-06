# The random interaction classification of two-way cross-classified models, likelihood-ratio
# tests of each classification and Hedeker's intraclass correlations (Dec 5, 2026), checked
# against lme4 on simulated data.

sim <- function(seed = 11) {
  set.seed(seed)
  R <- 30; C <- 8; n <- 900
  r <- sample(R, n, TRUE); k <- sample(C, n, TRUE)
  cell <- interaction(r, k, drop = TRUE)
  y <- 2 + rnorm(R, sd = 0.8)[r] + rnorm(C, sd = 0.5)[k] + rnorm(nlevels(cell), sd = 0.4)[cell] + 0.3 * (x <- rnorm(n)) + rnorm(n)
  data.frame(r = r, k = k, x = x, y = y)
}

test_that("cells' random effects match lme4 (ML and REML)", {
  skip_if_not_installed("lme4")
  dat <- sim(); d <- hlm_data_crossed(dat, row_id = "r", col_id = "k")
  s <- interaction_crossed(level1_crossed(hlm_model_crossed(d, "y"), "x"))
  for (m in c("ML", "REML")) {
    f <- run_crossed(s, m)
    g <- lme4::lmer(y ~ x + (1 | r) + (1 | k) + (1 | r:k), dat, REML = m == "REML")
    vc <- as.data.frame(lme4::VarCorr(g))
    expect_equal(f$deviance, if (m == "REML") lme4::REMLcrit(g) else deviance(g), tolerance = 1e-6)
    expect_equal(f$tau_cell[1, 1], vc$vcov[vc$grp == "r:k"], tolerance = 1e-3)   # (lme4 stops short of the REML optimum here)
    expect_equal(f$tau_row[1, 1], vc$vcov[vc$grp == "r"], tolerance = 1e-3)
    expect_equal(unname(f$gamma), unname(lme4::fixef(g)), tolerance = 1e-5)
  }
  f <- run_crossed(s, "REML")
  expect_null(f$chisq)                     # HCM2's chi-square tests have no place for the cells
  expect_named(f$lrt, c("rows", "cols", "cells"))
  f0 <- run_crossed(interaction_crossed(s, FALSE), "REML", lrt = FALSE)
  expect_equal(f$lrt$cells$deviance0, f0$deviance)
  r <- residuals(f, "cell"); expect_equal(sum(r$N), f$n); expect_equal(nrow(r), f$cells)
  out <- capture.output(print(f)); expect_true(any(grepl("the same r and k units", out, ignore.case = TRUE)))
})

test_that("Hedeker's intraclass correlations", {
  dat <- sim(5); d <- hlm_data_crossed(dat, row_id = "r", col_id = "k")
  f <- run_crossed(hlm_model_crossed(d, "y"), "REML")
  I <- hlmsteps:::.cc_interpret(f)
  tr <- f$tau_row[1, 1]; tc <- f$tau_col[1, 1]; tot <- tr + tc + f$sigma2
  expect_equal(vapply(I$icc, `[[`, 1, "value"), c(tr, tc, tr + tc) / tot)
  expect_equal(f$lrt$rows$p, 0.5 * pchisq(f$lrt$rows$lr, 1, lower.tail = FALSE))
})

test_that("the cells' effects in the JSON interface", {
  dat <- sim(); d <- hlm_data_crossed(dat, row_id = "r", col_id = "k")
  sp <- crossed_spec_from_list(list(outcome = "y", cells_random = TRUE, estimation = list(method = "REML")), d)
  expect_true(isTRUE(sp$settings$cells)); expect_true(crossed_spec_to_list(sp)$cells_random)
  res <- crossed_results(run_crossed(sp, "REML"))
  expect_equal(res$cells, run_crossed(sp, "REML")$cells); expect_false(is.null(res$tau_cell)); expect_length(res$lrt, 3)
  dat$yb <- as.integer(dat$y > 2); db <- hlm_data_crossed(dat, row_id = "r", col_id = "k")
  sb <- interaction_crossed(outcome_distribution(hlm_model_crossed(db, "yb"), "bernoulli"))
  expect_error(run_crossed(sb, "ML"), "linear models")
})
