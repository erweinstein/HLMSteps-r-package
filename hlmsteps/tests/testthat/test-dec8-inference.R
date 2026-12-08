# Dec 8, 2026 additions: tests of variance components, profile-likelihood intervals,
# influence diagnostics, variance measures for binary and count outcomes, small-sample
# d.f. for cross-classified and multiple-membership models, and the cluster bootstrap.
# Reference values come from RLRsim 3.1-9, lme4 1.1-35, HLMdiag 0.5.1, performance 0.20.0
# (insight 1.7.0), lmerTest 3.2.1, pbkrtest 0.5.5 and lmeresampler 0.2.4, run on the same
# models (see the comments).

x <- function(f) system.file("extdata", f, package = "hlmsteps")
hsb <- function() hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")

test_that("the exact restricted LRT reproduces RLRsim's exactRLRT, draw for draw", {
  d <- hsb()
  # a random intercept against none: exactRLRT(lmer(mathach ~ cses + meanses + (1 | id)), seed = 7)
  fA <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "meanses", random = TRUE) |> level2("ses", random = FALSE))
  v <- test_variance(fA, nsim = 2000, seed = 7)
  expect_equal(v$statistic, 265.100931197, tolerance = 1e-8)
  expect_equal(v$p_exact, 0)
  expect_equal(v$p_mixture, 0.5 * stats::pchisq(v$statistic, 1, lower.tail = FALSE))
  # the SES slope's variance with a diagonal tau: exactRLRT(m, mA, m0, seed = 11, nsim = 10000)
  md <- hlm_model(d, "mathach") |> level1("ses", center = "group") |> estimation(tau = "diagonal")
  f0 <- run_model(md |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = FALSE))
  f1 <- run_model(md |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
  v <- test_variance(f0, f1, nsim = 10000, seed = 11)
  expect_equal(v$statistic, 1.69529154579, tolerance = 1e-7)
  expect_equal(v$p_exact, 0.0871)
  expect_equal(v$p_mixture, 0.5 * stats::pchisq(v$statistic, 1, lower.tail = FALSE))
  expect_equal(v$mixture_df, c(0, 1))
  # the deviances as the runs print them (HLM's constant), their difference the statistic
  expect_equal(v$deviance, c(deviance(f0), deviance(f1)), tolerance = 1e-9)
  expect_equal(-diff(v$deviance), v$statistic, tolerance = 1e-9)
  expect_output(print(v), "exact restricted LRT")
})

test_that("the parametric bootstrap's statistics equal lme4's refits of the same data sets", {
  d <- hsb()
  m <- hlm_model(d, "mathach") |> level1("ses", center = "group")
  f0 <- run_model(m |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = FALSE))
  f1 <- run_model(m |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
  v <- test_variance(f1, f0, bootstrap = 3, seed = 5)
  # lmer(y ~ cses * sector + meanses - sector + (cses | id)) against (1 | id), REML, run to 1e-12
  expect_equal(v$boot, c(0.0251069410224, 0.0416316972623, 1.0091219945680), tolerance = 1e-6)
  expect_equal(v$mixture_df, c(1, 2))
  expect_null(v$p_exact)       # covariances are added too
  expect_equal(v$p_boot, (1 + sum(v$statistic < v$boot[v$boot > 1e-6])) / (1 + sum(v$boot > 1e-6)))
  expect_error(test_variance(f1, run_model(m |> level2("intercept", random = TRUE) |> level2("ses", random = FALSE))), "different fixed effects")
})

test_that("profile-likelihood intervals equal lme4's confint(method = \"profile\")", {
  skip_on_cran()
  d <- hsb()
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
  pc <- profile_ci(f)
  t <- pc$table
  ref <- rbind(c(12.35533174699, 12.941068233824), c(5.08172680607, 6.552725719052), c(2.48911418170, 3.116277508894),
               c(-1.86859476431, -0.899871524643), c(1.40731368860, 1.888971707359), c(0, 0.875176005369), c(-1, 1), c(5.95857774262, 6.160997816093))
  expect_equal(unname(as.matrix(t[, c("lower", "upper")])), ref, tolerance = 2e-5)
  expect_output(print(pc), "Profile-likelihood 95% intervals")
})

test_that("influence diagnostics follow HLMdiag's definitions", {
  skip_on_cran()
  d <- hsb()
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
  inf <- unit_influence(f)
  u <- inf$units
  # Cook's distance, MDFFITS and COVRATIO from lme4's refits without schools 2655 and 1224 (to
  # 1e-12; HLMdiag's own refits stop at lme4's default tolerance)
  expect_equal(unlist(u[u$id == "2655", c("cooksd", "mdffits", "covratio")]), c(0.0690493018512, 0.0700695204707, 0.9715587368521), tolerance = 2e-3, ignore_attr = TRUE)
  expect_equal(unlist(u[u$id == "1224", c("cooksd", "mdffits", "covratio")]), c(0.000303603184914, 0.000298009636372, 1.048433564976988), tolerance = 2e-3, ignore_attr = TRUE)
  # HLMdiag::leverage(m, level = "id")$overall
  expect_equal(u$leverage[1:3], c(0.0192364348198, 0.0291420653635, 0.0191062488217), tolerance = 2e-5)
  expect_equal(u$id[which.max(u$cooksd)], "2655")
  expect_equal(sum(u$flagged), 5)
})

test_that("variance measures for binary and count outcomes equal performance's", {
  h1 <- read.csv(x("hsb1.csv")); h1$high <- as.numeric(h1$mathach > 15); h1$cnt <- pmax(round(h1$mathach / 3), 0)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  f <- run_model(hlm_model(d, "high") |> outcome_distribution("bernoulli") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE) |> estimation(method = "Laplace"))
  # performance::r2_nakagawa() and icc() on glmer(high ~ cses + sector + (cses | id)), our formulas at its estimates
  f$gamma[] <- c(-0.862024013244000, 0.934370431394164, 0.630924354854841)
  f$tau2[] <- c(0.549789204745557, 0.112583240505011, 0.112583240505011, 0.023054265371038)
  vm <- variance_measures(f)
  expect_equal(c(vm$r2_marginal, vm$r2_conditional, vm$icc_adjusted, vm$icc_unadjusted),
               c(0.092406315392739, 0.224393870986681, 0.145425819761027, 0.131987555593942), tolerance = 1e-10)
  expect_equal(vm$levels$median_ratio, exp(sqrt(2 * 0.549789204745557) * stats::qnorm(0.75)))
  # Poisson: the lognormal approximation, from the null model (lme4's: 1.41295405, 0.06159814)
  f <- run_model(hlm_model(d, "cnt") |> outcome_distribution("poisson") |> level1("ses", center = "group") |>
                   level2("intercept", "sector", random = TRUE) |> level2("ses", random = FALSE) |> estimation(method = "Laplace"))
  f$gamma[] <- c(1.308011729615699, 0.222331045549543, 0.175298038863440); f$tau2[] <- 0.0491210612326746
  vm <- variance_measures(f)
  expect_equal(c(vm$null$intercept, vm$null$tau), c(1.4129540488899504, 0.0615981360227057), tolerance = 1e-5)
  expect_equal(c(vm$r2_marginal, vm$r2_conditional, vm$icc_adjusted, vm$icc_unadjusted),
               c(0.0898419682633561, 0.2611144344254719, 0.1881788219077914, 0.1712724661621158), tolerance = 1e-5)
  expect_output(print(vm), "Median rate ratio")
})

test_that("small-sample d.f. for cross-classified and multiple-membership models equal lmerTest's and pbkrtest's", {
  r <- function(k) read.csv(x(paste0("sim_hcm2_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "nb", col_id = "sch")
  s <- hlm_model_crossed(d, "y") |> level1_crossed("x") |>
    level2_crossed("intercept", row_predictors = "deprive", col_predictors = "quality", row_random = TRUE, col_random = TRUE) |>
    level2_crossed("x", row_random = TRUE, col_random = FALSE)
  # lmer(y ~ deprive + quality + x + (1 + x | nb) + (1 | sch)); summary(ddf = "Satterthwaite") and "Kenward-Roger"
  f <- run_crossed(s, method = "REML", lrt = FALSE, df = "Satterthwaite")
  expect_equal(f$small_sample$df, c(19.86736, 57.98792, 12.99667, 54.88596), tolerance = 1e-5)
  expect_output(print(f), "Satt.df")
  k <- small_sample(f, "Kenward-Roger")
  expect_equal(k$se, c(0.18385422, 0.08320687, 0.15573543, 0.02471947), tolerance = 1e-6)
  expect_equal(k$df, c(19.84905, 57.26480, 12.99461, 55.20150), tolerance = 1e-5)
  f <- run_crossed(s, method = "ML", lrt = FALSE)
  expect_equal(small_sample(f)$df, c(23.69006, 59.39134, 14.94994, 55.63686), tolerance = 1e-5)
  expect_error(run_crossed(s, method = "ML", df = "Kenward-Roger"), "REML")
  # multiple membership, the first member only (so lme4 fits the same model with crossed nurses and clinics)
  m <- function(k) read.csv(x(paste0("mm_", k, ".csv")))
  dm <- hlm_data_mm(m("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = m("nurses"), member_id = "nurse",
                    level2 = m("clinics"), id2 = "clinic", weighting = "first")
  sm <- level2_mm(level1_mm(hlm_model_mm(dm, "satisfy"), "severity", "grand"), members = "exper", clusters = "urban", members_random = TRUE, clusters_random = TRUE)
  fm <- run_mm(sm, lrt = FALSE, df = "Satterthwaite")
  expect_equal(fm$small_sample$df, c(45.83733, 87.92295, 20.48423, 1487.38337), tolerance = 1e-5)
  expect_true(any(grepl("Satterthwaite", utils::capture.output(print(fm)))))
})

test_that("the cluster bootstrap refits lme4's models of the same resampled data, drawing lmeresampler's units", {
  d <- hsb()
  f <- run_model(hlm_model(d, "mathach") |> level1("ses", center = "group") |> level2("intercept", "meanses", random = TRUE) |> level2("ses", "sector", random = TRUE))
  bt <- cluster_bootstrap(f, B = 3, seed = 3, keep = 3)
  set.seed(3); expect_identical(bt$draws[[1]], sample.int(160, 160, replace = TRUE))
  # lmer(mathach ~ cses * sector + meanses - sector + (cses | bid)) on the first data set, each drawn school a new unit
  expect_equal(unname(bt$replicates[1, ]), c(12.5725948668503, 5.6447175136131, 2.6386608585637, -1.3819928930041, 36.0505201185113,
                                              3.3792882869747, 0.2034155278438, 0.0122445537208), tolerance = 2e-6)
  t <- bt$table
  expect_equal(t$boot_se, apply(bt$replicates, 2, stats::sd), ignore_attr = TRUE)
  expect_equal(t$perc_lower, apply(bt$replicates, 2, stats::quantile, 0.025, names = FALSE), ignore_attr = TRUE)
  expect_equal(t$basic_upper, 2 * t$estimate - t$perc_lower)
  p <- cluster_bootstrap(f, B = 2, type = "parametric", seed = 1)
  expect_equal(p$type, "parametric")
  expect_output(print(bt), "Cluster bootstrap")
})
