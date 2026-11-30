# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

x <- function(f) system.file("extdata", f, package = "hlmsteps")

test_that("the native Gibbs sampler's posterior means are close to ML (two and three levels)", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = FALSE)
  fm <- run_model(estimation(s, "ML")); fb <- run_model(bayesian(s, chains = 2, iter = 600, warmup = 200, seed = 3, engine = "gibbs"))
  expect_s3_class(fb, "hlm_bayes_fit"); expect_equal(fb$engine, "gibbs")
  expect_lt(max(abs(coef(fb) - coef(fm)) / sqrt(diag(vcov(fm)))), 0.25)      # within a quarter of a standard error
  expect_lt(abs(fb$sigma2 / fm$sigma2 - 1), 0.02); expect_lt(abs(fb$tau2[1, 1] / fm$tau2[1, 1] - 1), 0.15)
  expect_true(all(fb$summary$rhat < 1.1)); expect_output(print(fb), "posterior summaries")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  f3 <- run_model(estimation(s3, "ML")); b3 <- run_model(bayesian(s3, chains = 2, iter = 400, warmup = 200))
  expect_lt(max(abs(coef(b3) - coef(f3)) / sqrt(diag(vcov(f3)))), 0.3)
  expect_lt(abs(b3$tau3[1, 1] / f3$tau3[1, 1] - 1), 0.3)
})

test_that("JAGS fits a Bernoulli model (skipped without rjags)", {
  skip_if_not_installed("rjags"); skip_on_cran()
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15); d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  fb <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 200, engine = "jags", priors = bayes_priors(tau = "huangwand")))
  expect_equal(fb$engine, "jags"); expect_true(any(grepl("dt(0", fb$jags_code, fixed = TRUE))); expect_true(any(grepl("dbern", fb$jags_code)))
  expect_lt(max(abs(coef(fb) - c(-0.785285, 0.7430282, 0.6362018))), 0.12)   # AGQ estimates
})

test_that("Bayesian estimation refuses what it can't do yet", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses") |> level2("intercept", random = TRUE)
  expect_error(bayesian(firc(level2(s, "ses", random = TRUE))), "FIRC")
  h1 <- read.csv(x("hsb1.csv")); h1$cnt <- round(h1$mathach / 5); h1$cnt[h1$cnt < 0] <- 0
  sp <- hlm_model(hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id"), "cnt") |> outcome_distribution("poisson") |> level1("ses") |> level2("intercept", random = TRUE)
  expect_error(bayesian(sp, engine = "gibbs"), "jags")
})

test_that("automated multiple imputation runs and combines by Rubin's rules", {
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv"))
  set.seed(11); h1$ses[runif(nrow(h1)) < 0.15] <- NA; h2$meanses[runif(nrow(h2)) < 0.15] <- NA
  dm <- hlm_data(h1, h2, id2 = "id", missing = "keep")
  s <- hlm_model(dm, "mathach") |> level1("ses") |> level2("intercept", c("sector", "meanses"), random = TRUE)
  imp <- impute_data(dm, vars1 = c("mathach", "ses"), vars2 = c("sector", "meanses"), m = 2, burnin = 50, between = 20)
  expect_length(imp, 2); expect_false(anyNA(imp[[1]]$l1$ses)); expect_false(anyNA(imp[[2]]$l2$meanses))
  expect_true(all(imp[[1]]$l1$ses[!is.na(h1$ses)] == h1$ses[!is.na(h1$ses)]))   # observed values untouched
  f <- hlm_impute(s, m = 3, burnin = 100, between = 50)
  expect_length(f$fits, 3); expect_length(f$fmi, 4); expect_true(all(f$fmi >= 0 & f$fmi < 1))
  full <- run_model(hlm_model(hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id"), "mathach") |> level1("ses") |> level2("intercept", c("sector", "meanses"), random = TRUE))
  expect_lt(max(abs(coef(f) - coef(full)) / sqrt(diag(vcov(f)))), 1.5)
})

test_that("Polya-Gamma draws have the right moments", {
  set.seed(5)
  for (cc in c(0.3, 3)) for (b in c(1, 2)) {
    z <- rpolyagamma(b, rep(cc, 4e4))
    expect_lt(abs(mean(z) / (b * tanh(cc / 2) / (2 * cc)) - 1), 0.025)
    expect_lt(abs(var(z) / (b / (4 * cc^3) * (sinh(cc) - cc) / cosh(cc / 2)^2) - 1), 0.05)
  }
})

test_that("the native Polya-Gamma sampler fits a Bernoulli model, with model checks", {
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15); d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  fb <- run_model(bayesian(s, chains = 2, iter = 400, warmup = 200, keep_u = 300, engine = "gibbs"))
  expect_equal(fb$engine, "gibbs"); expect_output(print(fb), "Polya-Gamma")
  expect_lt(max(abs(coef(fb) - c(-0.785285, 0.7430282, 0.6362018))), 0.06)   # AGQ estimates
  expect_true(all(fb$summary$rhat < 1.1))
  r <- residuals(fb); expect_equal(nrow(r), 160); expect_true(all(r$LOINTRCPT < r$EBINTRCPT & r$EBINTRCPT < r$HIINTRCPT))
  w <- waic(fb); l <- psis_loo(fb); expect_lt(abs(w$elpd_waic - l$elpd_loo), 2); expect_true(mean(l$pareto_k < 0.7) > 0.99)
  pc <- posterior_check(fb, ndraws = 50); expect_true(all(pc$table$ppp > 0.01 & pc$table$ppp < 0.99 | pc$table$statistic == "prop_units_constant"))
})

test_that("the Huang-Wand prior and marginal PSIS-LOO compare random-effects structures", {
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s1 <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  s2 <- level2(s1, "ses", random = TRUE)
  f1 <- run_model(bayesian(s1, chains = 2, iter = 400, warmup = 200, keep_u = 200))
  f2 <- run_model(bayesian(s2, chains = 2, iter = 400, warmup = 200, keep_u = 200, priors = bayes_priors(tau = "huangwand")))
  expect_output(print(f2), "Huang-Wand")
  fm <- run_model(estimation(s2, "ML")); expect_lt(max(abs(coef(f2) - coef(fm)) / sqrt(diag(vcov(fm)))), 0.3)
  l1 <- psis_loo(f1, "marginal"); l2 <- psis_loo(f2, "marginal")
  expect_equal(l1$n, 160); cmp <- compare_bayes(intercept = l1, slope = l2); expect_equal(cmp$model[1], "slope")
})

test_that("model-based imputation respects a random slope and a cross-level interaction (unlike the joint model)", {
  set.seed(42); J <- 100; n <- 15; g <- rep(1:J, each = n); w <- rnorm(J)
  x0 <- rnorm(J * n, 0.5 * w[g]); y <- 1 + 0.5 * x0 + 0.4 * w[g] + 0.3 * x0 * w[g] + rnorm(J)[g] + rnorm(J, 0, 0.6)[g] * x0 + rnorm(J * n)
  l1 <- data.frame(id = g, y = y, x = x0); l2 <- data.frame(id = 1:J, w = w)
  mk <- function(d) hlm_model(d, "y") |> level1("x") |> level2("intercept", "w", random = TRUE) |> level2("x", "w", random = TRUE) |> estimation("ML")
  ff <- run_model(mk(hlm_data(l1, l2, id2 = "id")))
  l1$x[runif(nrow(l1)) < plogis(-1.2 + 0.6 * y)] <- NA; l2$w[sample(J, 10)] <- NA
  dm <- hlm_data(l1, l2, id2 = "id", missing = "keep")
  fs <- hlm_impute(mk(dm), m = 3, method = "smc", burnin = 150, between = 40)
  fj <- hlm_impute(mk(dm), m = 3, method = "jm", burnin = 150, between = 40)
  expect_equal(fs$imputation_method, "smc"); expect_false(anyNA(fs$imputed[[1]]$l1$x)); expect_false(anyNA(fs$imputed[[1]]$l2$w))
  expect_lt(abs(coef(fs)[4] - coef(ff)[4]), 0.08)            # cross-level interaction recovered
  expect_lt(abs(fs$tau2[2, 2] / ff$tau2[2, 2] - 1), 0.35)     # slope variance recovered
  expect_lt(fj$tau2[2, 2], fs$tau2[2, 2])                     # the joint model attenuates it
})

test_that("flat priors on the variances (Seltzer, 1993) shift tau upward, as they should", {
  set.seed(5); J <- 15; n <- 6; g <- rep(seq_len(J), each = n); x <- rnorm(J * n)
  y <- 1 + 0.5 * x + rnorm(J, sd = 0.7)[g] + rnorm(J * n)
  l1 <- data.frame(id = g, y = y, x = x); l2 <- data.frame(id = seq_len(J))
  s <- hlm_model(hlm_data(l1, l2, id2 = "id"), "y") |> level1("x") |> level2("intercept", random = TRUE)
  med <- function(pr) { f <- run_model(bayesian(s, chains = 2, iter = 3000, warmup = 500, seed = 2, priors = pr)); z <- do.call(rbind, f$draws); median(z[, ncol(z)]) }
  a <- med(bayes_priors(sigma = "uniform_var", tau = "uniform_var")); b <- med(bayes_priors())
  expect_gt(a, b)
  expect_error(bayes_priors(sigma = "flat"), "uniform_var")
  expect_error(run_model(bayesian(hlm_model(hlm_data(l1, l2, id2 = "id"), "y") |> level1("x") |> level2("intercept", random = TRUE) |>
                          level2("x", random = TRUE), priors = bayes_priors(tau = "uniform_var"))), "single random effect")
})

test_that("bayesian(missing = \"model\"): missing values drawn inside the sampler (Nov 22)", {
  set.seed(42); J <- 100; n <- 15; g <- rep(1:J, each = n); w <- rnorm(J)
  x0 <- rnorm(J * n, 0.5 * w[g]); y <- 1 + 0.5 * x0 + 0.4 * w[g] + 0.3 * x0 * w[g] + rnorm(J)[g] + rnorm(J, 0, 0.6)[g] * x0 + rnorm(J * n)
  l1 <- data.frame(id = g, y = y, x = x0); l2 <- data.frame(id = 1:J, w = w)
  mk <- function(d) hlm_model(d, "y") |> level1("x") |> level2("intercept", "w", random = TRUE) |> level2("x", "w", random = TRUE)
  ff <- run_model(mk(hlm_data(l1, l2, id2 = "id")) |> estimation("ML"))
  l1$x[runif(nrow(l1)) < plogis(-1.2 + 0.6 * y)] <- NA; l2$w[sample(J, 10)] <- NA
  dm <- hlm_data(l1, l2, id2 = "id", missing = "keep")
  b <- run_model(bayesian(mk(dm), chains = 2, iter = 400, warmup = 200, seed = 3, missing = "model"))
  expect_equal(b$missing$values[["x"]], sum(is.na(l1$x))); expect_equal(b$missing$values[["w"]], 10)
  expect_lt(abs(coef(b)[4] - coef(ff)[4]), 0.08)
  expect_lt(abs(b$tau2[2, 2] / ff$tau2[2, 2] - 1), 0.4)
  expect_output(print(b), "Missing data")
  expect_error(waic(b), "missing data"); expect_error(residuals(b), "missing data")
  expect_error(bayesian(mk(hlm_data(l1, l2, id2 = "id")), missing = "model"), "missing = \"keep\"")
})
