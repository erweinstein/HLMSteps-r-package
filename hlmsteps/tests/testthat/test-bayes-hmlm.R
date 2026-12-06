# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

test_that("Bayesian HMLM: unrestricted and heterogeneous level-1 structures (Nov 20)", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  r <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
  l1 <- r(1); l2 <- r(2); keep <- l2$id[l2$id %in% head(unique(l2$id), 200)]
  d <- hlm_data(l1[l1$id %in% keep, ], l2[l2$id %in% keep, ], id2 = "id"); ind <- paste0("ind", 1:5)
  base <- hlm_model(d, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE)
  su <- level1_covariance(base, "unrestricted", ind, compare = FALSE)
  ml <- run_model(su)
  bu <- run_model(bayesian(su, chains = 2, iter = 600, warmup = 300, seed = 4))
  expect_true(all(abs(bu$gamma - ml$gamma) < 0.5 * bu$fixed$sd))
  expect_equal(dim(bu$delta), c(5L, 5L))
  expect_true(all(abs(bu$delta - ml$hmlm$u$Delta) < 4 * matrix(bu$summary$sd[startsWith(bu$summary$parameter, "delta[")][c(1:5, 2, 6:9, 3, 7, 10:12, 4, 8, 11, 13, 14, 5, 9, 12, 14, 15)], 5)))
  expect_equal(nrow(bu$tau2), 0L)
  expect_output(print(bu), "unrestricted")
  # unit-level WAIC/LOO, closed form: at the posterior mean the person-level log-likelihoods sum to ML's at those values
  w <- waic(bu); expect_equal(w$type, "marginal"); expect_equal(w$n, 200L)
  lu <- psis_loo(bu); expect_lt(abs(lu$elpd_loo - w$elpd_waic), 2)
  # (posterior predictive draws for HMLM fits since Dec 5, 2026: each person's errors from Delta)
  expect_equal(dim(posterior_predict(bu, 20, seed = 1)), c(20L, length(bu$design$y)))
  # (new persons' random effects since Dec 5, night; the unrestricted model has none, so the
  # draws are the same as the conditional ones)
  expect_equal(posterior_predict(bu, 20, "new_units", seed = 1), posterior_predict(bu, 20, seed = 1))
  sh <- level1_covariance(base, "heterogeneous", ind, compare = FALSE)
  bh <- run_model(bayesian(sh, chains = 2, iter = 600, warmup = 300, seed = 4))
  expect_length(bh$sigma2_t, 5); expect_equal(dim(bh$tau2), c(2L, 2L))
  yn <- posterior_predict(bh, 20, "new_units", seed = 1); expect_equal(dim(yn), c(20L, length(bh$design$y)))
  expect_false(isTRUE(all.equal(yn, posterior_predict(bh, 20, seed = 1))))
  mh <- run_model(sh)
  expect_true(all(abs(bh$gamma - mh$gamma) < 0.5 * bh$fixed$sd))
  # the unrestricted model fits these data better than the heterogeneous one (ML deviances 7546.8 vs 7615.3 on all 600)
  expect_gt(psis_loo(bu)$elpd_loo, psis_loo(bh)$elpd_loo)
  # log-linear and AR(1) level-1 structures (Metropolis steps on the level-1 parameters, u integrated out)
  sl <- level1_covariance(base, "loglinear", ind, variance_predictors = "time", compare = FALSE)
  bl <- run_model(bayesian(sl, chains = 2, iter = 600, warmup = 300, seed = 4)); ml_l <- run_model(sl)
  al <- bl$summary[startsWith(bl$summary$parameter, "alpha["), ]
  expect_equal(nrow(al), 2L); expect_true(all(abs(al$mean - ml_l$hmlm$u$sig) < 3 * al$sd))
  ba <- run_model(bayesian(level1_covariance(base, "ar1", ind, compare = FALSE), chains = 2, iter = 600, warmup = 300, seed = 4))
  expect_true(all(c("sigma2", "rho") %in% ba$summary$parameter)); expect_true(abs(ba$l1[["rho"]]) < 1)
  expect_output(print(ba), "autoregressive")
  expect_error(bayesian(su, engine = "jags"), "rust")
})

test_that("Bayesian HMLM in Rust agrees with the R sampler (Nov 22)", {
  skip_if_not(hlmsteps:::.rust_available())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  r <- function(k) read.csv(x(paste0("sim_hmlm_l", k, ".csv")))
  l1 <- r(1); l2 <- r(2); keep <- l2$id[l2$id %in% head(unique(l2$id), 200)]
  d <- hlm_data(l1[l1$id %in% keep, ], l2[l2$id %in% keep, ], id2 = "id"); ind <- paste0("ind", 1:5)
  base <- hlm_model(d, "y") |> level1(c("time", "time2")) |> level2("intercept", "female", random = TRUE) |> level2("time", "female", random = TRUE)
  for (st in c("unrestricted", "heterogeneous", "ar1")) {
    s <- level1_covariance(base, st, ind, compare = FALSE)
    a <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 500, seed = 3, engine = "gibbs"))
    b <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 500, seed = 3, engine = "rust"))
    expect_equal(b$engine, "rust"); expect_identical(b$summary$parameter, a$summary$parameter)
    se <- sqrt(a$summary$sd^2 / pmax(a$summary$ess, 10) + b$summary$sd^2 / pmax(b$summary$ess, 10))
    expect_true(all(abs(a$summary$mean - b$summary$mean) < 5 * se), label = st)
    expect_true(all(b$summary$sd / a$summary$sd > 0.75 & b$summary$sd / a$summary$sd < 1.33), label = st)
  }
})
