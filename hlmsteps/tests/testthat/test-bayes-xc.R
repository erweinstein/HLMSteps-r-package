# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

test_that("Bayesian HCM3 and HLMHCM models (Nov 22)", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  r <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "studid", col_id = "tid", clusters = r("clusters"), cluster_id = "schid")
  s <- hlm_model_crossed(d, "y") |> level1_crossed("year") |>
    level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE)
  ml <- run_crossed(s)
  f <- run_crossed(bayesian(s, chains = 2, iter = 500, warmup = 250, seed = 2))
  expect_s3_class(f, "hlm_bayes_fit"); expect_equal(f$xc, "hcm3")
  expect_true(all(abs(f$gamma - ml$gamma) < 3 * f$fixed$sd))
  expect_true(all(c("sigma2", "tau_row[INTRCPT/THETA,INTRCPT/THETA]", "tau_col[INTRCPT/THETA,INTRCPT/THETA]", "tau_clus[INTRCPT/THETA,INTRCPT/THETA]") %in% f$summary$parameter))
  expect_equal(dim(f$tau_row), c(2L, 2L)); expect_equal(dim(f$tau_clus), c(1L, 1L))
  expect_equal(nrow(residuals(f, "clus")), ml$clusters); expect_error(residuals(f, 2), "clus")
  expect_equal(waic(f)$n, ml$n); expect_error(waic(f, "marginal"), "cross-classified")
  expect_equal(dim(posterior_predict(f, 10)), c(10L, ml$n)); expect_equal(dim(posterior_predict(f, 10, "new_units")), c(10L, ml$n))
  expect_output(print(f), "tau_clus")
  expect_true(all(f$accept > 0.05))
  # the cumulative Z-structure is passed through
  fc <- run_crossed(bayesian(s, chains = 1, iter = 200, warmup = 100, seed = 2), cumulative = TRUE); expect_true(fc$cumulative)
  expect_error(run_crossed(bayesian(s, iter = 10, warmup = 10), diagonal = "row"), "diagonal")
  expect_error(bayesian(s, engine = "jags"), "rust")
  # HLMHCM, normal and Bernoulli
  rh <- function(k) read.csv(x(paste0("sim_hlmhcm_", k, ".csv")))
  h1 <- rh("l1"); h1$mb <- as.numeric(h1$math > stats::median(h1$math))
  dh <- hlm_data_crossed(h1, rh("rows"), rh("cols"), row_id = "schid", col_id = "nid", level2 = rh("l2"), id2 = "studid")
  bh <- hlm_model_crossed(dh, "math") |> level1_crossed("age8") |> level2_within("intercept", random = TRUE) |>
    level2_crossed("intercept", row_random = TRUE, col_random = TRUE)
  mh <- run_crossed(bh); fh <- run_crossed(bayesian(bh, chains = 2, iter = 500, warmup = 250, seed = 2))
  expect_equal(fh$xc, "hlmhcm"); expect_true(all(abs(fh$gamma - mh$gamma) < 3 * fh$fixed$sd))
  expect_equal(dim(fh$tau), c(1L, 1L)); expect_equal(nrow(residuals(fh, "level2")), mh$n2)
  expect_lt(abs(fh$tau[1, 1] - mh$tau[1, 1]), 4 * fh$summary$sd[startsWith(fh$summary$parameter, "tau2[")][1])
  bb <- hlm_model_crossed(dh, "mb") |> outcome_distribution("bernoulli") |> level1_crossed("age8") |>
    level2_within("intercept", random = TRUE) |> level2_crossed("intercept", row_random = TRUE, col_random = TRUE)
  fb <- run_crossed(bayesian(bb, chains = 2, iter = 400, warmup = 200, seed = 2))
  expect_false("sigma2" %in% fb$summary$parameter); expect_equal(fb$family, "bernoulli")
  # far above PQL (1.85): with about 3.4 binary outcomes per student, PQL attenuates the large level-2 variance
  expect_gt(fb$gamma[2], 2.5)
})

test_that("Bayesian HCM3 and HLMHCM in Rust agree with the R sampler (Nov 22)", {
  skip_if_not(hlmsteps:::.rust_available())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  rh <- function(k) read.csv(x(paste0("sim_hlmhcm_", k, ".csv")))
  dh <- hlm_data_crossed(rh("l1"), rh("rows"), rh("cols"), row_id = "schid", col_id = "nid", level2 = rh("l2"), id2 = "studid")
  s <- hlm_model_crossed(dh, "math") |> level1_crossed("age8") |> level2_within("age8", random = TRUE) |> level2_crossed("age8", row_random = TRUE, col_random = TRUE)
  a <- run_crossed(bayesian(s, chains = 2, iter = 1500, warmup = 500, seed = 3, engine = "gibbs"))
  b <- run_crossed(bayesian(s, chains = 2, iter = 1500, warmup = 500, seed = 3, engine = "rust"))
  expect_equal(b$engine, "rust"); expect_identical(b$summary$parameter, a$summary$parameter)
  se <- sqrt(a$summary$sd^2 / pmax(a$summary$ess, 10) + b$summary$sd^2 / pmax(b$summary$ess, 10))
  expect_true(all(abs(a$summary$mean - b$summary$mean) < 5 * se))
  expect_true(all(b$summary$sd / a$summary$sd > 0.75 & b$summary$sd / a$summary$sd < 1.33))
  expect_equal(nrow(residuals(b, "row")), 30L)
})
