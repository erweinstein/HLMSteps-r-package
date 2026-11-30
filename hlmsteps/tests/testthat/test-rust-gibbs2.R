x <- function(f) system.file("extdata", f, package = "hlmsteps")
ns <- asNamespace("hlmsteps")
skip_no_rust <- function() skip_if_not(ns$.rust_available(), "the package was built without its Rust core")

test_that("PQL stops cleanly when its estimates diverge, and bayesian() still runs (Nov 19)", {
  # small binary data set with a large intercept variance (from the simulation-based calibration runs);
  # nlminb used to loop without end here once a trial point became NaN
  fx <- readRDS(test_path("fixtures", "pql_diverge.rds"))
  s <- hlm_model(hlm_data(fx$l1, fx$l2, id2 = "id"), "y") |> outcome_distribution("bernoulli") |> level1("x") |>
    level2("intercept", "w", random = TRUE) |> level2("x", random = TRUE)
  t0 <- Sys.time()
  expect_error(suppressWarnings(run_model(s)), "PQL estimation failed")
  expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 60)
  skip_no_rust()
  f <- suppressWarnings(run_model(bayesian(s, chains = 2, iter = 600, warmup = 300, engine = "rust", seed = 2,
    priors = bayes_priors(gamma_sd = 1, tau = "huangwand", hw_scale = 1))))
  expect_true(all(is.finite(do.call(rbind, f$draws))))
})

test_that("Cholesky interweaving: same draws as SD-only interweaving with one random effect, and it mixes the covariance (Nov 19)", {
  skip_no_rust(); skip_on_cran()
  h1 <- read.csv(x("hsb1.csv")); d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s1 <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  run <- function(s, mode, ...) { op <- options(hlmsteps.interweave = mode); on.exit(options(op))
    run_model(bayesian(s, chains = 2, iter = 400, warmup = 200, engine = "rust", seed = 4, keep_u = 0, ...)) }
  a <- run(s1, "sd"); b <- run(s1, "chol")
  expect_equal(a$draws, b$draws, tolerance = 1e-8)   # with q = 1 the two steps are the same update (up to rounding)
  h1$cnt <- pmax(round(h1$mathach / 5), 0); d2 <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s2 <- hlm_model(d2, "cnt") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |>
    level2("ses", random = TRUE)
  fs <- run(s2, "sd"); fc <- run(s2, "chol")
  # the SES slope variance is near zero; the covariance mixes far better with the Cholesky step
  cv <- "tau2[SES,INTRCPT]"
  expect_gt(fc$summary$ess[fc$summary$parameter == cv], 3 * fs$summary$ess[fs$summary$parameter == cv])
  expect_lt(max(abs(coef(fc) - coef(fs)) / fc$fixed$sd), 0.5)
  expect_true(all(fc$summary$rhat < 1.05))
})

test_that("summaries report rank-normalized R-hat and bulk and tail ESS", {
  skip_no_rust()
  h1 <- read.csv(x("hsb1.csv")); d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  f <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 100, engine = "rust", seed = 1, keep_u = 0))
  expect_true(all(c("rhat", "ess", "ess_tail") %in% names(f$summary)))
  expect_output(print(f), "Tail ESS")
})

test_that("the Poisson sampler survives large counts: damped warm start, overflowing proposals rejected (Nov 19)", {
  skip_no_rust()
  # one unit has 2,172 events against a mean of 23; the undamped warm start used to stop with
  # "the posterior precision is not positive definite"
  fx <- readRDS(test_path("fixtures", "pois_overflow.rds"))
  s <- hlm_model(hlm_data(fx$l1, fx$l2, id2 = "id"), "y") |> outcome_distribution("poisson", exposure = "ex") |> level1("x") |>
    level2("intercept", "w", random = TRUE) |> level2("x", random = FALSE)
  f <- suppressWarnings(run_model(bayesian(s, chains = 2, iter = 500, warmup = 300, engine = "rust", seed = 1)))
  expect_true(all(is.finite(do.call(rbind, f$draws))))
  expect_lt(abs(coef(f)[2] - (-1.6)), 0.5)
})

test_that("mean-preserving intercept moves: on by default only for rare events, same posterior (Nov 19)", {
  st <- list(interweave = TRUE)
  expect_equal(ns$.asis_mode(st, "bernoulli", c(rep(0, 95), rep(1, 5)), rep(1, 100)), 12L)
  expect_equal(ns$.asis_mode(st, "bernoulli", rep(0:1, 50), rep(1, 100)), 2L)
  expect_equal(ns$.asis_mode(st, "poisson", rep(0.5, 10)), 12L)
  expect_equal(ns$.asis_mode(st, "poisson", rep(3, 10)), 2L)
  expect_equal(ns$.asis_mode(list(interweave = FALSE), "poisson", rep(0.5, 10)), 0L)
  op <- options(hlmsteps.mean_move = FALSE)
  expect_equal(ns$.asis_mode(st, "poisson", rep(0.5, 10)), 2L)
  options(op)
  skip_no_rust(); skip_on_cran()
  set.seed(3); J <- 40; id <- rep(1:J, each = 10); xx <- rnorm(400); w <- rnorm(J)
  y <- rpois(400, exp(-2.5 + 0.3 * w[id] + 0.5 * xx + rnorm(J, 0, 1)[id]))
  s <- hlm_model(hlm_data(data.frame(id = id, x = xx, y = y), data.frame(id = 1:J, w = w), id2 = "id"), "y") |>
    outcome_distribution("poisson") |> level1("x") |> level2("intercept", "w", random = TRUE)
  fit <- function(mm) { op <- options(hlmsteps.mean_move = mm); on.exit(options(op))
    run_model(bayesian(s, chains = 2, iter = 3000, warmup = 500, engine = "rust", seed = 8, keep_u = 0)) }
  a <- fit(FALSE); b <- fit(TRUE)
  se <- sqrt(a$summary$sd^2 / a$summary$ess + b$summary$sd^2 / b$summary$ess)
  expect_lt(max(abs(a$summary$mean - b$summary$mean) / se), 4)
})

test_that("marginal (unit-level) log-likelihood for three-level and non-normal models (Nov 20)", {
  skip_no_rust()
  set.seed(1); J <- 15; n <- sample(3:8, J, TRUE); id <- rep(1:J, n); N <- sum(n); xx <- rnorm(N); w <- rnorm(J); K <- 5; kk <- rep(1:K, length.out = J)
  eta <- 0.2 + 0.3 * w[id] + 0.5 * xx + rnorm(J, 0, .8)[id] + rnorm(K, 0, .5)[kk[id]]
  l1 <- data.frame(id = id, x = xx, sid = kk[id], y = eta + rnorm(N), b = rbinom(N, 1, plogis(eta)))
  l2 <- data.frame(id = 1:J, w = w, sid = kk)
  fitb <- function(s) run_model(bayesian(s, chains = 2, iter = 300, warmup = 150, engine = "rust", seed = 1, keep_u = 0))
  # linear two-level: the quadrature path equals the closed form
  f <- fitb(hlm_model(hlm_data(l1, l2, id2 = "id"), "y") |> level1("x") |> level2("intercept", "w", random = TRUE) |> level2("x", random = TRUE))
  expect_equal(unname(ns$.bayes_marginal_rs(f, 20)), unname(ns$.bayes_loglik(f, "marginal", 20)), tolerance = 1e-10)
  # logistic two-level: against integrate() for every unit at one draw
  d2 <- hlm_data(l1, l2, id2 = "id")
  f <- fitb(hlm_model(d2, "b") |> outcome_distribution("bernoulli") |> level1("x") |> level2("intercept", "w", random = TRUE))
  D <- do.call(rbind, f$draws); a <- ns$.bayes_marginal_rs(f, nrow(D))[100, ]; g <- D[100, 1:3]; t2 <- D[100, grep("^tau2", colnames(D))]
  dd <- f$design; ys <- split(dd$y, dd$g2); xs <- split(dd$X[, 3], dd$g2); ws <- split(dd$X[, 2], dd$g2)
  ex <- mapply(function(yy, x1, w1) log(integrate(function(v) sapply(v, function(vv) prod(dbinom(yy, 1, plogis(g[1] + g[2] * w1[1] + g[3] * x1 + vv)))) *
    dnorm(v, 0, sqrt(t2)), -Inf, Inf, rel.tol = 1e-10)$value), ys, xs, ws)
  expect_lt(max(abs(a - ex)), 1e-4)
  # linear three-level: against each school's multivariate normal density
  d3 <- hlm_data(l1, l2, data.frame(sid = 1:K), id2 = "id", id3 = "sid")
  f <- fitb(hlm_model(d3, "y") |> level1("x") |> level2("intercept", "w", random = TRUE) |> level3("intercept", "intercept", random = TRUE))
  D <- do.call(rbind, f$draws); a <- ns$.bayes_marginal_rs(f, nrow(D))[50, ]; g <- D[50, 1:3]; s2 <- D[50, "sigma2"]
  t2 <- D[50, grep("tau2", colnames(D))]; t3 <- D[50, grep("tau3", colnames(D))]; dd <- f$design
  ex <- vapply(sort(unique(dd$g3)), function(k) { i <- which(dd$g3 == k); r <- dd$y[i] - drop(dd$X[i, ] %*% g)
    V <- diag(s2, length(i)) + t3 + t2 * outer(dd$g2[i], dd$g2[i], "==")
    -0.5 * (length(i) * log(2 * pi) + as.numeric(determinant(V)$modulus) + sum(r * solve(V, r))) }, 1)
  expect_equal(a, ex, tolerance = 1e-8)
  expect_s3_class(psis_loo(f, "marginal"), "hlm_ic")
})

test_that("prior_sensitivity() refits under each prior and reports the shifts (Nov 20)", {
  skip_no_rust()
  h1 <- read.csv(x("hsb1.csv")); h2 <- read.csv(x("hsb2.csv")); keep <- h2$id[1:12]
  s <- hlm_model(hlm_data(h1[h1$id %in% keep, ], h2[h2$id %in% keep, ], id2 = "id"), "mathach") |> level1("ses", "group") |>
    level2("intercept", "sector", random = TRUE)
  ps <- prior_sensitivity(s, chains = 2, iter = 400, warmup = 200, engine = "rust", seed = 2)
  expect_s3_class(ps, "hlm_prior_sensitivity")
  expect_setequal(unique(ps$table$prior), c("default", "uniform_variance", "inverse_wishart", "huang_wand"))
  expect_equal(nrow(ps$table), 4 * 5)
  expect_true(all(is.finite(ps$shift)))
  expect_output(print(ps), "shift")
})

test_that("t-distributed random effects down-weight an outlying unit (Nov 20)", {
  skip_no_rust()
  set.seed(4); J <- 30; id <- rep(1:J, each = 10); xx <- rnorm(300); w <- rnorm(J); u <- rnorm(J); u[7] <- 8
  y <- 1 + 0.5 * w[id] + 0.4 * xx + u[id] + rnorm(300)
  s <- hlm_model(hlm_data(data.frame(id = id, x = xx, y = y), data.frame(id = 1:J, w = w), id2 = "id"), "y") |> level1("x") |>
    level2("intercept", "w", random = TRUE)
  fn <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 300, engine = "rust", seed = 3))
  ft <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 300, engine = "rust", seed = 3, random_effects = "t", t_df = 4))
  expect_equal(which.min(ft$lambda$level2), 7L)
  expect_lt(ft$lambda$level2[7], 0.3)
  expect_lt(ft$tau2[1, 1], 0.5 * fn$tau2[1, 1])
  expect_output(print(ft), "t-distributed with 4 degrees of freedom")
  expect_error(bayesian(s, engine = "gibbs", random_effects = "t"), "rust")
  expect_error(waic(ft, "marginal"), "t-distributed")
})

test_that("the grid-search interval for a variance estimated at 0 doesn't loop (Nov 20)", {
  fx <- readRDS(test_path("fixtures", "tau_zero.rds"))   # 6 units; REML puts the intercept variance at 0
  f <- run_model(hlm_model(hlm_data(fx$l1, fx$l2, id2 = "id"), "y") |> level1("x") |> level2("intercept", "w", random = TRUE))
  expect_equal(unname(f$tau2[1, 1]), 0)
  t0 <- Sys.time(); g <- tau_gridsearch(f)
  expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 30)
  expect_equal(g$lower, 0); expect_gt(g$upper, 0)
})

test_that("t-distributed random effects in Poisson models (Nov 20)", {
  skip_no_rust()
  set.seed(9); J <- 40; n <- sample(10:20, J, TRUE); id <- rep(1:J, n); N <- sum(n); xx <- rnorm(N); w <- rnorm(J); ex <- runif(N, .5, 2)
  u <- rnorm(J, 0, .5); u[5] <- 3
  y <- rpois(N, ex * exp(0.4 * w[id] + 0.3 * xx + u[id]))
  s <- hlm_model(hlm_data(data.frame(id = id, x = xx, y = y, ex = ex), data.frame(id = 1:J, w = w), id2 = "id"), "y") |>
    outcome_distribution("poisson", exposure = "ex") |> level1("x") |> level2("intercept", "w", random = TRUE)
  fn <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 400, engine = "rust", seed = 3))
  ft <- run_model(bayesian(s, chains = 2, iter = 1000, warmup = 400, engine = "rust", seed = 3, random_effects = "t"))
  expect_equal(which.min(ft$lambda$level2), 5L)
  expect_lt(ft$tau2[1, 1], 0.7 * fn$tau2[1, 1])
  expect_true(all(ft$summary$rhat < 1.05))
})

test_that("Bayesian two-way cross-classified (HCM2) models (Nov 20)", {
  skip_no_rust()
  rr <- function(k) read.csv(system.file("extdata", paste0("sim_hcm2_", k, ".csv"), package = "hlmsteps"))
  d <- hlm_data_crossed(rr("l1"), rr("rows"), rr("cols"), row_id = "nb", col_id = "sch")
  s <- hlm_model_crossed(d, "y") |> level1_crossed("x") |>
    level2_crossed("intercept", row_predictors = "deprive", col_predictors = "quality", row_random = TRUE, col_random = TRUE) |>
    level2_crossed("x", row_random = FALSE, col_random = TRUE)
  ml <- run_crossed(s, "ML")
  b <- run_crossed(bayesian(s, chains = 2, iter = 1000, warmup = 500, engine = "rust", seed = 2))
  expect_s3_class(b, "hlm_bayes_fit"); expect_true(b$crossed)
  expect_true(all(abs(b$gamma - ml$gamma) < 0.5 * b$fixed$sd))
  expect_equal(abs(b$sigma2 - ml$sigma2) < 3 * b$summary$sd[b$summary$parameter == "sigma2"], TRUE)
  expect_equal(dim(b$tau_row), c(1L, 1L)); expect_equal(dim(b$tau_col), c(2L, 2L))
  expect_true(any(startsWith(b$summary$parameter, "tau_col[")))
  expect_equal(unname(b$df), unname(ml$df))
  r3 <- residuals(b, 3); expect_equal(nrow(r3), ml$cols); expect_true("COLID" %in% names(r3))
  expect_error(waic(b, "marginal"), "cross-classified")
  expect_equal(dim(posterior_predict(b, 20, "new_units")), c(20L, ml$n))
  expect_output(print(b), "tau_row")
  # Poisson: the nesting-specific shift moves are left out, and the results track PQL's
  s2 <- hlm_model_crossed(d, "yc") |> outcome_distribution("poisson") |> level1_crossed("x") |> level2_crossed("intercept", row_random = TRUE, col_random = TRUE)
  p <- run_crossed(s2); bp <- run_crossed(bayesian(s2, chains = 2, iter = 1000, warmup = 500, engine = "rust", seed = 2))
  expect_true(all(abs(bp$gamma - p$gamma) < bp$fixed$sd))
  expect_true(all(bp$summary$rhat < 1.05))
  s3 <- s2; s3$data$levels <- "hcm3"; expect_error(bayesian(s3), "normal, Bernoulli and binomial")
})
