test_that("derived quantities match their draw-by-draw definitions", {
  skip_if_not(.use_rust())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("meanses", "sector"), random = TRUE) |> level2("ses", "sector", random = TRUE)
  b <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 300, seed = 2))
  z <- bayes_derived(b, trace_max = 100)
  all <- do.call(rbind, b$draws); tb <- z$table; row <- function(p) tb[tb$parameter == p, ]
  expect_equal(row("SD(SES), level 2")$mean, mean(sqrt(all[, "tau2[SES,SES]"])))
  expect_equal(row("corr(SES, INTRCPT), level 2")$mean, mean(all[, "tau2[SES,INTRCPT]"] / sqrt(all[, "tau2[INTRCPT,INTRCPT]"] * all[, "tau2[SES,SES]"])))
  expect_equal(row("ICC, level 2")$median, median(all[, "tau2[INTRCPT,INTRCPT]"] / (all[, "tau2[INTRCPT,INTRCPT]"] + all[, "sigma2"])))
  # R2 from the definition, at one draw
  X <- b$design$X; Z <- b$design$Z2; g <- all[1, 1:5]; Tm <- matrix(all[1, c(7, 8, 8, 9)], 2)
  vf <- var(drop(X %*% g)); vr <- mean(rowSums((Z %*% Tm) * Z)); r2m <- vf / (vf + vr + all[1, "sigma2"])
  b1 <- b; b1$draws <- list(b$draws[[1]][1, , drop = FALSE]); z1 <- bayes_derived(b1)
  expect_equal(z1$table$mean[z1$table$parameter == "R2, marginal (fixed effects)"], unname(r2m))
  # ranks: 160 schools, each draw's ranks a permutation of 1..160; the means average to 80.5
  rk <- z$ranks[["level 2"]]
  expect_equal(names(z$ranks), "level 2")
  expect_equal(nrow(rk), 160); expect_equal(mean(rk$mean_rank), 80.5)
  expect_true(all(diff(rk$mean_rank) >= 0)); expect_equal(attr(rk, "top"), 16)
  expect_equal(length(z$trace$params), ncol(all)); expect_equal(z$trace$every, 3)
  expect_equal(length(z$trace$params[[1]]$chains[[2]]), 100)
  # logistic: pi^2/3 for the level-1 variance; Poisson: no ICC or R2
  sb <- hlm_model(d, "minority") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  bb <- run_model(bayesian(sb, chains = 2, iter = 200, warmup = 200, seed = 2)); zb <- bayes_derived(bb)
  ab <- do.call(rbind, bb$draws)
  expect_equal(zb$table$mean[zb$table$parameter == "ICC, level 2"], mean(ab[, "tau2[INTRCPT,INTRCPT]"] / (ab[, "tau2[INTRCPT,INTRCPT]"] + pi^2 / 3)))
  # t-distributed random effects: no ICC or R2
  bt <- run_model(bayesian(s, chains = 2, iter = 200, warmup = 200, seed = 2, random_effects = "t"))
  expect_false(any(grepl("ICC|R2", bayes_derived(bt)$table$parameter)))
})

test_that("three-level ICCs share the intercept variances; cross-classified fits get ICCs, R2 and ranks", {
  skip_if_not(.use_rust()); skip_on_cran()
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  b3 <- run_model(bayesian(s3, chains = 2, iter = 200, warmup = 200, seed = 3))
  z <- bayes_derived(b3); a <- do.call(rbind, b3$draws)
  t2 <- a[, "tau2[INTRCPT,INTRCPT]"]; t3 <- a[, grep("^tau3\\[", colnames(a))[1]]
  expect_equal(z$table$mean[z$table$parameter == "ICC, level 2"], mean(t2 / (t2 + t3 + a[, "sigma2"])))
  expect_equal(z$table$mean[z$table$parameter == "ICC, level 3"], mean(t3 / (t2 + t3 + a[, "sigma2"])))
  # both levels' units ranked: the schools by their effects among the level-3 draws
  expect_equal(names(z$ranks), c("level 2", "level 3"))
  r3 <- z$ranks[["level 3"]]; U <- do.call(rbind, b3$u_draws)
  expect_equal(nrow(r3), b3$design$K); expect_equal(mean(r3$mean_rank), (b3$design$K + 1) / 2)
  u3 <- colMeans(U[, b3$design$J + seq_len(b3$design$K)])
  expect_equal(sort(r3$effect), sort(unname(u3)))
  r <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "studid", col_id = "tid", clusters = r("clusters"), cluster_id = "schid")
  s <- hlm_model_crossed(d, "y") |> level1_crossed("year") |>
    level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE)
  f <- run_crossed(bayesian(s, chains = 2, iter = 200, warmup = 200, seed = 2))
  zx <- bayes_derived(f); ax <- do.call(rbind, f$draws)
  expect_true(all(c("SD(INTRCPT/THETA), rows", "SD(INTRCPT/THETA), columns", "SD(INTRCPT/THETA), clusters") %in% zx$table$parameter))
  # the rows' intercept variance (they have a random slope too) over all three and sigma^2
  ti <- ax[, c("tau_row[INTRCPT/THETA,INTRCPT/THETA]", "tau_col[INTRCPT/THETA,INTRCPT/THETA]", "tau_clus[INTRCPT/THETA,INTRCPT/THETA]")]
  expect_equal(zx$table$mean[zx$table$parameter == "ICC, rows"], mean(ti[, 1] / (rowSums(ti) + ax[, "sigma2"])))
  # R2 at one draw: var(X gamma) and the mean over records of z'Tz, from the design's Z columns
  f1 <- f; f1$draws <- list(f$draws[[1]][1, , drop = FALSE]); z1 <- bayes_derived(f1); a1 <- f1$draws[[1]][1, ]
  X <- f$design$X; Z <- as.matrix(f$design$Zall); vf <- var(drop(X %*% a1[seq_len(ncol(X))]))
  R <- f$xc_facs$row$U; C <- f$xc_facs$col$U
  Tr <- matrix(a1[c("tau_row[INTRCPT/THETA,INTRCPT/THETA]", "tau_row[YEAR/THETA,INTRCPT/THETA]", "tau_row[YEAR/THETA,INTRCPT/THETA]", "tau_row[YEAR/THETA,YEAR/THETA]")], 2)
  zr <- cbind(rowSums(Z[, 1:R]), rowSums(Z[, R + 1:R]))     # each record's row-effect covariates (one row each)
  vr <- mean(rowSums((zr %*% Tr) * zr)) + mean(rowSums(Z[, 2 * R + 1:C]^2)) * a1[["tau_col[INTRCPT/THETA,INTRCPT/THETA]"]] +
        mean(rowSums(Z[, 2 * R + C + seq_len(f$xc_facs$clus$U)]^2)) * a1[["tau_clus[INTRCPT/THETA,INTRCPT/THETA]"]]
  expect_equal(z1$table$mean[z1$table$parameter == "R2, marginal (fixed effects)"], unname(vf / (vf + vr + a1[["sigma2"]])))
  expect_equal(names(zx$ranks), c("rows", "columns", "clusters"))
  expect_equal(nrow(zx$ranks$clusters), f$xc_facs$clus$U)
  expect_equal(sort(zx$ranks$rows$unit), sort(as.character(f$xc_facs$row$ids)))
})

test_that("bayes_factors(): the Savage-Dickey ratio with a normal likelihood", {
  skip_if_not(.use_rust())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("meanses", "sector"), random = TRUE)
  b <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 300, seed = 4))
  bf <- bayes_factors(b); a <- do.call(rbind, b$draws)
  expect_true(is.na(bf$bf10[1]))                                    # the intercept isn't tested
  # with the test prior the fit's own, BF01 is the posterior density at 0 over the prior's
  g <- b$priors$gamma_sd; k <- 3; m <- mean(a[, k]); v <- var(a[, k])
  b1 <- bayes_factors(b, prior_sd = g)
  expect_equal(1 / b1$bf10[k], dnorm(0, m, sqrt(v)) / dnorm(0, 0, g))
  # the default: r times sd(y) over the predictor's SD
  expect_equal(bf$prior_sd[k], 0.5 * sd(b$design$y) / sd(b$design$X[, k]))
  # a wider prior favours H0 more; one-sided Bayes factors average to the two-sided one
  expect_lt(bayes_factors(b, r = 5)$bf10[k], bf$bf10[k])
  expect_equal((bf$bf_plus + bf$bf_minus)[k] / 2, bf$bf10[k])
  expect_equal(bf$p_h1, bf$bf10 / (1 + bf$bf10))
})

test_that("Rao-Blackwellized Bayes factors: the samplers' conditional moments", {
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", c("meanses", "sector"), random = TRUE)
  # at each kept draw (thin 1), the fixed effects' conditional posterior given the previous
  # draw's sigma^2 and tau, with the random intercepts integrated out: GLS school by school
  gls <- function(b, k) {
    X <- b$design$X; y <- b$design$y; g <- b$design$g2; p <- ncol(X)
    dr <- b$draws[[1]][k - 1, ]; s2 <- dr[["sigma2"]]; t <- dr[["tau2[INTRCPT,INTRCPT]"]]
    A <- diag(1 / b$priors$gamma_sd^2, p); r <- numeric(p)
    for (j in unique(g)) { i <- g == j; Xj <- X[i, , drop = FALSE]; yj <- y[i]; nj <- sum(i)
      sx <- colSums(Xj); sy <- sum(yj); c_ <- t / (s2 + nj * t)
      A <- A + (crossprod(Xj) - c_ * tcrossprod(sx)) / s2; r <- r + (crossprod(Xj, yj) - c_ * sx * sy) / s2 }
    Ai <- solve(A); unname(c(drop(Ai %*% r), diag(Ai), Ai[upper.tri(Ai)]))
  }
  check <- function(b) {
    p <- ncol(b$design$X)
    expect_equal(dim(b$rb[[1]]), c(40L, p * (p + 3L) / 2L))
    for (k in c(2, 17, 40)) expect_equal(unname(b$rb[[1]][k, ]), gls(b, k), tolerance = 1e-8)
  }
  if (.use_rust()) {
    check(run_model(bayesian(s, chains = 1, iter = 40, warmup = 10, seed = 3)))
    check(run_model(bayesian(s, chains = 1, iter = 40, warmup = 10, seed = 3, engine = "gibbs")))
  }
  old <- options(hlmsteps.backend = "r"); on.exit(options(old))
  br <- run_model(bayesian(s, chains = 1, iter = 40, warmup = 10, seed = 3)); check(br)
  options(old)
  skip_if_not(.use_rust())
  b <- run_model(bayesian(s, chains = 2, iter = 300, warmup = 300, seed = 4))
  bf <- bayes_factors(b); k <- 3
  expect_equal(attr(bf, "n_rb"), 600L)
  # with the fit's own prior the weights are all 1: the average conditional density at 0
  g <- b$priors$gamma_sd; R <- do.call(rbind, b$rb); p <- ncol(b$design$X)
  b1 <- bayes_factors(b, prior_sd = g)
  expect_equal(b1$log_bf10_rb[k], dnorm(0, 0, g, log = TRUE) - log(mean(dnorm(0, R[, k], sqrt(R[, p + k])))))
  expect_equal(b1$ess_rb[k], min(600, sum(dnorm(0, R[, k], sqrt(R[, p + k])))^2 / sum(dnorm(0, R[, k], sqrt(R[, p + k]))^2)))
  # the same order as the normal approximation where 0 isn't far in the posterior's tail (here
  # about 4 SDs out, where the mixture over the variance components has the heavier tail)
  expect_lt(abs(bf$log_bf10_rb[k] - bf$log_bf10[k]), 1.5); expect_gt(bf$ess_rb[k], 100)
  expect_equal((bf$bf_plus_rb + bf$bf_minus_rb)[k] / 2, bf$bf10_rb[k])
  expect_true(all(bf$ess_rb[-1] <= 600))
  # none for Poisson (its sampler's Metropolis steps have no such conditional)
  sp <- hlm_model(d, "minority") |> outcome_distribution("poisson") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  bp <- run_model(bayesian(sp, chains = 1, iter = 50, warmup = 50, seed = 2))
  expect_equal(attr(bayes_factors(bp), "n_rb"), 0L); expect_true(all(is.na(bayes_factors(bp)$bf10_rb)))
})
