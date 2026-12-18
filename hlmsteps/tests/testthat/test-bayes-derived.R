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
  expect_equal(nrow(z$ranks), 160); expect_equal(mean(z$ranks$mean_rank), 80.5)
  expect_true(all(diff(z$ranks$mean_rank) >= 0)); expect_equal(attr(z$ranks, "top"), 16)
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

test_that("three-level ICCs share the intercept variances; cross-classified fits get SDs", {
  skip_if_not(.use_rust()); skip_on_cran()
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  b3 <- run_model(bayesian(s3, chains = 2, iter = 200, warmup = 200, seed = 3))
  z <- bayes_derived(b3); a <- do.call(rbind, b3$draws)
  t2 <- a[, "tau2[INTRCPT,INTRCPT]"]; t3 <- a[, grep("^tau3\\[", colnames(a))[1]]
  expect_equal(z$table$mean[z$table$parameter == "ICC, level 2"], mean(t2 / (t2 + t3 + a[, "sigma2"])))
  expect_equal(z$table$mean[z$table$parameter == "ICC, level 3"], mean(t3 / (t2 + t3 + a[, "sigma2"])))
  r <- function(k) read.csv(x(paste0("sim_hcm3_", k, ".csv")))
  d <- hlm_data_crossed(r("l1"), r("rows"), r("cols"), row_id = "studid", col_id = "tid", clusters = r("clusters"), cluster_id = "schid")
  s <- hlm_model_crossed(d, "y") |> level1_crossed("year") |>
    level2_crossed("year", row_random = TRUE, col_random = FALSE) |> level3_crossed("intercept", random = TRUE)
  f <- run_crossed(bayesian(s, chains = 2, iter = 200, warmup = 200, seed = 2))
  zx <- bayes_derived(f)
  expect_true(all(c("SD(INTRCPT/THETA), rows", "SD(INTRCPT/THETA), columns", "SD(INTRCPT/THETA), clusters") %in% zx$table$parameter))
  expect_false(any(grepl("ICC|R2", zx$table$parameter)))            # the rows have a random slope too
  expect_null(zx$ranks)
})
