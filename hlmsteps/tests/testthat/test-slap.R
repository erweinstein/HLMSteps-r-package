# Cross-classified and multiple-membership models with non-normal outcomes by full ML: the
# sparse Laplace approximation (R/slap.R and its Rust twin, slap.rs)

hcm2 <- function(n = NULL) {
  f <- function(k) utils::read.csv(system.file("extdata", paste0("sim_hcm2_", k, ".csv"), package = "hlmsteps"))
  l1 <- f("l1"); if (!is.null(n)) l1 <- l1[seq_len(n), ]
  l1$yo <- pmin(l1$yc, 2)
  list(l1 = l1, rows = f("rows"), cols = f("cols"), d = hlm_data_crossed(l1, f("rows"), f("cols"), row_id = "nb", col_id = "sch"))
}
xspec <- function(d, y, fam, row_random = TRUE, col_random = TRUE, extra = list())
  crossed_spec_from_list(list(outcome = y, distribution = c(list(family = fam), extra), level1 = list(list(var = "x")),
    equations = list(list(coef = "intercept", row = list("deprive"), col = list("quality"), row_random = row_random, col_random = col_random))), d)

test_that("a crossed Bernoulli model by Laplace gives lme4's estimates", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  s <- crossed_spec_from_list(list(outcome = "yb", distribution = list(family = "bernoulli"), level1 = list(list(var = "x")),
       equations = list(list(coef = "intercept", row = list(), col = list("quality"), row_random = TRUE, col_random = TRUE))), h$d)
  f <- run_crossed(s, method = "Laplace")
  # lme4 1.1: glmer(yb ~ x + quality + (1 | nb) + (1 | sch), family = binomial) gives -2 log L = 2617.621603,
  # (Intercept) -0.1106924, x 0.2299921, quality 0.2937643, variances 0.402221 and 0.024482
  expect_equal(f$deviance, 2617.621536, tolerance = 1e-9)
  expect_lt(f$deviance, 2617.621603)
  expect_equal(unname(f$gamma), c(-0.1106924, 0.2937643, 0.2299921), tolerance = 1e-4)
  expect_equal(c(f$tau_row[1, 1], f$tau_col[1, 1]), c(0.402221, 0.024482), tolerance = 1e-3)
  out <- capture.output(print(f))
  expect_true(any(grepl("Laplace approximation at the random effects' joint mode", out, fixed = TRUE)))
  expect_true(any(grepl("Prob(YB_ijk = 1", out, fixed = TRUE)))
})

test_that("a crossed ordinal model by Laplace gives ordinal::clmm()'s fit", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  f <- run_crossed(xspec(h$d, "yo", "ordinal"), method = "Laplace")
  # ordinal 2026.7-26: clmm(factor(yo, ordered = TRUE) ~ x + deprive + quality + (1 | nb) + (1 | sch)) gives
  # -2 log L = 3774.741191, thresholds -1.1353912 and 0.1367812, x 0.3885104, deprive -0.6323965,
  # quality 0.4458454 (its sign convention is the reverse of HLM's), variances 0.5078577 and 0.0807883
  expect_equal(f$deviance, 3774.741191, tolerance = 1e-9)
  expect_equal(unname(f$gamma), c(-1.1353912, 0.6323965, -0.4458454, -0.3885104, 0.1367812 + 1.1353912), tolerance = 1e-5)
  expect_equal(c(f$tau_row[1, 1], f$tau_col[1, 1]), c(0.5078577, 0.0807883), tolerance = 1e-5)
})

test_that("crossed count models by Laplace give glmmTMB's fits", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  zx <- list(zero_inflation = list(predictors = list("x")))
  # glmmTMB 1.1.15.2 (TMB 1.9.25, R 4.5.2): yc ~ x + deprive + quality + (1 | nb) + (1 | sch), ziformula ~ x for the
  # zero-inflated models; -2 log L, (Intercept), deprive, quality, x, the variances, and log alpha or the zero model
  ref <- list(
    poisson = list(7593.956303, c(0.5054909, -0.3829919, 0.2607615, 0.1946766), c(0.2249992, 0.0316677), NULL),
    negbin = list(7046.933668, c(0.5082604, -0.3867995, 0.2653932, 0.2120478), c(0.2113616, 0.0267131), -log(2.7135210)),
    zip = list(7492.387317, c(0.6073706, -0.3714047, 0.2408113, 0.1727264), c(0.2151019, 0.0294656), c(-2.3455502, -0.3730396)),
    zinb = list(7046.933669, c(0.5082606, -0.3868027, 0.2653985, 0.2120500), c(0.2113522, 0.0267129), NULL))
  for (fam in names(ref)) {
    r <- ref[[fam]]
    f <- run_crossed(xspec(h$d, "yc", fam, extra = if (fam %in% c("zip", "zinb")) zx else list()), method = "Laplace")
    expect_equal(f$deviance, r[[1]], tolerance = 1e-9)
    # glmmTMB's negative binomial fit stops about 1e-5 short on its flat likelihood (its ZINB fit, with the
    # zero inflation at 0, gives this model's estimates as hlmsteps does)
    expect_equal(unname(f$gamma), r[[2]], tolerance = if (fam == "negbin") 5e-5 else 5e-6)
    expect_equal(c(f$tau_row[1, 1], f$tau_col[1, 1]), r[[3]], tolerance = if (fam == "negbin") 1e-4 else 5e-6)
    if (fam == "negbin") expect_equal(f$count$fixed_all[5], r[[4]], tolerance = 5e-5)
    if (fam == "zip") expect_equal(f$count$fixed_all[5:6], r[[4]], tolerance = 1e-6)
  }
})

test_that("multiple-membership Bernoulli and Poisson models by Laplace give lme4's fits", {
  skip_if_not(hlmsteps:::.rust_available())
  mmx <- function(k) utils::read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
  pp <- mmx("patients"); pp$agec <- pp$age - mean(pp$age)
  d <- hlm_data_mm(pp, paste0("nurse", 1:4), paste0("w", 1:4), member_data = mmx("nurses"), member_id = "nurse",
                   level2 = mmx("clinics"), id2 = "clinic")
  # lme4 1.1-35 with the nurses' term of Zt replaced by the weight matrix (glFormula, mkGlmerDevfun, bobyqa with
  # rhoend = 1e-10, tolPwrss = 1e-12): readmit ~ severity gives -2 log L = 1535.264156, gammas -2.25450924 and
  # 0.17427903, variances 0.3698073 (nurses) and 0.2791120 (clinics)
  b <- run_mm(level1_mm(hlm_model_mm(d, "readmit", family = "bernoulli"), "severity"), method = "Laplace", lrt = FALSE)
  expect_equal(b$deviance, 1535.264156, tolerance = 1e-9)
  expect_equal(unname(b$gamma), c(-2.25450924, 0.17427903), tolerance = 1e-6)
  expect_equal(c(b$tau_members[1, 1], b$tau_clusters[1, 1]), c(0.3698073, 0.2791120), tolerance = 1e-5)
  # severity ~ agec, Poisson: lme4's deviance function gives 8215.975881 at these estimates with tolPwrss = 1e-13
  # (8215.975907 at 1e-12), gammas 1.6189219 and -0.00075380, variances 0.0278434 and 0
  p <- run_mm(level1_mm(hlm_model_mm(d, "severity", family = "poisson"), "agec"), method = "Laplace", lrt = FALSE)
  expect_equal(p$deviance, 8215.975881, tolerance = 1e-9)
  expect_equal(unname(p$gamma), c(1.6189219, -0.00075380), tolerance = 1e-5)
  expect_equal(p$tau_members[1, 1], 0.0278434, tolerance = 1e-5)
  expect_lt(p$tau_clusters[1, 1], 1e-8)
})

test_that("SparseNUTS agrees with Stan on the crossed Bernoulli model", {
  skip_if_not(hlmsteps:::.rust_available())
  skip_if(Sys.getenv("HLMSTEPS_SLOW") == "", "set HLMSTEPS_SLOW=1 to run (about 1 minute)")
  h <- hcm2()
  s <- crossed_spec_from_list(list(outcome = "yb", distribution = list(family = "bernoulli"), level1 = list(list(var = "x")),
       equations = list(list(coef = "intercept", row = list(), col = list("quality"), row_random = TRUE, col_random = TRUE))), h$d)
  p <- snuts(run_crossed(s, method = "Laplace"), chains = 4, iter = 3000, warmup = 1000, seed = 2026)
  # Stan (CmdStan 2.40.0 through brms 2.24.0, R 4.5.2; run by Eliot, Dec 7, 2026): yb ~ 0 + Intercept + x + quality +
  # (1 | nb) + (1 | sch), N(0, 1000^2) on the fixed effects, flat priors on the SDs, 4 x 3000 (1000 warmup),
  # adapt_delta 0.99, no divergences. Posterior means (intercept, quality, x, the nb and sch variances) and their
  # Monte Carlo SEs; this run's MCSEs (posterior::mcse_mean) were 0.0016449, 0.0010199, 0.0005391, 0.0023713, 0.0008880
  stan <- c(-0.108407, 0.294626, 0.231162, 0.447223, 0.044529)
  se <- sqrt(c(0.002073, 0.000883, 0.000441, 0.002330, 0.000764)^2 + c(0.0016449, 0.0010199, 0.0005391, 0.0023713, 0.0008880)^2)
  expect_true(all(abs(p$summary$mean - stan) < 3 * se))
  expect_equal(p$summary$sd, c(0.114346, 0.069613, 0.049141, 0.121966, 0.041071), tolerance = 0.05)
})

test_that("three-level count models by Laplace give glmmTMB's fits", {
  skip_if_not(hlmsteps:::.rust_available())
  # students in classes in schools, simulated (the data given to glmmTMB and SuperMix)
  set.seed(2026); K <- 40; J <- 6; n <- 8
  s <- rep(1:K, each = J * n); c <- rep(1:(K * J), each = n); x <- round(rnorm(K * J * n), 3); w <- rep(round(rnorm(K), 3), each = J * n)
  eta <- 0.4 + 0.3 * x - 0.25 * w + rep(rnorm(K, 0, 0.35), each = J * n) + rep(rnorm(K * J, 0, 0.5), each = n)
  t <- data.frame(school = s, class = 1000 * s + c, y = rnbinom(length(eta), size = 1.8, mu = exp(eta)), x = x, w = w)
  d <- hlm_data(t[c("school", "class", "y", "x")], unique(t[c("class", "school")]), unique(t[c("school", "w")]), id2 = "class", id3 = "school")
  sp <- function(fam) hlm_model(d, "y") |> outcome_distribution(fam) |> level1("x") |> level3("intercept", "intercept", "w", "none") |>
    estimation(method = "Laplace")
  # glmmTMB 1.1.15.2 (R 4.5.2): y ~ x + w + (1 | school) + (1 | class), ziformula ~ x; -2 log L, (Intercept), w, x,
  # the class and school variances, and the zero model or alpha = 1/theta
  ref <- list(poisson = list(7383.145186, c(0.337497, -0.295950, 0.304905), c(0.310708, 0.171274)),
              negbin = list(6817.337680, c(0.372629, -0.298382, 0.311721), c(0.235860, 0.173720), 0.550914),
              zip = list(7101.668960, c(0.562963, -0.288570, 0.242528), c(0.270859, 0.151946), c(-1.512675, -0.349956)),
              zinb = list(6812.032504, c(0.432497, -0.298340, 0.280951), c(0.238041, 0.172188), c(-2.878738, -0.528703), 0.439891))
  for (fam in names(ref)) {
    r <- ref[[fam]]; m <- sp(fam); if (fam %in% c("zip", "zinb")) m <- zero_inflation(m, "x")
    f <- run_model(m)
    expect_equal(f$deviance, r[[1]], tolerance = 1e-9)
    expect_equal(unname(f$gamma), r[[2]], tolerance = 1e-4)
    expect_equal(c(f$tau2[1, 1], f$tau3[1, 1]), r[[3]], tolerance = 1e-4)
    if (fam == "negbin") expect_equal(exp(f$count$fixed_all[4]), r[[4]], tolerance = 1e-5)
    if (fam %in% c("zip", "zinb")) expect_equal(f$count$fixed_all[4:5], r[[4]], tolerance = 1e-4)
    if (fam == "zinb") expect_equal(exp(f$count$fixed_all[6]), r[[5]], tolerance = 1e-5)
  }
})

test_that("Bayesian multiple-membership models agree with Stan's", {
  mmx <- function(k) utils::read.csv(system.file("extdata", paste0("mm_", k, ".csv"), package = "hlmsteps"))
  d <- hlm_data_mm(mmx("patients"), paste0("nurse", 1:4), paste0("w", 1:4), member_data = mmx("nurses"), member_id = "nurse",
                   level2 = mmx("clinics"), id2 = "clinic")
  # Stan (CmdStan 2.40.0 through brms 2.24.0; run by Eliot, Dec 7, 2026), (1 | mm(nurse1, ..., nurse4, weights =
  # cbind(w1, ..., w4), scale = FALSE)) + (1 | clinic), N(0, 1000^2) fixed effects, flat priors on sigma and the SDs,
  # 4 x 3000 (1000 warmup): posterior means and their Monte Carlo SEs. Linear: intercept, severity, sigma^2, nurse and
  # clinic variances
  b <- run_mm(bayesian(level1_mm(hlm_model_mm(d, "satisfy"), "severity"), chains = 4, iter = 6000, warmup = 1000, seed = 2026,
                       priors = bayes_priors(tau = "uniform")))
  stan <- c(73.62876, -1.16753, 66.38996, 8.71543, 4.08661)
  # Stan's MCSEs (about) and the Gibbs run's (posterior::mcse_mean)
  se <- sqrt(c(0.008, 0.0008, 0.025, 0.04, 0.04)^2 + c(0.0043651, 0.0004443, 0.0175274, 0.0386735, 0.0349929)^2)
  expect_true(all(abs(b$summary$mean - stan) < 3.5 * se))
  skip_if_not(hlmsteps:::.rust_available())
  skip_if(Sys.getenv("HLMSTEPS_SLOW") == "", "set HLMSTEPS_SLOW=1 to run (about 1 minute)")
  # Bernoulli by SparseNUTS: intercept, severity, nurse and clinic variances
  f <- run_mm(level1_mm(hlm_model_mm(d, "readmit", family = "bernoulli"), "severity"), method = "Laplace", lrt = FALSE)
  p <- snuts(f, chains = 4, iter = 3000, warmup = 1000, seed = 2026)
  stan2 <- c(-2.27024, 0.17584, 0.44072, 0.38918)
  se2 <- sqrt(c(0.003, 0.0003, 0.006, 0.006)^2 + c(0.0021970, 0.0001954, 0.0062799, 0.0066625)^2)
  expect_true(all(abs(p$summary$mean - stan2) < 3.5 * se2))
})

test_that("with one classification the sparse Laplace fit is the two-level Laplace fit", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  l1s <- h$l1[order(h$l1$nb), ]; d2 <- hlm_data(l1s, h$rows, id2 = "nb")
  for (fam in c("negbin", "ordinal")) {
    y <- if (fam == "ordinal") "yo" else "yc"
    s <- crossed_spec_from_list(list(outcome = y, distribution = list(family = fam), level1 = list(list(var = "x")),
         equations = list(list(coef = "intercept", row = list("deprive"), col = list(), row_random = TRUE, col_random = FALSE))), h$d)
    a <- run_crossed(s, method = "Laplace")
    s2 <- estimation(level2(level1(outcome_distribution(hlm_model(d2, y), fam), "x"), "intercept", "deprive"), method = "Laplace")
    b <- run_model(s2)
    expect_equal(a$deviance, b$deviance, tolerance = 1e-8)
    expect_equal(unname(a$gamma), unname(b$gamma[seq_along(a$gamma)]), tolerance = 1e-5)
  }
})

test_that("the R and Rust versions of the sparse Laplace fit agree", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2(400)
  s <- xspec(h$d, "yo", "ordinal")
  old <- options(hlmsteps.backend = "rust"); on.exit(options(old))
  a <- run_crossed(s, method = "Laplace")
  options(hlmsteps.backend = "r")
  b <- run_crossed(s, method = "Laplace")
  expect_equal(a$deviance, b$deviance, tolerance = 1e-9)
  expect_equal(unname(a$gamma), unname(b$gamma), tolerance = 1e-6)
  expect_equal(sqrt(diag(a$vcov)), sqrt(diag(b$vcov)), tolerance = 1e-4)
})

test_that("counts in cross-classified and multiple-membership models", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  f <- run_crossed(xspec(h$d, "yc", "zip", extra = list(zero_inflation = list(predictors = list("x")))))
  expect_true(f$converged)
  r <- crossed_results(f)
  expect_length(r$laplace$zero, 2)
  expect_true(any(grepl("Model for the excess zeros", r$text, fixed = TRUE)))
  expect_error(run_crossed(xspec(h$d, "yc", "zip", extra = list(zero_inflation = list(predictors = list(), random = TRUE)))), "two-level models")
  fm <- function(n) utils::read.csv(system.file("extdata", paste0("mmmc_", n, ".csv"), package = "hlmsteps"))
  st <- fm("students"); set.seed(5); st$cnt <- rnbinom(nrow(st), size = 2, mu = exp(0.5 + (st$score - mean(st$score)) / 20))
  d <- hlm_data_mm(st, c("school1", "school2"), c("wsch1", "wsch2"), member_data = fm("schools"), member_id = "school")
  s <- level1_mm(hlm_model_mm(d, "cnt", family = "negbin"), "ks2", "grand")
  m <- run_mm(s)
  expect_s3_class(m, "hlm_mm_lap_fit")
  expect_true(m$converged)
  out <- capture.output(print(m))
  expect_true(any(grepl("Dispersion (negative binomial", out, fixed = TRUE)))
  expect_false(is.null(mm_results(m)$laplace$alpha))
})

test_that("SparseNUTS: gradients agree between R and Rust, and the sampler recovers the posterior", {
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2()
  s <- crossed_spec_from_list(list(outcome = "yo", distribution = list(family = "ordinal"), level1 = list(list(var = "x")),
       equations = list(list(coef = "intercept", row = list(), col = list("quality"), row_random = TRUE, col_random = TRUE),
                        list(coef = "x", row_random = TRUE))), h$d)
  fit <- run_crossed(s, method = "Laplace"); D <- fit$slap$D
  st <- hlmsteps:::.snuts_state(D); set.seed(2); x <- c(fit$slap$v, fit$slap$par) + stats::rnorm(ncol(D$Z) + length(fit$slap$par), 0, 0.1)
  a <- .Call("wrap__rs_slap_logpost", st$ptr, x, 1000, PACKAGE = "hlmsteps"); b <- hlmsteps:::.slap_lp_r(D, x, 1000)
  expect_equal(a$lp, b$lp, tolerance = 1e-10)
  expect_equal(a$grad, b$grad, tolerance = 1e-8)
  k <- ncol(D$Z) + seq_along(fit$slap$par)
  ng <- vapply(k, function(j) { xp <- x; xp[j] <- xp[j] + 1e-6; xm <- x; xm[j] <- xm[j] - 1e-6
    (hlmsteps:::.slap_lp_r(D, xp, 1000)$lp - hlmsteps:::.slap_lp_r(D, xm, 1000)$lp) / 2e-6 }, 1)
  expect_equal(b$grad[k], ng, tolerance = 1e-5)
  sb <- crossed_spec_from_list(list(outcome = "yb", distribution = list(family = "bernoulli"), level1 = list(list(var = "x")),
       equations = list(list(coef = "intercept", row = list(), col = list("quality"), row_random = TRUE, col_random = TRUE))), h$d)
  fb <- run_crossed(sb, method = "Laplace")
  p <- snuts(fb, chains = 2, iter = 300, warmup = 100, seed = 3)
  expect_equal(p$diagnostics$divergent, 0)
  expect_true(all(p$summary$rhat < 1.1))
  # the fixed effects' posterior means within a posterior SD or so of the ML estimates
  expect_true(all(abs(p$summary$mean[1:3] - fb$gamma) < 0.5 * p$summary$sd[1:3] + 0.02))
  expect_true(any(grepl("SparseNUTS", capture.output(print(p)), fixed = TRUE)))
  # the same seed gives the same chains
  expect_identical(snuts(fb, chains = 1, iter = 60, warmup = 30, seed = 3)$draws, snuts(fb, chains = 1, iter = 60, warmup = 30, seed = 3)$draws)
  # a variance at zero at the Laplace estimates: the chains start it near zero (Rust and the R twin).
  # (Until Dec 21, 2026 this fit ended with negative factors, which the sampler took for zeros;
  # the fit now gives each factor a non-negative diagonal, so a zero is put in by hand.)
  fn <- run_crossed(xspec(h$d, "yc", "negbin"), method = "Laplace")
  expect_true(all(fn$slap$par[6:7] > 0))
  fn$slap$par[7] <- 0
  pn <- snuts(fn, chains = 2, iter = 200, warmup = 100, seed = 1)
  expect_true(pn$boundary)
  expect_true(any(grepl("at zero at the Laplace estimates", capture.output(print(pn)), fixed = TRUE)))
  expect_true(all(is.finite(pn$draws)))
  old <- options(hlmsteps.backend = "r"); on.exit(options(old))
  pr <- snuts(fn, chains = 1, iter = 40, warmup = 20, seed = 1)
  expect_true(pr$boundary)
  expect_true(all(is.finite(pr$draws)))
})

test_that("three-level count and ordinal models by the sparse Laplace approximation", {
  skip_if_not(hlmsteps:::.rust_available())
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  l1 <- utils::read.csv(x("eg1.csv.gz"))
  l1$mo <- cut(l1$math, stats::quantile(l1$math, c(0, .33, .67, 1)), include.lowest = TRUE, labels = FALSE) - 1
  eg <- hlm_data(l1, utils::read.csv(x("eg2.csv.gz")), utils::read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level3("intercept", "intercept", "lowinc", "grand") |>
    estimation(method = "Laplace")
  a <- hlmsteps:::.run_nested3_lap(s)
  # lme4: glmer(cnt ~ year + lowinc_c + (1 | schoolid/childid), family = poisson): -2 log L = 22521.406911 at its
  # default tolerances, 22521.406072 with glmerControl(tolPwrss = 1e-12, optimizer = "bobyqa", rhoend = 1e-10),
  # year 0.307136732, variances 0.027407 (children) and 0.012887 (schools)
  expect_equal(a$deviance, 22521.406072, tolerance = 1e-9)
  expect_equal(unname(a$gamma[3]), 0.307136732, tolerance = 1e-5)
  expect_equal(c(a$tau2[1, 1], a$tau3[1, 1]), c(0.027407, 0.012887), tolerance = 1e-3)
  b <- run_model(hlm_model(eg, "cnt") |> outcome_distribution("negbin") |> level1("year") |> level3("intercept", "intercept", "lowinc", "grand"))
  expect_s3_class(b, "hlm_nested_lap_fit")
  expect_true(any(grepl("Three-level model, negative binomial outcome", capture.output(print(b)), fixed = TRUE)))
  # three-level Bernoulli by the sparse Laplace approximation: lme4's glmer(pos ~ year + (1 | schoolid/childid),
  # family = binomial) gives -2 log L = 5665.259, gammas -1.292331, 2.556743 at its default tolerances, and
  # 5665.231275, -1.2931283, 2.5578655 with the tight ones above
  l1$pos <- as.integer(l1$cnt > 2)
  egb <- hlm_data(l1, utils::read.csv(x("eg2.csv.gz")), utils::read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  lb <- run_model(hlm_model(egb, "pos") |> outcome_distribution("bernoulli") |> level1("year") |> estimation(method = "Laplace"))
  expect_s3_class(lb, "hlm_nested_lap_fit")
  expect_equal(lb$deviance, 5665.231275, tolerance = 1e-9)
  expect_equal(unname(lb$gamma), c(-1.2931283, 2.5578655), tolerance = 1e-6)
  o <- run_model(hlm_model(eg, "mo") |> outcome_distribution("ordinal") |> level1("year") |> estimation(method = "Laplace"))
  expect_true(o$converged)
  expect_true("THOLD2" %in% names(o$gamma))
  # ordinal 2026.7-26: clmm(factor(mo, ordered = TRUE) ~ year + (1 | school) + (1 | child)) gives -2 log L = 9682.509920,
  # thresholds -1.3765947 and 2.9642955, year 2.2710307 (sign reversed), variances 6.260115 and 1.483072
  expect_equal(o$deviance, 9682.509920, tolerance = 1e-9)
  expect_equal(unname(o$gamma), c(-1.3765947, -2.2710307, 2.9642955 + 1.3765947), tolerance = 1e-6)
  expect_equal(c(o$tau2[1, 1], o$tau3[1, 1]), c(6.260115, 1.483072), tolerance = 1e-6)
})

test_that("the Laplace approximation's analytic gradient agrees with R's twin and with differences", {
  # (Dec 21, 2026: the outer search uses it, with a Hessian from its differences; a three-level
  # multinomial model on EG went from 12.7 minutes to 8 seconds, same deviance)
  skip_if_not(hlmsteps:::.rust_available())
  h <- hcm2(); ns <- asNamespace("hlmsteps")
  for (fam in c("poisson", "negbin")) {
    f <- run_crossed(xspec(h$d, "yc", fam), method = "Laplace")
    D <- f$slap$D; st <- ns$.snuts_state(D)
    p0 <- f$slap$par + 0.05 * seq_along(f$slap$par) / length(f$slap$par)
    a <- .Call("wrap__rs_slap_lgrad", st$ptr, as.double(p0), as.double(f$slap$v), PACKAGE = "hlmsteps")
    b <- ns$.slap_lgrad_r(D, p0, f$slap$v)
    expect_equal(a$ll, b$ll, tolerance = 1e-10)
    expect_equal(a$grad, b$grad, tolerance = 1e-7)
    num <- vapply(seq_along(p0), function(k) { hh <- 1e-4 * max(1, abs(p0[k])); pp <- pm <- p0; pp[k] <- pp[k] + hh; pm[k] <- pm[k] - hh
      (ns$.slap_laplace(D, pp, a$v)$ll - ns$.slap_laplace(D, pm, a$v)$ll) / (2 * hh) }, 0)
    expect_lt(max(abs(a$grad - num) / pmax(1, abs(num))), 1e-5)
  }
})
