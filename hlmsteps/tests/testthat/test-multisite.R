# HLM 8.2's "ITT effects for multi-site trials" and "Instrument Variable Effects" (hlm2.exe,
# batch keywords ITTMST_* and IVEFF_*), run on a simulated multisite trial with noncompliance
# (inst/extdata/sim_multisite.R: 60 sites of 40).
ms_data <- function() {
  l1 <- read.csv(system.file("extdata", "sim_multisite_l1.csv", package = "hlmsteps"))
  l2 <- read.csv(system.file("extdata", "sim_multisite_l2.csv", package = "hlmsteps"))
  names(l1) <- tolower(names(l1)); names(l2) <- tolower(names(l2))
  hlm_data(l1, l2, id2 = "site")
}

test_that("multisite_itt() reproduces HLM's ITT option and the FIRC fit", {
  d <- ms_data()
  h <- multisite_itt(d, "y", "z", compat = TRUE)$final
  # HLM (itt3.html): gamma 0.246676 (robust SE 0.046921), sigma^2 1.09089 (SE 0.03189), tau 0.02300 (SE 0.02433),
  # chi-square 72.65259 on 59 d.f., reliability 0.174
  expect_equal(h$gamma, 0.246676, tolerance = 1e-5); expect_equal(h$se_robust, 0.046921, tolerance = 1e-4)
  expect_equal(c(h$sigma2, h$tau), c(1.09089, 0.02300), tolerance = 1e-4)
  expect_equal(c(h$se_sigma2, h$se_tau), c(0.03189, 0.02433), tolerance = 1e-3)
  expect_equal(h$chisq, 72.65259, tolerance = 1e-6); expect_equal(h$chisq_df, 59); expect_equal(round(h$reliability, 3), 0.174)
  # default: the FIRC likelihood, the same as hlm_model() |> firc()
  f <- multisite_itt(d, "y", "z")$final
  fr <- run_model(hlm_model(d, "y") |> level1("z") |> level2("intrcpt1", random = TRUE) |> level2("z", random = TRUE) |>
                    firc() |> estimation(method = "ML"))
  expect_equal(c(f$gamma, f$sigma2, f$tau), unname(c(fr$gamma, fr$sigma2, fr$tau2)), tolerance = 1e-5)
})

test_that("multisite_iv() reproduces HLM's IV option with compat = TRUE", {
  d <- ms_data()
  b <- multisite_iv(d, "y", "z", "d", compat = TRUE)
  # HLM (iv1.html): 0.386900 (SE 0.076171, robust 0.068937); sigma^2 1.21547, tau 0.06333; chi-square 61.06747, reliability .182
  f <- b$final
  expect_equal(f$gamma, 0.386900, tolerance = 2e-5); expect_equal(f$se, 0.076171, tolerance = 2e-4); expect_equal(f$se_robust, 0.068937, tolerance = 1e-4)
  expect_equal(c(f$sigma2, f$tau), c(1.21547, 0.06333), tolerance = 1e-3)
  expect_equal(f$chisq, 61.06747, tolerance = 1e-4); expect_equal(round(f$reliability, 3), 0.182)
  expect_equal(b$step1$gamma, 0.644167, tolerance = 1e-6)
  # the intended computation: the outcome centered correctly, n_j - 1 d.f. per site
  a <- multisite_iv(d, "y", "z", "d")
  expect_true(a$converged); expect_lt(abs(a$final$gamma - 0.3853), 1e-3)
  expect_gt(a$final$tau, f$tau); expect_lt(a$final$sigma2, f$sigma2)
  expect_output(print(a), "Instrumental variable effects")
})

test_that("the four estimators of the average impact and Eq. 20 match direct computation (Raudenbush & Schwartz, 2020)", {
  d0 <- ms_data(); l1 <- d0$l1; l2 <- d0$l2
  set.seed(3); keep <- runif(nrow(l1)) < rep(runif(60, 0.3, 1), each = 40); l1 <- l1[keep, ]
  a <- multisite_itt(hlm_data(l1, l2, id2 = "site"), "y", "z"); e <- a$estimators
  dd <- l1; dd$site <- factor(dd$site); sp <- split(dd, dd$site)
  B <- vapply(sp, function(s) unname(coef(lm(y ~ z, s))[2]), 0); n <- as.vector(table(dd$site))
  s2 <- summary(lm(y ~ site * z, dd))$sigma^2
  V <- s2 / vapply(sp, function(s) sum((s$z - mean(s$z))^2), 0)
  ts <- max(0, mean((B - mean(B))^2 - V)); bp <- sum(n * B) / sum(n); tp <- max(0, mean(n / mean(n) * ((B - bp)^2 - V)))
  W <- list(rep(1, 60), 1 / V, 1 / (V + a$final$tau), n)
  est <- vapply(W, function(w) sum(w * B) / sum(w), 0); se <- vapply(W, function(w) sqrt(sum(w^2 * (ts + V))) / sum(w), 0)
  expect_equal(e$table$estimate, est, tolerance = 1e-10); expect_equal(e$table$se, se, tolerance = 1e-10)
  expect_equal(c(e$tau_sites, e$tau_persons), c(ts, tp), tolerance = 1e-10)
  expect_equal(e$table$estimate[3], a$final$gamma, tolerance = 1e-5)   # the FIRC weights reproduce the FIRC fit
  expect_output(print(a), "estimated four ways")
})

test_that("multisite_iv() gives the across-site regression of ITT effects on compliance (Eq. 27)", {
  d <- ms_data(); b <- multisite_iv(d, "y", "z", "d")
  dd <- d$l1; sp <- split(dd, dd$site)
  B <- vapply(sp, function(s) unname(coef(lm(y ~ z, s))[2]), 0); G <- vapply(sp, function(s) unname(coef(lm(d ~ z, s))[2]), 0)
  f <- lm(B ~ 0 + G); r <- resid(f)
  a <- b$across_sites
  expect_equal(unname(a$table["sites", ]), c(unname(coef(f)), sqrt(sum(G^2 * r^2) * 60 / 59) / sum(G^2)), tolerance = 1e-10)
  expect_equal(a$wald, mean(B) / mean(G), tolerance = 1e-10)
  expect_output(print(b), "no intercept")
})

test_that("multisite_itt() handles a three-level multisite cluster-randomized trial", {
  skip_if_not_installed("lme4")
  set.seed(11); S <- 30; K <- 8
  cl <- expand.grid(k = 1:K, site = 1:S); cl$school <- seq_len(nrow(cl))
  cl$t <- stats::ave(cl$k, cl$site, FUN = function(k) sample(rep(0:1, length.out = length(k))))
  b <- rnorm(S, 0.3, 0.3); u <- rnorm(nrow(cl), 0, 0.3); cl$n <- sample(5:25, nrow(cl), TRUE)
  l1 <- cl[rep(seq_len(nrow(cl)), cl$n), c("site", "school")]
  l1$y <- rnorm(S, 0, 0.5)[l1$site] + b[l1$site] * cl$t[l1$school] + u[l1$school] + rnorm(nrow(l1))
  d <- hlm_data(l1, cl[, c("site", "school", "t")], data.frame(site = 1:S), id2 = "school", id3 = "site")
  a <- multisite_itt(d, "y", "t")
  m <- stats::aggregate(y ~ school + site, l1, mean); m$t <- cl$t[m$school]
  B <- vapply(split(m, m$site), function(s) unname(coef(lm(y ~ t, s))[2]), 0)
  expect_equal(a$estimators$table$estimate[1], mean(B), tolerance = 1e-10)
  f <- suppressMessages(lme4::lmer(y ~ 0 + factor(site) + t + (0 + t | site), m, REML = FALSE))
  expect_equal(a$final$gamma, unname(lme4::fixef(f)["t"]), tolerance = 1e-4)
  # the same as the two-level analysis of the cluster means (FIRC likelihood: between lme4's ML and REML for tau)
  m2 <- multisite_itt(hlm_data(m[, c("site", "y", "t")], data.frame(site = 1:S), id2 = "site"), "y", "t")
  expect_equal(c(a$final$gamma, a$final$tau, a$final$sigma2), c(m2$final$gamma, m2$final$tau, m2$final$sigma2), tolerance = 1e-10)
  expect_equal(a$estimators$table$estimate[1:3], m2$estimators$table$estimate[1:3], tolerance = 1e-10)
  expect_output(print(a), "Level 3: B_k")
  expect_error(multisite_itt(d, "y", "y"), "level-2")
})
