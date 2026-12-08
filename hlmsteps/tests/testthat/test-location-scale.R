x <- function(f) system.file("extdata", f, package = "hlmsteps")
ema <- function() hlm_data(read.csv(x("ema1.csv")), read.csv(x("ema2.csv")), id2 = "id")

test_that("with constant variances the location-scale model is the ordinary model", {
  s <- hlm_model(ema(), "mood") |> level1("alone") |> level2("intercept", random = TRUE)
  m <- location_scale(s, random_scale = FALSE, points = 5)
  f <- run_model(estimation(s, "ML"))
  expect_equal(m$deviance, f$deviance, tolerance = 1e-8)
  expect_equal(m$mean$estimate, unname(f$gamma), tolerance = 1e-5)
  expect_equal(exp(m$between$estimate), f$tau2[1, 1], tolerance = 1e-5, ignore_attr = TRUE)
  expect_equal(exp(m$within$estimate), f$sigma2, tolerance = 1e-5)
  expect_equal(m$standard$df, 0)
})

test_that("the location-scale model recovers a within-unit variance effect", {
  d <- ema(); keep <- d$l2$id <= 60
  d2 <- hlm_data(d$l1[d$l1$id %in% d$l2$id[keep], ], d$l2[keep, ], id2 = "id")
  s <- hlm_model(d2, "mood") |> level1("alone") |> level2("intercept", random = TRUE)
  m <- location_scale(s, within = "alone", association = FALSE, points = 5)
  expect_gt(m$within$estimate[2], 0.1)               # 0.3 in the simulation
  expect_gt(m$scale$estimate[1], 0.2)                # sigma_omega 0.5
  expect_lt(m$deviance, m$standard$deviance)
  expect_equal(nrow(m$units), 60)
  expect_error(location_scale(level2(s, "alone", random = TRUE)), "random intercept only")
})

test_that("MIXREGLS's adaptive quadrature gives the integral, with level-1 BS covariates and a quadratic association", {
  set.seed(7)
  J <- 4; n <- 5; id <- rep(seq_len(J), each = n)
  X <- cbind(1, rnorm(J * n)); U <- cbind(1, rbinom(J * n, 1, 0.5)); W <- cbind(1, rnorm(J * n))
  y <- 1 + 0.5 * X[, 2] + rnorm(J * n, sd = 1.5)
  dat <- list(y = y, X = X, U = U, W = W, idx = split(seq_len(J * n), id))
  par <- c(1, 0.5, 0.2, 0.4, 0.3, 0.2, 0.25, -0.15, log(0.6))
  opt <- list(random_scale = TRUE, association = "quadratic", gh = hlmsteps:::.gh(30))
  dev <- hlmsteps:::.ls_dev(par, dat, opt)
  # the same integral by brute force
  pt <- hlmsteps:::.ls_parts(par, dat, opt)
  brute <- 0
  for (i in dat$idx) {
    r <- y[i] - drop(X[i, ] %*% pt$beta); s <- exp(drop(U[i, ] %*% pt$alpha) / 2); eta <- drop(W[i, ] %*% pt$tau)
    f1 <- function(t1) vapply(t1, function(a) stats::integrate(function(t2) vapply(t2, function(b) {
      v <- exp(eta + pt$tl * a + pt$tq * a^2 + pt$sw * b); prod(stats::dnorm(r, s * a, sqrt(v))) * stats::dnorm(a) * stats::dnorm(b) }, 1), -9, 9, rel.tol = 1e-10)$value, 1)
    brute <- brute + log(stats::integrate(f1, -9, 9, rel.tol = 1e-10)$value)
  }
  expect_equal(dev, -2 * brute, tolerance = 1e-8)
  # 11 points, MIXREGLS's default: within 3e-4
  expect_lt(abs(hlmsteps:::.ls_dev(par, dat, utils::modifyList(opt, list(gh = hlmsteps:::.gh(11)))) + 2 * brute), 3e-4)
})

test_that("MIXREGLS's options: level-1 BS covariates, a quadratic association and the stages", {
  d <- ema(); keep <- d$l2$id <= 40
  d2 <- hlm_data(d$l1[d$l1$id %in% d$l2$id[keep], ], d$l2[keep, ], id2 = "id")
  s <- hlm_model(d2, "mood") |> level1("alone") |> level2("intercept", random = TRUE)
  m <- location_scale(s, between = "alone", within = "alone", association = "quadratic", points = 5, stages = TRUE)
  expect_equal(m$between$effect, c("INTRCPT", "ALONE"))
  expect_equal(m$scale$effect, c("association (tau_l)", "quadratic association (tau_q)", "random scale SD (sigma_omega)"))
  expect_equal(m$npar, 2 + 2 + 2 + 3)
  expect_equal(m$stages$deviance[3], m$deviance)
  expect_equal(m$stages$npar, c(5, 6, 9))
  s1 <- location_scale(s, between = "alone", random_scale = FALSE, points = 5)
  expect_equal(m$stages$deviance[1], s1$deviance, tolerance = 1e-6)
  expect_true(all(diff(m$stages$deviance) <= 1e-6))
  expect_equal(names(m$units), c("unit", "n", "location", "scale", "theta1", "theta2"))
  expect_true(any(grepl("MIXREGLS's stages", hlmsteps:::.ls_lines(m))))
  # TRUE and FALSE still mean linear and none
  a <- location_scale(s, association = TRUE, points = 3); b <- location_scale(s, association = "linear", points = 3)
  expect_equal(a$deviance, b$deviance); expect_equal(a$association, "linear")
  expect_equal(location_scale(s, association = FALSE, points = 3)$association, "none")
})
