x <- function(f) system.file("extdata", f, package = "hlmsteps")
ns <- asNamespace("hlmsteps")
skip_no_rust <- function() skip_if_not(ns$.rust_available(), "the package was built without its Rust core")
with_kernels <- function(v, expr) {
  old <- Sys.getenv("HLMSTEPS_RUST_KERNELS"); Sys.setenv(HLMSTEPS_RUST_KERNELS = v)
  on.exit(if (nzchar(old)) Sys.setenv(HLMSTEPS_RUST_KERNELS = old) else Sys.unsetenv("HLMSTEPS_RUST_KERNELS"))
  eval.parent(substitute(expr))
}

test_that("the v2 quadrature kernels agree with v1 unit by unit, at two and three levels, on any number of threads", {
  skip_no_rust()
  old <- options(hlmsteps.backend = "rust"); on.exit(options(old))
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("ses", random = TRUE)
  b <- ns$.build(s); idx <- split(seq_along(b$y), b$g2); fam <- ns$.family("bernoulli"); nt <- rep(1, length(b$y))
  gh <- ns$.gh(5); grid <- list(x = as.matrix(expand.grid(gh$x, gh$x)), w = apply(as.matrix(expand.grid(gh$w, gh$w)), 1, prod))
  f <- function(l6 = FALSE, g = grid) ns$.agq_loglik(c(-0.45, 0.7, 0.6, 0.1, 0.2), b, idx, 2, 2, 5, g, FALSE, fam = fam, nt = nt, lap6 = l6, per_unit = TRUE)
  v1 <- with_kernels("v1", f()); options(hlmsteps.cores = 1); v2 <- f(); options(hlmsteps.cores = 2); v2b <- f()
  expect_lt(max(abs(v1 - v2) / abs(v1)), 1e-12); expect_identical(v2, v2b)
  g1 <- list(x = matrix(0, 1, 2), w = pi)
  expect_lt(max(abs(with_kernels("v1", f(TRUE, g1)) - f(TRUE, g1))), 1e-9)
  # three levels (EG, one effect per level), against v1 and the R code
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  b3 <- ns$.build(s3); o <- order(b3$g3, b3$g2); bs <- b3
  bs$y <- b3$y[o]; bs$X <- b3$X[o, , drop = FALSE]; bs$Z2 <- b3$Z2[o, , drop = FALSE]; bs$Z3 <- b3$Z3[o, , drop = FALSE]
  bs$g2 <- match(b3$g2[o], unique(b3$g2[o])); bs$g3 <- match(b3$g3[o], unique(b3$g3[o]))
  bs$G2 <- ns$.grp(bs$g2); bs$G3 <- ns$.grp(bs$g3); bs$S2 <- ns$.grp(bs$g3[!duplicated(bs$g2)])
  gr <- function(g) list(x = matrix(g$x), w = g$w)
  par <- c(-2.69, -0.04, 2.52, sqrt(9.69), sqrt(0.97)); nt3 <- rep(1, length(bs$y))
  f3 <- function() ns$.agq3_loglik(par, bs, 3, 1, 1, gr(ns$.gh(30)), gr(ns$.gh(20)), FALSE, ns$.family("bernoulli"), 0, nt3, per_unit = TRUE)
  options(hlmsteps.cores = 1); a2 <- f3(); a1 <- with_kernels("v1", f3())
  options(hlmsteps.backend = "r"); ar <- f3(); options(hlmsteps.backend = "rust")
  expect_lt(max(abs(a2 - a1) / abs(a1)), 1e-8); expect_lt(max(abs(a2 - ar) / abs(ar)), 1e-8)
  options(hlmsteps.cores = 2); expect_identical(f3(), a2)
})

test_that("engine = 'rust' reproduces its draws on any number of threads and agrees with the R-loop sampler", {
  skip_no_rust()
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  sp <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  old <- options(hlmsteps.cores = 1); on.exit(options(old))
  a <- run_model(bayesian(sp, chains = 2, iter = 600, warmup = 200, engine = "rust", seed = 5))
  options(hlmsteps.cores = 2)
  b <- run_model(bayesian(sp, chains = 2, iter = 600, warmup = 200, engine = "rust", seed = 5))
  expect_identical(a$draws, b$draws)
  g <- run_model(bayesian(sp, chains = 2, iter = 600, warmup = 200, engine = "gibbs", seed = 5))
  z <- (a$summary$mean - g$summary$mean) / sqrt(a$summary$sd^2 / a$summary$ess + g$summary$sd^2 / g$summary$ess)
  expect_true(all(abs(z) < 4))
  expect_s3_class(a, "hlm_bayes_fit"); expect_output(print(a), "whole sampler in Rust")
})

test_that("interweaving leaves the posterior of a linear model unchanged", {
  skip_no_rust()
  set.seed(3); J <- 30; n <- 8; id <- rep(seq_len(J), each = n); xx <- rnorm(J * n)
  y <- 1 + rnorm(J)[id] + (0.5 + rnorm(J, 0, 0.2)[id]) * xx + rnorm(J * n)
  d <- hlm_data(data.frame(id = id, y = y, x = xx), data.frame(id = seq_len(J)), id2 = "id")
  sp <- hlm_model(d, "y") |> level1("x") |> level2("intercept", random = TRUE) |> level2("x", random = TRUE)
  f0 <- run_model(bayesian(sp, chains = 2, iter = 6000, warmup = 500, engine = "rust", interweave = FALSE, seed = 1))
  f1 <- run_model(bayesian(sp, chains = 2, iter = 6000, warmup = 500, engine = "rust", interweave = TRUE, seed = 2))
  z <- (f0$summary$mean - f1$summary$mean) / sqrt(f0$summary$sd^2 / f0$summary$ess + f1$summary$sd^2 / f1$summary$ess)
  expect_true(all(abs(z) < 4))
})

test_that("two-level v2 kernels cover four to six random effects and agree with v1 and R", {
  skip_no_rust()
  old <- options(hlmsteps.backend = "rust", hlmsteps.cores = 1); on.exit(options(old))
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1(c("ses", "female", "minority")) |>
    level2("ses", random = TRUE) |> level2("female", random = TRUE) |> level2("minority", random = TRUE)
  b <- ns$.build(s); idx <- split(seq_along(b$y), b$g2); fam <- ns$.family("bernoulli"); nt <- rep(1, length(b$y))
  gh <- ns$.gh(3); gx <- as.matrix(expand.grid(gh$x, gh$x, gh$x, gh$x)); gw <- apply(as.matrix(expand.grid(gh$w, gh$w, gh$w, gh$w)), 1, prod)
  par <- c(-0.3, 0.6, -0.2, -0.5, rep(0.3, 10))
  f <- function() ns$.agq_loglik(par, b, idx, 4, 4, 3, list(x = gx, w = gw), FALSE, fam = fam, nt = nt, per_unit = TRUE)
  v2 <- f(); v1 <- with_kernels("v1", f())
  options(hlmsteps.backend = "r"); vr <- f(); options(hlmsteps.backend = "rust")
  expect_lt(max(abs(v2 - v1) / abs(v1)), 1e-10); expect_lt(max(abs(v2 - vr) / abs(vr)), 1e-10)
  options(hlmsteps.cores = 2); expect_identical(f(), v2)
})

test_that("the factor draw has covariance Q^-1 and its quadratic form is z'z", {
  skip_no_rust()
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE) |> level2("ses", random = TRUE)
  b <- ns$.bayes_design(s); C <- cbind(Matrix::Matrix(b$X, sparse = TRUE), b$S2); tr <- Matrix::mat2triplet(C, uniqT = TRUE)
  N <- length(b$y); m <- ncol(C); p <- ncol(b$X)
  gst <- .Call("wrap__rs_gibbs_setup", N, m, as.integer(tr$i - 1L), as.integer(tr$j - 1L), as.numeric(tr$x), p, 2L, b$J, 0L, 0L, rep(1e-4, p), PACKAGE = "hlmsteps")
  w <- rep(1 / 36, N); wr <- b$y / 36; t2i <- solve(matrix(c(8, 0.2, 0.2, 0.5), 2))
  r <- .Call("wrap__rs_gibbs_check", gst, w, wr, as.numeric(t2i), numeric(0), 7, PACKAGE = "hlmsteps")
  Q <- Matrix::crossprod(C, Matrix::Diagonal(N, w) %*% C) + Matrix::bdiag(Matrix::Diagonal(p, 1e-4), kronecker(t2i, diag(b$J)))
  expect_equal(r$logdet, as.numeric(Matrix::determinant(Q, logarithm = TRUE)$modulus), tolerance = 1e-10)
  if (isTRUE(r$simplicial)) {
    expect_equal(r$qf, r$zz, tolerance = 1e-10)
    expect_lt(max(abs(r$mean - as.numeric(Matrix::solve(Q, Matrix::crossprod(C, wr))))), 1e-9)
  }
})

test_that("Poisson models run in the Rust sampler and agree with AGQ", {
  skip_no_rust()
  old <- options(hlmsteps.cores = 1); on.exit(options(old))
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "cnt") |> outcome_distribution("poisson") |> level1("year") |> level2("intercept", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE)
  f <- run_model(bayesian(s, chains = 2, iter = 600, warmup = 300, engine = "rust", seed = 4))
  expect_equal(f$engine, "rust"); expect_true(all(f$accept[, "fixed"] > 0.8)); expect_true(all(f$accept[, "level2"] > 0.8))
  z <- (coef(f) - c(0.68878, -0.00439, 0.30713)) / f$summary$sd[1:3]
  expect_lt(max(abs(z)), 1)
  options(hlmsteps.cores = 2); f2 <- run_model(bayesian(s, chains = 2, iter = 600, warmup = 300, engine = "rust", seed = 4))
  expect_identical(f2$draws, f$draws)
})

test_that("the logit scale move leaves the posterior in place and speeds up mixing", {
  skip_no_rust()
  old <- options(hlmsteps.cores = 1); on.exit(options(old))
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  s <- hlm_model(hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id"), "hiach") |> outcome_distribution("bernoulli") |>
    level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  options(hlmsteps.scale_move = FALSE); a <- run_model(bayesian(s, chains = 2, iter = 1500, warmup = 300, engine = "rust", seed = 5))
  options(hlmsteps.scale_move = TRUE); b <- run_model(bayesian(s, chains = 2, iter = 1500, warmup = 300, engine = "rust", seed = 5))
  se <- sqrt(a$summary$sd^2 / a$summary$ess + b$summary$sd^2 / b$summary$ess)
  expect_lt(max(abs(a$summary$mean - b$summary$mean) / se), 4)
  expect_false(identical(a$draws, b$draws))
})

test_that("the level-3 residual kernel stays accurate with a nearly singular T3", {
  # (the Woodbury form through T3^-1 lost every digit here: a PQL Poisson fit on EG with
  # YEAR random at level 3 only, correlation -0.999, found Dec 3, 2026)
  skip_if_not(hlm_backend() == "rust")
  x <- function(f) system.file("extdata", f, package = "hlmsteps")
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s <- hlm_model(eg, "math") |> level1("year", "group") |> level2("intercept", random = TRUE) |> level2("year") |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept", random = TRUE) |> estimation("ML")
  f <- run_model(s)
  f$tau3[] <- c(0.0323126, -0.00805528, -0.00805528, 0.00200812)
  a <- residuals3(f)$level3
  old <- options(hlmsteps.backend = "r"); on.exit(options(old))
  b <- residuals3(f)$level3
  expect_equal(a$EB00, b$EB00, tolerance = 1e-8)
  expect_equal(a$EB10, b$EB10, tolerance = 1e-8)
  expect_equal(a$PV30000, b$PV30000, tolerance = 1e-8)
})
