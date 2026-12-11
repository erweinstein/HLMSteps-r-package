# Slow (checked against HLM runs); run with NOT_CRAN=true or devtools::test().
skip_on_cran()

x <- function(f) system.file("extdata", f, package = "hlmsteps")
ns <- asNamespace("hlmsteps")
# evaluate an expression with each backend
both <- function(expr) {
  old <- options(hlmsteps.backend = "r"); on.exit(options(old))
  a <- eval.parent(substitute(expr))
  options(hlmsteps.backend = "rust")
  b <- eval.parent(substitute(expr))
  list(r = a, rust = b)
}
skip_no_rust <- function() skip_if_not(ns$.rust_available(), "the package was built without its Rust core")

test_that("hlm_backend() reports the backend, and options(hlmsteps.backend = 'r') selects the R code", {
  expect_output(b <- hlm_backend(), "hlmsteps backend")
  old <- options(hlmsteps.backend = "r"); on.exit(options(old))
  expect_false(ns$.use_rust()); expect_equal(hlm_backend(), "r") |> expect_output()
})

test_that("two-level AGQ, Laplace and Laplace-6 likelihoods agree across backends, unit by unit", {
  skip_no_rust()
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> level2("ses", random = TRUE)
  b <- ns$.build(s); q <- 2; p <- 2; idx <- split(seq_along(b$y), b$g2); fam <- ns$.family("bernoulli")
  par <- c(-0.45, 0.7, 0.6, 0.1, 0.2)
  for (nq in c(1, 7)) {
    gh <- ns$.gh(nq)
    grid <- if (nq == 1) list(x = matrix(0, 1, q), w = sqrt(pi)^q) else
      list(x = as.matrix(expand.grid(gh$x, gh$x)), w = apply(as.matrix(expand.grid(gh$w, gh$w)), 1, prod))
    for (l6 in c(FALSE, nq == 1)) {
      r <- both(ns$.agq_loglik(par, b, idx, p, q, nq, grid, FALSE, fam = fam, off = 0, nt = rep(1, length(b$y)), lap6 = l6, per_unit = TRUE))
      expect_lt(max(abs(r$r - r$rust)), 1e-9)
    }
  }
  # Poisson and binomial families
  for (fm in c("poisson", "binomial")) {
    fam <- ns$.family(fm); nt <- rep(3, length(b$y)); yy <- b; yy$y <- if (fm == "poisson") rpois(length(b$y), 2) else rbinom(length(b$y), 3, 0.4)
    gh <- ns$.gh(5); grid <- list(x = as.matrix(expand.grid(gh$x, gh$x)), w = apply(as.matrix(expand.grid(gh$w, gh$w)), 1, prod))
    r <- both(ns$.agq_loglik(c(0.2, 0.1, 0.5, 0, 0.2), yy, idx, p, q, 5, grid, FALSE, fam = fam, off = 0, nt = nt, per_unit = TRUE))
    expect_lt(max(abs(r$r - r$rust)), 1e-9)
  }
})

test_that("the Laplace-6 fit is the same with either backend", {
  skip_no_rust()
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15)
  d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses") |> estimation(method = "Laplace6", compat = TRUE)
  r <- both(run_model(s))
  expect_lt(max(abs(coef(r$r) - coef(r$rust))), 1e-5)
  expect_lt(max(abs(sqrt(diag(vcov(r$r))) - sqrt(diag(vcov(r$rust))))), 1e-6)
  expect_lt(abs(deviance(r$r) - deviance(r$rust)), 1e-6)
})

test_that("three-level AGQ likelihoods agree across backends, school by school", {
  skip_no_rust()
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  prep <- function(s) {
    b <- ns$.build(s); o <- order(b$g3, b$g2); bs <- b
    bs$y <- b$y[o]; bs$X <- b$X[o, , drop = FALSE]; bs$Z2 <- b$Z2[o, , drop = FALSE]; bs$Z3 <- b$Z3[o, , drop = FALSE]
    bs$g2 <- match(b$g2[o], unique(b$g2[o])); bs$g3 <- match(b$g3[o], unique(b$g3[o]))
    bs$G2 <- ns$.grp(bs$g2); bs$G3 <- ns$.grp(bs$g3); bs$S2 <- ns$.grp(bs$g3[!duplicated(bs$g2)]); bs
  }
  grid <- function(g, q) list(x = as.matrix(expand.grid(rep(list(g$x), q))), w = apply(as.matrix(expand.grid(rep(list(g$w), q))), 1, prod))
  fam <- ns$.family("bernoulli")
  s <- hlm_model(eg, "hi") |> outcome_distribution("bernoulli") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", random = TRUE) |> level3("year", "intercept", random = TRUE)
  bs <- prep(s); nt <- rep(1, length(bs$y))
  par <- c(-2.7, 2.5, 3.1, 0.5, 1, 1, 0.3, 0.6)   # near the estimates
  r <- both(ns$.agq3_loglik(par, bs, 2, 2, 2, grid(ns$.gh(5), 2), grid(ns$.gh(4), 2), FALSE, fam, 0, nt, per_unit = TRUE))
  expect_lt(max(abs(r$r - r$rust)), 1e-8)
})

test_that("Rust Polya-Gamma draws have the right mean and variance, and follow set.seed()", {
  skip_no_rust()
  old <- options(hlmsteps.backend = "rust"); on.exit(options(old))
  m1 <- function(b, c) ifelse(c == 0, b / 4, b / (2 * c) * tanh(c / 2))
  v1 <- function(b, c) ifelse(c == 0, b / 24, b / (4 * c^3) * (sinh(c) - c) / cosh(c / 2)^2)
  n <- 4e4
  for (cc in c(0, 1.5, 8)) for (b in c(1, 2)) {
    set.seed(7); z <- rpolyagamma(b, rep(cc, n))
    expect_lt(abs(mean(z) - m1(b, cc)) / sqrt(v1(b, cc) / n), 4.5)
    expect_lt(abs(var(z) / v1(b, cc) - 1), 0.06)
  }
  set.seed(3); a <- rpolyagamma(1, 1:4); set.seed(3); expect_identical(rpolyagamma(1, 1:4), a)
})

test_that("the Rust joint draw has the right conditional mean and covariance", {
  skip_no_rust()
  set.seed(1); N <- 40; p <- 2; J <- 5
  g <- rep(1:J, each = 8); X <- cbind(1, rnorm(N))
  C <- cbind(Matrix::Matrix(X, sparse = TRUE), Matrix::sparseMatrix(i = 1:N, j = g, x = 1, dims = c(N, J)))
  tr <- Matrix::mat2triplet(C, uniqT = TRUE)
  gst <- .Call("wrap__rs_gibbs_setup", as.integer(N), ncol(C), as.integer(tr$i - 1L), as.integer(tr$j - 1L), as.numeric(tr$x),
               as.integer(p), 1L, as.integer(J), 0L, 0L, rep(0.01, p), PACKAGE = "hlmsteps")
  w <- runif(N, 0.5, 2); wr <- rnorm(N); t2i <- 1 / 0.7
  Q <- as.matrix(Matrix::t(C) %*% Matrix::Diagonal(x = w) %*% C) + diag(c(rep(0.01, p), rep(t2i, J)))
  mu <- solve(Q, as.numeric(Matrix::t(C) %*% wr)); S <- solve(Q)
  D <- replicate(6000, .Call("wrap__rs_gibbs_draw", gst, w, wr, t2i, numeric(0), PACKAGE = "hlmsteps")$theta)
  expect_lt(max(abs(rowMeans(D) - mu) / sqrt(diag(S) / ncol(D))), 4.5)
  expect_lt(max(abs(cov(t(D)) - S) / sqrt(outer(diag(S), diag(S)))), 0.08)
})

test_that("the Gibbs sampler gives the same posterior with either backend", {
  skip_no_rust(); skip_on_cran()
  h1 <- read.csv(x("hsb1.csv")); h1$hiach <- as.numeric(h1$mathach >= 15); d <- hlm_data(h1, read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "hiach") |> outcome_distribution("bernoulli") |> level1("ses", "group") |> level2("intercept", "sector", random = TRUE)
  r <- both(run_model(bayesian(s, chains = 2, iter = 500, warmup = 200, seed = 3, engine = "gibbs")))
  sdp <- r$r$summary$sd[seq_along(coef(r$r))]
  expect_lt(max(abs(coef(r$r) - coef(r$rust)) / sdp), 0.35)
  expect_lt(abs(log(r$r$tau2[1, 1] / r$rust$tau2[1, 1])), 0.2)
  expect_lt(max(abs(coef(r$rust) - c(-0.785285, 0.7430282, 0.6362018))), 0.06)   # AGQ estimates
})

test_that("unit regressions, chi-squares and residual files agree across backends", {
  skip_no_rust()
  d <- hlm_data(read.csv(x("hsb1.csv")), read.csv(x("hsb2.csv")), id2 = "id")
  s <- hlm_model(d, "mathach") |> level1(c("female", "ses"), "group") |> level2("intercept", c("sector", "meanses"), c("none", "grand")) |>
    level2("female", random = TRUE) |> level2("ses", "sector", random = TRUE)
  # (one fit for both: since Dec 11, 2026 the fit itself runs in Rust too, and its estimates
  # agree only to the optimizer's tolerance; the per-unit loops are compared at the same estimates)
  f <- withr::with_options(list(hlmsteps.backend = "r"), run_model(s))
  r <- both(list(u = .unit_ols(f), res = residuals(f)))
  for (k in c("beta", "Vdiag", "ssr", "reliability", "chisq")) expect_equal(r$r$u[[k]], r$rust$u[[k]], tolerance = 1e-10)
  expect_identical(r$r$u$suff, r$rust$u$suff)
  expect_equal(r$r$res, r$rust$res, tolerance = 1e-9)
  eg <- hlm_data(read.csv(x("eg1.csv.gz")), read.csv(x("eg2.csv.gz")), read.csv(x("eg3.csv")), id2 = "childid", id3 = "schoolid")
  s3 <- hlm_model(eg, "math") |> level1("year") |> level2("intercept", random = TRUE) |> level2("year", random = TRUE) |>
    level3("intercept", "intercept", "lowinc", "grand", random = TRUE) |> level3("year", "intercept", random = TRUE)
  f <- withr::with_options(list(hlmsteps.backend = "r"), run_model(s3))
  r <- both(list(u = .unit_ols3(f), res = residuals3(f)))
  for (k in c("chisq2", "reliability2", "chisq3", "reliability3")) expect_equal(r$r$u[[k]], r$rust$u[[k]], tolerance = 1e-10)
  expect_equal(r$r$res, r$rust$res, tolerance = 1e-9)
})
