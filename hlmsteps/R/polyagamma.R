# Polya-Gamma random variables (Polson, Scott & Windle, 2013, JASA 108:1339-1349).
# If omega ~ PG(b, c), then for a logistic likelihood
#   (e^eta)^y / (1 + e^eta)^n = 2^-n e^{kappa eta} E[exp(-omega eta^2 / 2)],  kappa = y - n/2,
# so given omega ~ PG(n, eta) the linear predictor has a Gaussian likelihood, and a
# logistic mixed model can be sampled by Gibbs with no Metropolis steps. PG(1, c) is
# drawn by Devroye's alternating-series rejection method as in the paper (and the
# BayesLogit package by Windle); here it is vectorized over all draws at once.
# PG(b, c) for integer b is the sum of b independent PG(1, c) draws.

.pg_trunc <- 0.64

.pg_acoef <- function(n, x) {
  t <- .pg_trunc
  ifelse(x > t, pi * (n + 0.5) * exp(-(n + 0.5)^2 * pi^2 * x / 2),
         (2 / pi / x)^1.5 * pi * (n + 0.5) * exp(-2 * (n + 0.5)^2 / x))
}

# probability of the truncated-exponential piece of the proposal, for each z = |c| / 2
.pg_mass_texp <- function(z) {
  t <- .pg_trunc; fz <- pi^2 / 8 + z^2 / 2
  b <- sqrt(1 / t) * (t * z - 1); a <- -sqrt(1 / t) * (t * z + 1)
  x0 <- log(fz) + fz * t
  xb <- x0 - z + stats::pnorm(b, log.p = TRUE); xa <- x0 + z + stats::pnorm(a, log.p = TRUE)
  1 / (1 + 4 / pi * (exp(xb) + exp(xa)))
}

# inverse-Gaussian(1/z, 1) truncated to (0, t), vectorized
.pg_rtigauss <- function(z) {
  t <- .pg_trunc; n <- length(z); x <- rep(t + 1, n); mu <- 1 / pmax(z, 1e-12)
  big <- mu > t
  # mu > t: proposals from the truncated 1/chi-square form, accepted with prob exp(-z^2 x / 2)
  todo <- which(big)
  while (length(todo)) {
    e1 <- stats::rexp(length(todo)); e2 <- stats::rexp(length(todo))
    ok <- e1^2 <= 2 * e2 / t
    xs <- t / (1 + t * e1)^2
    acc <- ok & stats::runif(length(todo)) <= exp(-0.5 * z[todo]^2 * xs)
    x[todo[acc]] <- xs[acc]; todo <- todo[!acc]
  }
  # mu <= t: inverse-Gaussian draws until one falls below t
  todo <- which(!big)
  while (length(todo)) {
    m <- mu[todo]; yy <- stats::rnorm(length(todo))^2
    xs <- m + 0.5 * m^2 * yy - 0.5 * m * sqrt(4 * m * yy + (m * yy)^2)
    flip <- stats::runif(length(todo)) > m / (m + xs); xs[flip] <- m[flip]^2 / xs[flip]
    ok <- xs < t
    x[todo[ok]] <- xs[ok]; todo <- todo[!ok]
  }
  x
}

# PG(1, c) for a vector c
.rpg1 <- function(c) {
  z <- abs(c) / 2; n <- length(z); out <- numeric(n); fz <- pi^2 / 8 + z^2 / 2
  pend <- seq_len(n)
  while (length(pend)) {
    zz <- z[pend]
    useexp <- stats::runif(length(pend)) < .pg_mass_texp(zz)
    x <- numeric(length(pend))
    x[useexp] <- .pg_trunc + stats::rexp(sum(useexp)) / fz[pend][useexp]
    if (any(!useexp)) x[!useexp] <- .pg_rtigauss(zz[!useexp])
    s <- .pg_acoef(0, x); u <- stats::runif(length(pend)) * s
    decided <- rep(FALSE, length(pend)); accept <- rep(FALSE, length(pend)); k <- 0
    while (!all(decided)) {
      k <- k + 1; a <- .pg_acoef(k, x); live <- !decided
      if (k %% 2 == 1) { s[live] <- s[live] - a[live]; hit <- live & u <= s; accept[hit] <- TRUE; decided[hit] <- TRUE }
      else { s[live] <- s[live] + a[live]; miss <- live & u > s; decided[miss] <- TRUE }
      if (k > 200) decided[] <- TRUE
    }
    out[pend[accept]] <- 0.25 * x[accept]; pend <- pend[!accept]
  }
  out
}

#' Polya-Gamma random draws
#'
#' Draws from the Polya-Gamma distribution PG(b, c) (Polson, Scott & Windle, 2013),
#' the latent variable that makes a logistic likelihood conditionally Gaussian; used
#' by the native sampler of [bayesian()] for Bernoulli and binomial outcomes.
#' @param b shape (positive integers; recycled).
#' @param c tilting parameter (recycled).
#' @return a vector of draws, with mean b tanh(c / 2) / (2 c). The draws use R's
#'   random number generator, so `set.seed()` makes them reproducible; the
#'   compiled (Rust) and pure-R versions (see [hlm_backend()]) draw from the same
#'   distribution but give different sequences.
#' @export
rpolyagamma <- function(b, c) {
  n <- max(length(b), length(c)); b <- rep_len(as.integer(round(b)), n); c <- rep_len(c, n)
  if (any(b < 1)) stop("b must be a positive integer")
  if (.use_rust()) return(.Call("wrap__rs_rpg", b, as.numeric(c), PACKAGE = "hlmsteps"))
  .rpolyagamma_r(b, c)
}
.rpolyagamma_r <- function(b, c) {
  out <- .rpg1(c)
  more <- which(b > 1)
  while (length(more)) { out[more] <- out[more] + .rpg1(c[more]); b[more] <- b[more] - 1L; more <- more[b[more] > 1] }
  out
}
