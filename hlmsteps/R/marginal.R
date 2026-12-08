# Population-average (marginalized) coefficients from full-ML fits of two-level models with
# Bernoulli, binomial, Poisson, negative binomial and zero-inflated outcomes (Hedeker, du Toit,
# Demirtas & Gibbons, 2018): each case's mean over the random effects' distribution N(0, T) by
# Gauss-Hermite quadrature (with a zero-inflated outcome, the mean of the count, (1 - pi) mu),
# the link of those means (less any offset) regressed on the predictors by least squares, and
# delta-method standard errors from the fit's covariance matrix of its parameters. HLM gives a
# population-average model with PQL only; GLMMadaptive's marginal_coefs() is the same
# calculation by Monte Carlo. The app's built-in engine (src/native/marginal.rs) is its twin.

# quadrature points per random effect (a product rule)
.marg_points <- function(q) c(20, 12, 8, 6, 5)[min(q, 5)]

# the marginalized coefficients at fixed effects `fixed` and covariance matrix `Tm`; d holds the
# design: X, off, Z (the count model's random columns, Tm's first ncol(Z) rows), W and zr (the
# zero model's predictors and whether its random intercept is Tm's last row), the coefficient
# indices ix and iz in `fixed`, the family's logit or log link, and the points per effect
.marg_coef <- function(fixed, Tm, d) {
  q <- nrow(Tm); gh <- .gh(d$points)
  xi <- as.matrix(expand.grid(rep(list(gh$x * sqrt(2)), q)))
  w <- apply(as.matrix(expand.grid(rep(list(gh$w / sqrt(pi)), q))), 1, prod)
  e <- eigen(Tm, symmetric = TRUE)
  S <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), q)
  U <- xi %*% t(S)
  n <- nrow(d$X); qz <- ncol(d$Z)
  E <- drop(d$X %*% fixed[d$ix]) + d$off
  E <- if (qz) E + d$Z %*% t(U[, seq_len(qz), drop = FALSE]) else matrix(E, n, length(w))
  mu <- if (d$logit) stats::plogis(E) else exp(E)
  if (!is.null(d$W)) {
    Ez <- matrix(drop(d$W %*% fixed[d$iz]), n, length(w))
    if (isTRUE(d$zr)) Ez <- Ez + rep(U[, q], each = n)
    mu <- mu * stats::plogis(-Ez)
  }
  m <- drop(mu %*% w)
  y <- if (d$logit) stats::qlogis(m) else log(m) - d$off
  drop(solve(crossprod(d$X), crossprod(d$X, y)))
}

# the population-average model of a fit: unpack(par) gives list(fixed, T) for the fit's
# parameter vector par, whose covariance matrix is V
.marginalize <- function(d, par, V, unpack) {
  f <- function(a) { u <- unpack(a); .marg_coef(u$fixed, u$T, d) }
  g <- f(par)
  h <- 1e-5 * pmax(1, abs(par))
  J <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (f(par + e) - f(par - e)) / (2 * h[k]) }, numeric(length(g)))
  J <- matrix(J, length(g))
  Vg <- J %*% V %*% t(J)
  nm <- colnames(d$X); names(g) <- nm; dimnames(Vg) <- list(nm, nm)
  list(gamma = g, vcov = Vg, vcov_robust = NULL, marginal = TRUE, points = d$points)
}

# the design for a two-level fit: b is its .build(), fam its family
.marg_design <- function(spec, b, fam, q) {
  list(X = b$X, off = .offset(spec, b), Z = b$Z2, logit = fam %in% c("bernoulli", "binomial"), ix = seq_len(ncol(b$X)),
       points = .marg_points(q))
}
