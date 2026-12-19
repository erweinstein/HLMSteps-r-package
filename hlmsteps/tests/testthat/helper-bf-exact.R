# The exact Bayes factor for fixed effects of a two-level linear model with a random intercept,
# under the Gibbs sampler's default priors (gamma ~ N(0, g^2), sigma flat, the intercept's SD
# flat), for checking the Savage-Dickey estimates (bayes_factors(), bayes_factors_joint()).
# H1: gamma_test ~ N(0, s^2) independently; H0: gamma_test = 0. Each model's marginal likelihood
# integrates gamma in closed form and (log sigma^2, log tau) by nested adaptive quadrature; the
# flat priors' constants are the same under both models and cancel.
# y: outcome; X: the fixed effects' design (n x p); grp: level-2 units 1..J.
.bf_exact_ri <- function(y, X, grp, test, s, g = 1000, rel.tol = 1e-10) {
  n <- length(y); J <- max(grp); nj <- tabulate(grp, J)
  # within-unit cross-products and the units' means (no cancellation when n_j tau >> sigma^2)
  xb <- rowsum(X, grp, reorder = TRUE) / nj; yb <- as.numeric(rowsum(y, grp, reorder = TRUE)) / nj
  Xw <- X - xb[grp, , drop = FALSE]; yw <- y - yb[grp]
  W <- crossprod(Xw); Wy <- drop(crossprod(Xw, yw)); Wyy <- sum(yw^2)
  # log p(y | sigma^2, tau) with gamma integrated (columns cols, prior variances G), plus the
  # log priors and the Jacobian of the log scale: p(sigma^2) ~ sigma^-1, p(tau) ~ tau^-1/2.
  # V_j^-1 = (I - a_j 11')/sigma^2 with a_j = tau / (sigma^2 + n_j tau), so between units the
  # weight is n_j (1 - n_j a_j) = n_j sigma^2 / (sigma^2 + n_j tau).
  lf <- function(ls2, lt, cols, G) {
    s2 <- exp(ls2); ta <- exp(lt); w <- nj * s2 / (s2 + nj * ta)
    xc <- xb[, cols, drop = FALSE]
    A <- (W[cols, cols, drop = FALSE] + crossprod(xc * sqrt(w))) / s2
    b <- (Wy[cols] + colSums(xc * (w * yb))) / s2
    cc <- (Wyy + sum(w * yb^2)) / s2
    L <- chol(A + diag(1 / G, length(cols)))
    z <- backsolve(L, b, transpose = TRUE)
    -0.5 * (n * log(2 * pi) + n * ls2 + sum(log1p(nj * ta / s2)) + sum(log(G)) + 2 * sum(log(diag(L))) + cc - sum(z^2)) +
      0.5 * ls2 + 0.5 * lt
  }
  logml <- function(cols, G) {
    lv <- log(stats::var(y))
    o <- stats::optim(c(lv - log(2), lv - log(4)), function(v) -lf(v[1], v[2], cols, G), method = "L-BFGS-B",
                      lower = c(lv - 15, lv - 30), upper = c(lv + 3, lv + 3), hessian = TRUE, control = list(factr = 10))
    m <- o$par; ref <- -o$value
    sdv <- sqrt(pmax(diag(solve(o$hessian)), 1e-4))
    inner <- function(lt) vapply(lt, function(l) stats::integrate(function(u) vapply(u, function(ui) exp(lf(ui, l, cols, G) - ref), 1),
                                                                    m[1] - 14 * sdv[1], m[1] + 14 * sdv[1], rel.tol = rel.tol, subdivisions = 500L)$value, 1)
    # tau's posterior has a long left tail on the log scale (the integrand falls as tau^1/2)
    v <- stats::integrate(inner, m[2] - max(90, 14 * sdv[2]), m[2] + 14 * sdv[2], rel.tol = rel.tol, subdivisions = 500L)$value
    ref + log(v)
  }
  p <- ncol(X)
  G1 <- rep(g^2, p); G1[test] <- s^2
  keep <- setdiff(seq_len(p), test)
  logml(seq_len(p), G1) - logml(keep, rep(g^2, length(keep)))
}
