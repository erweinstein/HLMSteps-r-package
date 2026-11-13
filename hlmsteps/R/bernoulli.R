# Two-level Bernoulli (0/1 outcome) models with a logit link, estimated by
# full maximum likelihood with adaptive Gauss-Hermite quadrature (HLM's "AGQ"),
# or the first-order Laplace approximation (one quadrature point).

#' Choose the distribution of the level-1 outcome (step 2b)
#' @param spec model so far.
#' @param family "normal" (default), "bernoulli" (a 0/1 outcome, logit link),
#'   "binomial" (a count of successes out of `trials`, logit link), "poisson"
#'   (a count, log link), "multinomial" or "ordinal".
#' @param exposure for Poisson outcomes: optional level-1 variable with each
#'   case's exposure (variable exposure; its log is an offset).
#' @param trials for binomial outcomes: the level-1 variable with the number of trials.
#' @param categories for "multinomial" and "ordinal" outcomes: the number of
#'   categories (checked against the data). The outcome's values, in sorted
#'   order, become categories 0, 1, ..., M-1. Multinomial models use the last
#'   category as the reference; ordinal models are cumulative logits for
#'   Pr(R <= m) with thresholds, as in HLM. Both use the same level-1 and
#'   level-2 equations for every category and are estimated by PQL.
#' @export
outcome_distribution <- function(spec, family = c("normal", "bernoulli", "binomial", "poisson", "multinomial", "ordinal"),
                                 exposure = NULL, trials = NULL, categories = NULL) {
  family <- match.arg(family)
  if (family %in% c("multinomial", "ordinal")) {
    y <- spec$data$l1[[spec$outcome]]; k <- length(unique(y[!is.na(y)]))
    if (is.null(categories)) categories <- k
    if (categories != k) stop(sprintf("%s has %d distinct values, not %d", spec$outcome, k, categories))
    if (categories < 3) stop("use family = \"bernoulli\" for two categories")
    spec$settings$family <- family; spec$settings$categories <- categories
    spec$settings$method <- "PQL"; spec$settings$agq_points <- NULL
    return(spec)
  }
  y <- spec$data$l1[[spec$outcome]]
  if (family == "bernoulli" && !all(y[!is.na(y)] %in% c(0, 1))) stop("a Bernoulli outcome must be coded 0/1")
  if (family == "poisson" && any(y[!is.na(y)] < 0 | y[!is.na(y)] != round(y[!is.na(y)]))) stop("a Poisson outcome must be a count (0, 1, 2, ...)")
  if (!is.null(exposure) && !exposure %in% spec$data$l1vars) stop("exposure must be a level-1 variable")
  if (family == "binomial") {
    if (is.null(trials) || !trials %in% spec$data$l1vars) stop("give the level-1 variable with the number of trials: trials = ...")
    m <- spec$data$l1[[trials]]
    if (any(y > m, na.rm = TRUE) || any(y < 0, na.rm = TRUE)) stop("the outcome must be between 0 and the number of trials")
  }
  if (family != "normal") {
    if (inherits(spec, "hlm_spec_crossed")) {
      if (!family %in% c("bernoulli", "binomial", "poisson")) stop("cross-classified models: Bernoulli, binomial and Poisson outcomes only")
      if (!identical(spec$data$levels, "crossed")) stop("non-normal outcomes are implemented for two-way cross-classified (HCM2) models only")
    } else if (spec$levels != 2 && !family %in% c("bernoulli", "binomial", "poisson")) stop("not implemented for three-level models")
    spec$settings$method <- "PQL"; spec$settings$agq_points <- NULL
  } else spec$settings$method <- "REML"
  spec$settings$family <- family; spec$settings$exposure <- exposure; spec$settings$trials <- trials
  spec
}

# family functions: inverse link, variance function, log-likelihood (per case)
# (n = number of trials for binomial outcomes; 1 otherwise)
.family <- function(f) switch(f,
  bernoulli = list(mu = function(e, n = 1) stats::plogis(e), v = function(m, n = 1) m * (1 - m),
                   ll = function(y, e, n = 1) y * e - log1p(exp(e)), link = "logit"),
  binomial = list(mu = function(e, n = 1) n * stats::plogis(e), v = function(m, n = 1) m * (1 - m / n),
                  ll = function(y, e, n = 1) y * e - n * log1p(exp(e)) + lchoose(n, y), link = "logit"),
  poisson = list(mu = function(e, n = 1) exp(e), v = function(m, n = 1) m,
                 ll = function(y, e, n = 1) y * e - exp(e) - lgamma(y + 1), link = "log"))
.trials <- function(spec, b) {
  tr <- spec$settings$trials
  if (is.null(tr)) rep(1, length(b$y)) else spec$data$l1[[tr]][b$d$.row]
}
.offset <- function(spec, b) {
  ex <- spec$settings$exposure
  if (is.null(ex)) return(rep(0, length(b$y)))
  v <- spec$data$l1[[ex]][b$d$.row]
  if (any(v <= 0)) stop("exposure must be positive")
  log(v)
}

.gh <- function(n) {  # Gauss-Hermite nodes and weights (Golub-Welsch)
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}

# HLM's "Laplace-6" correction for one level-2 unit (Bernoulli outcomes): the
# log of 1 + E[T4] + E[T3^2/2] + E[T6] under the normal approximation to the
# posterior of the random effects, where Tk is the k-th order Taylor term of the
# log-likelihood around the mode. (Found by experiment: HLM's deviances and
# estimates are reproduced by these three terms; the other terms of the same
# order, such as E[T4^2/2] and E[T3 T5], are not in HLM's approximation.)
# With P = Z S Z' (S = posterior covariance), d = diag(P) and g_k the k-th
# derivative of the log-likelihood in the linear predictor:
#   E[T4] = sum(g4 d^2)/8;  E[T3^2/2] = (g3 d)' P (g3 d)/8 + sum(g3 g3' * P^3)/12;  E[T6] = sum(g6 d^3)/48
.laplace6 <- function(Z, S, m) {
  P <- Z %*% S %*% t(Z); d <- diag(P); v <- m * (1 - m)
  g3 <- -v * (1 - 2 * m); g4 <- -v * (1 - 6 * m + 6 * m^2); g6 <- -v * (1 - 30 * m + 150 * m^2 - 240 * m^3 + 120 * m^4)
  a <- g3 * d
  log1p(sum(g4 * d^2) / 8 + drop(crossprod(a, P %*% a)) / 8 + sum(tcrossprod(g3) * P^3) / 12 + sum(g6 * d^3) / 48)
}

.agq_loglik <- function(par, b, idx, p, q, nq, grid, diag_only, return_modes = FALSE, modes = NULL, fam = .family("bernoulli"), off = 0, nt = 1, lap6 = FALSE, per_unit = FALSE) {
  g <- par[seq_len(p)]; units <- numeric(length(idx))
  L <- .theta_to_L(par[-seq_len(p)], q, diag_only)
  Tm <- tcrossprod(L) + diag(1e-10, q)
  Ti <- tryCatch(solve(Tm), error = function(e) NULL); if (is.null(Ti)) return(-1e100)
  ldT <- determinant(Tm)$modulus[1]
  eta0 <- drop(b$X %*% g) + off; y <- b$y
  ll <- 0; newmodes <- vector("list", length(idx))
  for (j in seq_along(idx)) {
    i <- idx[[j]]; Z <- b$Z2[i, , drop = FALSE]; yj <- y[i]; e0 <- eta0[i]; nj <- if (length(nt) > 1) nt[i] else 1
    u <- if (is.null(modes)) rep(0, q) else modes[[j]]
    for (it in 1:50) {
      pr <- fam$mu(e0 + drop(Z %*% u), nj)
      grad <- crossprod(Z, yj - pr) - Ti %*% u
      H <- crossprod(Z, Z * fam$v(pr, nj)) + Ti
      step <- solve(H, grad); u <- u + drop(step)
      if (max(abs(step)) < 1e-10) break
    }
    pr <- fam$mu(e0 + drop(Z %*% u), nj)
    H <- crossprod(Z, Z * fam$v(pr, nj)) + Ti
    C <- t(chol(solve(H)))
    U <- sweep(sqrt(2) * grid$x %*% t(C), 2, u, "+")       # nodes x q
    E <- e0 + Z %*% t(U)                                     # n_j x nodes
    lj <- colSums(fam$ll(yj, E, nj)) - 0.5 * rowSums((U %*% Ti) * U)
    a <- log(grid$w) + rowSums(grid$x^2) + lj
    m <- max(a)
    ll <- ll + m + log(sum(exp(a - m))) + q / 2 * log(2) + sum(log(diag(C))) - q / 2 * log(2 * pi) - ldT / 2
    lj6 <- m + log(sum(exp(a - m))) + q / 2 * log(2) + sum(log(diag(C))) - q / 2 * log(2 * pi) - ldT / 2
    if (lap6) { l6 <- .laplace6(Z, tcrossprod(C), pr); ll <- ll + l6; lj6 <- lj6 + l6 }
    if (per_unit) units[j] <- lj6
    newmodes[[j]] <- u
  }
  if (per_unit) return(units)
  if (return_modes) attr(ll, "modes") <- newmodes
  ll
}

.run_bernoulli <- function(spec) {
  if (spec$settings$method == "PQL") return(.run_pql(spec))
  if (spec$levels == 3) {
    if (spec$settings$method == "AGQ") return(.run_agq3(spec, .build(spec)))
    stop("three-level non-normal models can be estimated by PQL (HLM3's default) or AGQ; the Laplace methods are for two-level models")
  }
  b <- .build(spec); diag_only <- spec$settings$tau == "diagonal"
  q <- ncol(b$Z2); p <- ncol(b$X)
  if (q == 0) stop("the model has no random effects")
  lap6 <- spec$settings$method == "Laplace6"
  if (lap6 && spec$settings$family != "bernoulli") stop("HLM's Laplace-6 approximation is for Bernoulli outcomes only")
  nq <- if (spec$settings$method %in% c("Laplace", "Laplace6")) 1 else if (!is.null(spec$settings$agq_points)) spec$settings$agq_points else c(15, 9, 5, 3)[min(q, 4)]
  spec$settings$agq_points <- nq
  gh <- .gh(nq)
  grid <- list(x = as.matrix(expand.grid(rep(list(gh$x), q))), w = apply(as.matrix(expand.grid(rep(list(gh$w), q))), 1, prod))
  if (nq == 1) grid <- list(x = matrix(0, 1, q), w = sqrt(pi)^q)
  idx <- split(seq_along(b$y), b$g2)
  fam <- .family(spec$settings$family); off <- .offset(spec, b); nt <- .trials(spec, b)
  g0 <- .glm_start(b, fam, off, nt)
  th0 <- .start_theta(list(Z2 = b$Z2, Z3 = matrix(0, length(b$y), 0)), NULL, diag_only)
  f <- function(par) -.agq_loglik(par, b, idx, p, q, nq, grid, diag_only, fam = fam, off = off, nt = nt, lap6 = lap6)
  r <- nlminb(c(g0, th0), f, control = list(rel.tol = 1e-12, eval.max = 3000, iter.max = 1000))
  r2 <- optim(r$par, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  conv <- r$convergence == 0 || r2$convergence == 0
  if (r2$value < r$objective) r$par <- r2$par
  par <- r$par
  H <- stats::optimHess(par, f)
  Vall <- solve(H)
  g <- stats::setNames(par[seq_len(p)], colnames(b$X))
  L <- .theta_to_L(par[-seq_len(p)], q, diag_only); Tm <- tcrossprod(L)
  dimnames(Tm) <- list(colnames(b$Z2), colnames(b$Z2))
  se_tau <- NULL
  if (lap6) {
    # HLM's Laplace-6 standard errors: the inverse of the outer product of the
    # units' scores (BHHH), for the fixed effects and the tau elements
    lu <- function(pp) .agq_loglik(pp, b, idx, p, q, nq, grid, diag_only, fam = fam, off = off, nt = nt, lap6 = TRUE, per_unit = TRUE)
    h <- 1e-5 * pmax(1, abs(par))
    S <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (lu(par + e) - lu(par - e)) / (2 * h[k]) }, numeric(length(idx)))
    vech <- function(pp) { Tt <- tcrossprod(.theta_to_L(pp[-seq_len(p)], q, diag_only)); if (diag_only) diag(Tt) else Tt[lower.tri(Tt, TRUE)] }
    Jt <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (vech(par + e) - vech(par - e)) / (2 * h[k]) }, numeric(length(vech(par))))
    Jt <- matrix(Jt, ncol = length(par))
    Jf <- rbind(cbind(diag(p), matrix(0, p, length(par) - p)), Jt)
    Vall <- Jf %*% solve(crossprod(S)) %*% t(Jf)
    vt <- diag(Vall)[-seq_len(p)]; St <- matrix(0, q, q)
    if (diag_only) diag(St) <- sqrt(vt) else { St[lower.tri(St, TRUE)] <- sqrt(vt); St[upper.tri(St)] <- t(St)[upper.tri(St)] }
    se_tau <- list(sigma2 = NA, tau2 = St)
  }
  V <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(V) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = Tm,
              tau3 = matrix(0, 0, 0), deviance = -2 * -f(par), n = length(b$y), J = length(idx), K = NA,
              method = spec$settings$method, converged = conv, settings = spec$settings, family = spec$settings$family,
              npar = p + (if (diag_only) q else q * (q + 1) / 2), quad_points = nq)
  fit$df <- .fixed_df(fit)
  fit$unit_ols <- NULL
  fit$se_tau <- se_tau
  class(fit) <- "hlm_fit"
  fit
}

# PQL (HLM's default for Bernoulli outcomes): repeatedly fit a linear mixed
# model to the working variate z = eta + (y - mu)/(mu(1 - mu)) with level-1
# variances 1/(mu(1 - mu)), by full ML, updating eta with the empirical Bayes
# estimates, until the estimates stop changing. Then the population-average
# model, by HLM's one-step rule (see below).
.run_pql <- function(spec) {
  b <- .build(spec); diag_only <- spec$settings$tau == "diagonal"
  three <- !is.null(b$g3)
  q2 <- ncol(b$Z2); q3 <- ncol(b$Z3); p <- ncol(b$X); J <- max(b$g2)
  if (q2 + q3 == 0) stop("the model has no random effects")
  fam <- .family(spec$settings$family); off <- .offset(spec, b); nt <- .trials(spec, b)
  g <- .glm_start(b, fam, off, nt)
  n2 <- .ntheta(q2, diag_only); n3 <- .ntheta(q3, diag_only)
  th <- .start_theta(b, NULL, diag_only)
  tops <- split(seq_along(b$y), if (three) b$g3 else b$g2)
  rand_part <- rep(0, length(b$y))
  for (it in 1:200) {
    eta <- drop(b$X %*% g) + off + rand_part
    mu <- fam$mu(eta, nt); w <- fam$v(mu, nt); z <- eta - off + (b$y - mu) / w; sw <- sqrt(w)
    bb <- list(X = b$X * sw, Z2 = b$Z2 * sw, Z3 = b$Z3 * sw, y = z * sw, g2 = b$g2, g3 = b$g3)
    pr <- .prep(bb)
    dev <- function(th) {
      L2 <- .theta_to_L(th[seq_len(n2)], q2, diag_only); L3 <- .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only)
      f <- tryCatch(.profile(pr, L2, L3), error = function(e) NULL); if (is.null(f)) return(1e100)
      R <- tryCatch(chol(f$XMX), error = function(e) NULL); if (is.null(R)) return(1e100)
      gg <- backsolve(R, backsolve(R, f$XMy, transpose = TRUE))
      f$ld + f$yMy - sum(gg * f$XMy)
    }
    th <- nlminb(th, dev, control = list(rel.tol = 1e-12))$par
    L2 <- .theta_to_L(th[seq_len(n2)], q2, diag_only); L3 <- .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only)
    f <- .profile(pr, L2, L3, per_top = TRUE); R <- chol(f$XMX)
    gnew <- drop(backsolve(R, backsolve(R, f$XMy, transpose = TRUE)))
    T2 <- tcrossprod(L2); T3 <- tcrossprod(L3)
    # empirical Bayes estimates of the random effects, on the working scale
    e <- z - drop(b$X %*% gnew); rp <- numeric(length(z))
    for (i in tops) {
      n <- length(i); Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]
      same <- if (three) outer(b$g2[i], b$g2[i], "==") else matrix(TRUE, n, n)
      V <- diag(1 / w[i], n) + (Z2 %*% T2 %*% t(Z2)) * same + (if (q3) Z3 %*% T3 %*% t(Z3) else 0)
      Ve <- solve(V, e[i])
      part <- if (q2) ((Z2 %*% T2 %*% t(Z2)) * same) %*% Ve else 0
      if (q3) part <- part + Z3 %*% T3 %*% t(Z3) %*% Ve
      rp[i] <- part
    }
    ch <- max(abs(gnew - g)); g <- gnew; rand_part <- rp
    if (it > 1 && ch < 1e-10) break
  }
  XMXi <- chol2inv(R)
  meat <- Reduce(`+`, lapply(f$tops, function(t) tcrossprod(t$XMy - t$XMX %*% g)))
  names(g) <- colnames(b$X)
  dimnames(T2) <- list(colnames(b$Z2), colnames(b$Z2)); dimnames(T3) <- list(colnames(b$Z3), colnames(b$Z3))
  V <- XMXi; Vr <- XMXi %*% meat %*% XMXi; dimnames(V) <- dimnames(Vr) <- list(names(g), names(g))
  # Population-average model, as HLM computes it (found in hlm2.exe and hlm3.exe):
  # one Fisher-scoring step from the unit-specific estimates. The linear predictor
  # is moved to the marginal scale -- logit: x'g * (1 + c^2 z'Tz)^(-q/2), with
  # c^2 = (16 sqrt(3) / (15 pi))^2 (Zeger, Liang & Albert, 1988), z'Tz the variance
  # of the case's random part (both levels) and q the number of level-2 random
  # effects; log: x'g + z'Tz / 2 -- and the working variate
  # z = eta + (y - mu)/v(mu) is regressed on X by GLS with V = diag(1/v(mu)) + Z T Z'.
  pa_exp <- -q2 / 2
  c2 <- (16 * sqrt(3) / (15 * pi))^2
  A <- 0; sv <- 0; parts <- vector("list", length(tops))
  for (k in seq_along(tops)) {
    i <- tops[[k]]; n <- length(i); X <- b$X[i, , drop = FALSE]; Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]
    same <- if (three) outer(b$g2[i], b$g2[i], "==") else matrix(TRUE, n, n)
    G <- (Z2 %*% T2 %*% t(Z2)) * same + (if (q3) Z3 %*% T3 %*% t(Z3) else 0)
    zTz <- diag(G)
    eta <- drop(X %*% g)
    eta <- if (fam$link == "log") eta + off[i] + zTz / 2 else eta * (1 + c2 * zTz)^pa_exp + off[i]
    m <- fam$mu(eta, nt[i]); a <- fam$v(m, nt[i]); zz <- eta - off[i] + (b$y[i] - m) / a
    Vi <- solve(diag(1 / a, n) + G)
    A <- A + t(X) %*% Vi %*% X; sv <- sv + t(X) %*% Vi %*% zz
    parts[[k]] <- list(X = X, Vi = Vi, z = zz)
  }
  Ai <- solve(A); beta <- drop(Ai %*% sv)
  M <- Reduce(`+`, lapply(parts, function(pp) { u <- t(pp$X) %*% pp$Vi %*% (pp$z - pp$X %*% beta); tcrossprod(u) }))
  pa <- list(gamma = stats::setNames(beta, names(g)), vcov = Ai, vcov_robust = Ai %*% M %*% Ai)
  dimnames(pa$vcov) <- dimnames(pa$vcov_robust) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = Vr, sigma2 = NA, tau2 = T2,
              tau3 = T3, deviance = NA, n = length(b$y), J = J, K = if (three) max(b$g3) else NA,
              method = "PQL", converged = it < 200, family = spec$settings$family, settings = spec$settings,
              npar = NA, iterations = it, population_average = pa)
  fit$df <- .fixed_df(fit)
  eta <- drop(b$X %*% g) + off + rand_part; mu <- fam$mu(eta, nt); w <- fam$v(mu, nt)
  if (q2) fit$unit_ols <- tryCatch(.pql_unit_ols(fit, eta - off + (b$y - mu) / w, w), error = function(e) NULL)
  fit$random_part <- rand_part
  class(fit) <- "hlm_fit"
  fit
}

.glm_start <- function(b, fam, off, nt) {
  if (fam$link == "log") return(stats::glm.fit(b$X, b$y, offset = off, family = stats::poisson())$coefficients)
  stats::glm.fit(b$X, b$y / nt, weights = nt, offset = off, family = stats::binomial())$coefficients
}
