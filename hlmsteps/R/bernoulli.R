# Two-level Bernoulli (0/1 outcome) models with a logit link, estimated by
# full maximum likelihood with adaptive Gauss-Hermite quadrature (HLM's "AGQ"),
# or the first-order Laplace approximation (one quadrature point).

#' Choose the distribution of the level-1 outcome (step 2b)
#' @param spec model so far.
#' @param family "normal" (default), "bernoulli" (a 0/1 outcome, logit link),
#'   "binomial" (a count of successes out of `trials`, logit link), "poisson"
#'   (a count, log link), "multinomial", "ordinal", or (not in HLM) "negbin" (a count
#'   with variance mu + alpha mu^2, alpha estimated), "zip" (zero-inflated Poisson) or
#'   "zinb" (zero-inflated negative binomial), two-level models fitted by full ML with
#'   adaptive quadrature or the Laplace approximation at each unit's posterior mode, and
#'   two-way cross-classified and multiple-membership models by the sparse Laplace
#'   approximation (see
#'   [zero_inflation()] for the model of the excess zeros, [estimation()] for the methods).
#' @param exposure for Poisson outcomes: optional level-1 variable with each
#'   case's exposure (variable exposure; its log is an offset).
#' @param trials for binomial outcomes: the level-1 variable with the number of trials.
#' @param categories for "multinomial" and "ordinal" outcomes: the number of
#'   categories (checked against the data). The outcome's values, in sorted
#'   order, become categories 0, 1, ..., M-1. Multinomial models use the last
#'   category as the reference; ordinal models are cumulative logits for
#'   Pr(R <= m) with thresholds, as in HLM. Both use the same level-1 and
#'   level-2 equations for every category and are estimated by PQL, as in HLM,
#'   or (two-level models) by full ML: see [estimation()].
#' @param overdispersion TRUE for HLM's over-dispersion option (Bernoulli, binomial
#'   and Poisson, PQL): the level-1 variance is sigma^2 v(mu) with sigma^2 estimated
#'   instead of fixed at 1. HLM fits this whenever a command file lacks
#'   `FIXSIGMA2:1`; the dialogs leave it off unless the box is checked.
#' @export
outcome_distribution <- function(spec, family = c("normal", "bernoulli", "binomial", "poisson", "multinomial", "ordinal", "negbin", "zip", "zinb"),
                                 exposure = NULL, trials = NULL, categories = NULL, overdispersion = FALSE) {
  family <- match.arg(family)
  if (family %in% c("negbin", "zip", "zinb")) {
    # (Dec 6, 2026) counts with over-dispersion or excess zeros, by full ML (adaptive quadrature)
    if (inherits(spec, "hlm_spec_crossed") && !identical(spec$data$levels, "crossed"))
      stop("negative binomial and zero-inflated outcomes are available for two- and three-level and two-way cross-classified models, as yet")
    if (!inherits(spec, "hlm_spec_crossed") && !isTRUE(spec$levels %in% 2:3)) stop("negative binomial and zero-inflated outcomes are available for two- and three-level and two-way cross-classified models, as yet")
    y <- spec$data$l1[[spec$outcome]]
    if (any(y[!is.na(y)] < 0 | y[!is.na(y)] != round(y[!is.na(y)]))) stop("a count outcome must be a count (0, 1, 2, ...)")
    if (!is.null(exposure) && !exposure %in% spec$data$l1vars) stop("exposure must be a level-1 variable")
    spec$settings$family <- family; spec$settings$exposure <- exposure; spec$settings$trials <- NULL
    spec$settings$method <- if (identical(spec$levels, 3)) "Laplace" else "AGQ"; spec$settings$agq_points <- NULL; spec$settings$overdispersion <- NULL
    if (family == "negbin") spec$settings$zi <- NULL else if (is.null(spec$settings$zi)) spec$settings$zi <- list(predictors = character(0), random = FALSE)
    return(spec)
  }
  spec$settings$zi <- NULL
  if (family %in% c("multinomial", "ordinal")) {
    if (inherits(spec, "hlm_spec_crossed") && !identical(spec$data$levels, "crossed")) stop("ordinal and multinomial outcomes are available for two-way cross-classified (HCM2) models")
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
      if (!spec$data$levels %in% c("crossed", "hcm3", "hlmhcm")) stop("non-normal outcomes are not available for this kind of cross-classified model")
    } else if (spec$levels != 2 && !family %in% c("bernoulli", "binomial", "poisson")) stop("not implemented for three-level models")
    spec$settings$method <- "PQL"; spec$settings$agq_points <- NULL
  } else spec$settings$method <- if (.or(spec$levels, 2) >= 3) "ML" else "REML"   # HLM3 and HLM4 fit by full ML only
  spec$settings$family <- family; spec$settings$exposure <- exposure; spec$settings$trials <- trials
  if (isTRUE(overdispersion) && !family %in% c("bernoulli", "binomial", "poisson")) stop("over-dispersion applies to Bernoulli, binomial and Poisson outcomes")
  spec$settings$overdispersion <- if (isTRUE(overdispersion)) TRUE else NULL
  spec
}

# family functions: inverse link, variance function, log-likelihood (per case)
# (n = number of trials for binomial outcomes; 1 otherwise)
.family <- function(f) switch(f,
  bernoulli = list(mu = function(e, n = 1) stats::plogis(e), v = function(m, n = 1) m * (1 - m),
                   ll = function(y, e, n = 1) y * e - log1p(exp(e)), link = "logit", name = "bernoulli"),
  binomial = list(mu = function(e, n = 1) n * stats::plogis(e), v = function(m, n = 1) m * (1 - m / n),
                  ll = function(y, e, n = 1) y * e - n * log1p(exp(e)) + lchoose(n, y), link = "logit", name = "binomial"),
  poisson = list(mu = function(e, n = 1) exp(e), v = function(m, n = 1) m,
                 ll = function(y, e, n = 1) y * e - exp(e) - lgamma(y + 1), link = "log", name = "poisson"))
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

# Gauss-Hermite nodes and weights: the nodes from the Jacobi matrix's eigenvalues (Golub-Welsch),
# polished by Newton steps on the orthonormal Hermite polynomial p_n, and the weights as
# 1 / sum_k p_k(x)^2 (Christoffel numbers). Since Dec 23, 2026; the weights had been the
# eigenvectors' squared first components, which keep the small weights of the outer nodes only
# to an absolute accuracy: adaptive quadrature multiplies them by exp(x^2), so with many points
# (99, say) the app's engine gave nonsense deviances. (chan.rs's gauss_hermite())
.gh <- function(n) {
  if (n == 1) return(list(x = 0, w = sqrt(pi)))
  i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  x <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
  hp <- function(x) {
    pm <- 0 * x; pc <- rep(pi^-0.25, length(x)); S <- pc^2
    for (k in seq_len(n)) { pn <- sqrt(2 / k) * x * pc - sqrt((k - 1) / k) * pm; pm <- pc; pc <- pn; if (k < n) S <- S + pc^2 }
    list(pn = pc, pn1 = pm, S = S)
  }
  for (it in 1:2) { h <- hp(x); x <- x - h$pn / (sqrt(2 * n) * h$pn1) }
  list(x = x, w = 1 / hp(x)$S)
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
  if (!return_modes && is.null(modes) && .use_rust()) {
    out <- .agq_loglik_rs(par, b, idx, p, q, grid, diag_only, fam, off, nt, lap6, per_unit)
    if (!is.null(out)) return(out)
  }
  .agq_loglik_r(par, b, idx, p, q, nq, grid, diag_only, return_modes, modes, fam, off, nt, lap6, per_unit)
}

# Rust version (src/rust/src/agq.rs); NULL if a unit's factorization failed, so
# that the R version handles (and reports) it
.agq_loglik_rs <- function(par, b, idx, p, q, grid, diag_only, fam, off, nt, lap6, per_unit) {
  L <- .theta_to_L(par[-seq_len(p)], q, diag_only)
  Tm <- tcrossprod(L) + diag(1e-10, q)
  Ti <- tryCatch(solve(Tm), error = function(e) NULL); if (is.null(Ti)) return(-1e100)
  ldT <- determinant(Tm)$modulus[1]
  eta0 <- drop(b$X %*% par[seq_len(p)]) + rep_len(off, length(b$y))
  u <- .units0(idx); ntv <- as.numeric(rep_len(nt, length(b$y)))
  lj <- .Call("wrap__rs_agq2", eta0, as.numeric(b$y), ntv, .fam_const(fam, b$y, ntv), as.numeric(b$Z2), as.integer(q),
              u$ord, u$ptr, as.numeric(Ti), ldT, as.numeric(grid$x), as.numeric(grid$w), .fam_code(fam), isTRUE(lap6), .cores(), PACKAGE = "hlmsteps")
  if (!all(is.finite(lj))) return(NULL)
  if (per_unit) lj else sum(lj)
}

.agq_loglik_r <- function(par, b, idx, p, q, nq, grid, diag_only, return_modes = FALSE, modes = NULL, fam = .family("bernoulli"), off = 0, nt = 1, lap6 = FALSE, per_unit = FALSE) {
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
    fcur <- NULL; f_of <- function(u) sum(fam$ll(yj, e0 + drop(Z %*% u), nj)) - 0.5 * sum(u * (Ti %*% u))
    for (it in 1:50) {
      pr <- fam$mu(e0 + drop(Z %*% u), nj)
      grad <- crossprod(Z, yj - pr) - Ti %*% u
      H <- crossprod(Z, Z * fam$v(pr, nj)) + Ti
      step <- tryCatch(drop(solve(H, grad)), error = function(e) NA)
      # a trial point where the unit's Newton steps overflow (a count model far from the
      # estimates) scores as hopeless, as the Rust kernel's does; it had stopped the fit with
      # "missing value where TRUE/FALSE needed" (Dec 21, 2026, a Poisson AGQ model)
      if (!all(is.finite(step))) return(-1e100)
      if (it <= .damp_from) { u <- u + step; tt <- 1 } else {   # damped after 5 plain steps, as .inner_modes1()
        if (is.null(fcur)) fcur <- f_of(u)
        tt <- 1; moved <- FALSE
        for (h in 1:40) { un <- u + tt * step; fn <- f_of(un)
          if (is.finite(fn) && fn >= fcur - 1e-12 * abs(fcur)) { moved <- TRUE; break }; tt <- tt / 2 }
        if (!moved) break
        u <- un; fcur <- fn
      }
      if (max(abs(tt * step)) < 1e-10) break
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
  # (both were ignored without a word until Dec 3, 2026: AGQ and the Laplace methods fitted
  # the model without over-dispersion, and with FIRC a random intercept centred at 0)
  if (isTRUE(spec$settings$overdispersion))
    stop("over-dispersion is estimated by PQL only (as in HLM): the full-ML methods (AGQ, Laplace, EM-Laplace) have no over-dispersion parameter")
  if (isTRUE(spec$settings[["firc"]]))
    stop("FIRC with a non-normal outcome is fitted by PQL only (as in HLM): the full-ML methods (AGQ, Laplace, EM-Laplace) don't integrate out the units' fixed intercepts")
  if (spec$settings$method == "EMLaplace2") return(.run_emlaplace2(spec))
  if (spec$levels == 3) {
    if (spec$settings$method == "AGQ") {
      # (Dec 28, 2026) Bernoulli and Poisson models by the nested quadrature of the other
      # three-level families (R/chan3.R), on its exact gradient: 4 to 10 times as fast as HLM3's
      # quadrature (R/agq3.R), which hlm_agq = TRUE keeps, as do binomial models (the sparse
      # Laplace fit, the nested quadrature's start, has no binomial family)
      if (spec$settings$family %in% c("bernoulli", "poisson") && !isTRUE(spec$settings$agq_hlm3)) return(.run_agq3_nested(spec, .build(spec)))
      return(.run_agq3(spec, .build(spec)))
    }
    stop("three-level Bernoulli, binomial and Poisson models can be estimated by PQL (HLM3's default), AGQ or (Bernoulli and Poisson) the sparse Laplace approximation; Laplace-6 is for two-level models")
  }
  b <- .build(spec); diag_only <- spec$settings$tau == "diagonal"
  q <- ncol(b$Z2); p <- ncol(b$X)
  if (q == 0) stop("the model has no random effects")
  lap6 <- spec$settings$method == "Laplace6"
  if (lap6 && spec$settings$family != "bernoulli") stop("HLM's Laplace-6 approximation is for Bernoulli outcomes only")
  if (identical(spec$settings$method, "AGQ")) .agq_nodes_check(spec, q)
  nq <- if (spec$settings$method %in% c("Laplace", "Laplace6")) 1 else if (!is.null(spec$settings$agq_points)) spec$settings$agq_points else .agq2_default_points(q)
  spec$settings$agq_points <- nq
  gh <- .gh(nq)
  grid <- list(x = as.matrix(expand.grid(rep(list(gh$x), q))), w = apply(as.matrix(expand.grid(rep(list(gh$w), q))), 1, prod))
  if (nq == 1) grid <- list(x = matrix(0, 1, q), w = sqrt(pi)^q)
  idx <- split(seq_along(b$y), b$g2)
  fam <- .family(spec$settings$family); off <- .offset(spec, b); nt <- .trials(spec, b)
  g0 <- .glm_start(b, fam, off, nt)
  th0 <- .start_theta(list(Z2 = b$Z2, Z3 = matrix(0, length(b$y), 0)), NULL, diag_only)
  f <- function(par) -.agq_loglik(par, b, idx, p, q, nq, grid, diag_only, fam = fam, off = off, nt = nt, lap6 = lap6)
  r <- .nlminb_guarded(c(g0, th0), f, control = list(rel.tol = 1e-12, eval.max = 3000, iter.max = 1000))
  r2 <- optim(r$par, f, method = "BFGS", control = list(reltol = 1e-14, maxit = 1000))
  conv <- r$convergence == 0 || r2$convergence == 0
  if (r2$value < r$objective) r$par <- r2$par
  par <- r$par
  H <- stats::optimHess(par, f)
  # polish: Newton steps with central-difference gradients (the quasi-Newton
  # searches stop where the objective is flat to their tolerance, up to about
  # 1e-5 from the maximum in a weakly determined coefficient)
  n_newton <- 0
  for (it in 1:3) {
    h <- 1e-5 * pmax(1, abs(par)); fv <- f(par)
    gr <- vapply(seq_along(par), function(k) { e <- replace(numeric(length(par)), k, h[k]); (f(par + e) - f(par - e)) / (2 * h[k]) }, 1)
    st <- tryCatch(-solve(H, gr), error = function(e) NULL)
    if (is.null(st) || !all(is.finite(st))) break
    np <- par + st; nf <- f(np)
    if (!is.finite(nf) || nf > fv + 1e-10) break
    par <- np; H <- stats::optimHess(par, f); n_newton <- n_newton + 1
    if (max(abs(st)) < 1e-8) break
  }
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
    Vth <- tryCatch(solve(crossprod(S)), error = function(e)
      stop("HLM's Laplace-6 standard errors can't be computed: the outer product of the units' scores is singular (try AGQ or an unstructured tau)", call. = FALSE))
    Vall <- Jf %*% Vth %*% t(Jf)
    vt <- diag(Vall)[-seq_len(p)]; St <- matrix(0, q, q)
    if (diag_only) diag(St) <- sqrt(vt) else { St[lower.tri(St, TRUE)] <- sqrt(vt); St[upper.tri(St)] <- t(St)[upper.tri(St)] }
    se_tau <- list(sigma2 = NA, tau2 = St)
  }
  V <- Vall[seq_len(p), seq_len(p), drop = FALSE]; dimnames(V) <- list(names(g), names(g))
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = NULL, sigma2 = NA, tau2 = Tm,
              tau3 = matrix(0, 0, 0), deviance = -2 * -f(par), n = length(b$y), J = length(idx), K = NA,
              method = spec$settings$method, converged = conv, settings = spec$settings, family = spec$settings$family,
              npar = p + (if (diag_only) q else q * (q + 1) / 2), quad_points = nq)
  fit$iter_info <- .iter_opt(r, r2, newton = n_newton, evaluations = NA)
  fit$df <- .fixed_df(fit)
  fit$unit_ols <- NULL
  fit$se_tau <- se_tau
  # the population-average (marginalized) model (not with sampling weights)
  if (is.null(spec$settings$weights)) {
    d <- .marg_design(spec, b, spec$settings$family, q)
    th <- par[-seq_len(p)]
    # (Laplace-6: HLM's BHHH covariance matrix, in the fit's parameters)
    Vp <- if (lap6) Vth else Vall
    fit$population_average <- tryCatch(.marginalize(d, par, Vp, function(a) list(fixed = a[seq_len(p)], T = tcrossprod(.theta_to_L(a[-seq_len(p)], q, diag_only)))),
                                       error = function(e) NULL)
  }
  class(fit) <- "hlm_fit"
  fit
}

# PQL (HLM's default for Bernoulli outcomes): repeatedly fit a linear mixed
# model to the working variate z = eta + (y - mu)/(mu(1 - mu)) with level-1
# variances 1/(mu(1 - mu)), by full ML, updating eta with the empirical Bayes
# estimates, until the estimates stop changing. Then the population-average
# model, by HLM's one-step rule (see below).
.run_pql <- function(spec) {
  # three-level FIRC (HLM3's firc:y): fixed level-3 intercepts as indicator columns,
  # integrated out of the working model's likelihood under a flat prior, as in the
  # linear case (adds log|D' V^-1 D|, diagonal across level-3 units)
  firc3 <- isTRUE(spec$settings[["firc"]]) && spec$levels == 3; spec0 <- spec
  if (firc3) { spec <- .firc3_spec(spec); spec$settings[["firc"]] <- NULL }
  b <- .build(spec); diag_only <- spec$settings$tau == "diagonal"
  # sampling weights (HLM2 nonlinear runs, checked Nov 14): the normalized level-1
  # weight multiplies each case's PQL precision weight and the normalized level-2
  # weight divides the unit's random-effect covariance, as in a linear weighted run
  wts <- b$weights
  if (!is.null(wts)) {
    sp0 <- spec; sp0$settings$weights <- NULL; b <- .build(sp0)
    if (length(b$y) != length(wts$w1)) stop("sampling weights are missing for some cases")
  }
  pw1 <- if (!is.null(wts)) wts$w1 else rep(1, length(b$y))
  pw2 <- if (!is.null(wts)) wts$w2[b$g2] else rep(1, length(b$y))
  # three levels: HLM3's normalized level-3 weight divides the level-3 covariance
  pw3 <- if (!is.null(wts) && !is.null(wts$w3)) wts$w3[b$g3] else rep(1, length(b$y))
  # equality constraints (HLM2/HLM3 CONSTRAIN:): fit with X C, report gamma = C gamma_free
  C <- .constraint_matrix(spec$settings$constraints, colnames(b$X)); bfull <- b
  if (!is.null(C)) b$X <- b$X %*% C
  three <- !is.null(b$g3)
  fc <- if (firc3) which(grepl("^\\.FIRC", b$st$l3)) else integer(0)
  if (firc3 && !is.null(C)) stop("constraints with three-level FIRC are not implemented")
  # FIRC (HLM2's firc:y with a non-normal outcome): the unit intercepts have a flat
  # prior. Each PQL step then fits the weighted linear model projected onto the
  # within-unit complement of the (weighted) intercept column, as for a linear FIRC
  # model; the unit intercepts are re-estimated by GLS for the next working variate.
  firc <- isTRUE(spec$settings[["firc"]])
  # overdispersion (HLM's default in batch unless FIXSIGMA2:1; the dialogs' option):
  # level-1 variance sigma^2 / v(mu), sigma^2 estimated by ML on the working model
  od <- isTRUE(spec$settings$overdispersion); s2 <- 1
  if (firc && three) stop("FIRC with a non-normal outcome is implemented for two-level models")
  icol <- if (firc) which(colnames(b$Z2) == "INTRCPT") else integer(0)
  q2 <- ncol(b$Z2) - length(icol); q3 <- ncol(b$Z3); p <- ncol(b$X); J <- max(b$g2)
  if (q2 + q3 == 0 && !firc) stop("the model has no random effects")
  fam <- .family(spec$settings$family); off <- .offset(spec, b); nt <- .trials(spec, b)
  g <- .glm_start(b, fam, off, nt)
  n2 <- .ntheta(q2, diag_only); n3 <- .ntheta(q3, diag_only)
  th <- .start_theta(list(Z2 = b$Z2[, setdiff(seq_len(ncol(b$Z2)), icol), drop = FALSE], Z3 = b$Z3), NULL, diag_only)
  tops <- split(seq_along(b$y), if (three) b$g3 else b$g2)
  rand_part <- rep(0, length(b$y))
  # firc(compat = TRUE): each PQL step runs HLM's own FIRC iterations (R/firc_hlm.R) on the
  # weighted working model instead of maximizing its likelihood (exact against HLM2 and HLM3
  # Bernoulli and Poisson runs, Nov 24, 2026); tau then holds the slopes' conditional
  # covariance, and the printed (marginal) one replaces it at the end
  compat_em <- isTRUE(spec0$settings$firc_hlm) && (firc || firc3); em <- NULL
  if (isTRUE(spec0$settings$firc_hlm) && !compat_em) stop("firc(compat = TRUE) needs firc()")
  if (compat_em) {
    if (diag_only || !is.null(C) || !is.null(wts)) stop("firc(compat = TRUE) is implemented for unstructured tau without constraints or weights")
    b0 <- if (firc3) .build(spec0) else b
    if (!isTRUE(all.equal(b0$y, b$y))) stop("internal: case order differs in the FIRC build")
    iE <- if (firc3) which(grepl("INTRCPT", colnames(b0$Z3)))[1] else icol
    ZtE <- if (firc3) b0$Z3 else b0$Z2
    em_start <- list(T = diag(c(1, rep(0.01, ncol(ZtE) - 1)), ncol(ZtE)), T2 = if (firc3) diag(0.1, ncol(b0$Z2)) else NULL, s2 = 1,
                     g = NULL)
  }
  max_macro <- if (compat_em) 20000 else 200; micro <- 0; ch <- Inf
  for (it in seq_len(max_macro)) {
    eta <- drop(b$X %*% g) + off + rand_part
    mu <- fam$mu(eta, nt); w <- fam$v(mu, nt); z <- eta - off + (b$y - mu) / w; sw <- sqrt(w * pw1)
    bb <- list(X = b$X * sw, Z2 = b$Z2 * (sw / sqrt(pw2)), Z3 = b$Z3 * (sw / sqrt(pw3)), y = z * sw, g2 = b$g2, g3 = b$g3)
    if (firc) bb <- .firc_project(bb, icol)
    pr <- .prep(bb)
    dev <- function(th) {
      L2 <- .theta_to_L(th[seq_len(n2)], q2, diag_only); L3 <- .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only)
      f <- tryCatch(.profile(pr, L2, L3), error = function(e) NULL); if (is.null(f)) return(1e100)
      R <- tryCatch(chol(f$XMX), error = function(e) NULL); if (is.null(R)) return(1e100)
      gg <- backsolve(R, backsolve(R, f$XMy, transpose = TRUE))
      qf <- f$yMy - sum(gg * f$XMy); lfc <- if (length(fc)) sum(log(diag(f$XMX)[fc])) else 0
      if (od) (pr$n - length(fc)) * log(qf) + f$ld + lfc else f$ld + qf + lfc
    }
    if (compat_em) {
      swE <- sqrt(w)
      em <- .firc_hlm_em(z * swE, b0$X * swE, ZtE * swE, if (firc3) b0$g3 else b0$g2, iE,
                         Z2 = if (firc3) b0$Z2 * swE else NULL, g2 = if (firc3) b0$g2 else NULL,
                         start = em_start, maxit = 500, tol = 1e-12, fix_s2 = if (od) NULL else 1, accel = FALSE, conv_schur = TRUE)
      em_start <- list(T = em$T, T2 = em$T2, s2 = em$s2, g = em$g)
      Tc <- .schur(em$T, iE)
      th <- if (firc3) c(.th_of(.L_of(em$T2, em$s2)), .th_of(.L_of(Tc, em$s2))) else .th_of(.L_of(Tc, em$s2))
      if (od) s2 <- em$s2
    } else if (length(th) && it > 1 && ch < 1e-4) {
      # (once the fixed effects change by less than 1e-4, Newton steps from the previous
      # macro iteration's estimates, which stay put at the noise floor: the fixed effects then
      # settle instead of wandering at 1e-9. The HLMSteps engine does the same; Dec 4, 2026)
      pn <- tryCatch(.newton_polish(th, dev, skip_tiny = TRUE), error = function(e) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)", call. = FALSE)); th <- pn$par; micro <- micro + pn$iterations
    } else if (length(th)) {
      rn <- .nlminb_guarded(th, dev, control = list(rel.tol = 1e-12)); micro <- micro + .or(rn$iterations, 0)
      # (nlminb stops where the deviance changes by less than rel.tol of itself, which left
      # theta up to about 1e-5 from the working model's maximum; Newton steps finish the
      # search, as the HLMSteps engine's does, so both take the same macro iterations; Dec 4, 2026)
      pn <- tryCatch(.newton_polish(rn$par, dev), error = function(e) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)", call. = FALSE)); th <- pn$par; micro <- micro + pn$iterations
    }
    if (compat_em) micro <- micro + .or(em$iterations, 0)
    L2 <- .theta_to_L(th[seq_len(n2)], q2, diag_only); L3 <- .theta_to_L(th[n2 + seq_len(n3)], q3, diag_only)
    f <- .profile(pr, L2, L3, per_top = TRUE); R <- chol(f$XMX)
    gnew <- drop(backsolve(R, backsolve(R, f$XMy, transpose = TRUE)))
    if (od && !compat_em) s2 <- (f$yMy - sum(gnew * f$XMy)) / (pr$n - length(fc))
    T2 <- s2 * tcrossprod(L2); T3 <- s2 * tcrossprod(L3)
    # empirical Bayes estimates of the random effects, on the working scale
    e <- z - drop(b$X %*% gnew); rp <- numeric(length(z))
    if (firc) for (i in tops) {
      # flat prior on the unit intercept: alpha by GLS, then the other random effects
      n <- length(i); Zo <- b$Z2[i, -icol, drop = FALSE]
      G <- if (q2) Zo %*% T2 %*% t(Zo) else matrix(0, n, n)
      Vi <- solve(diag(s2 / (w[i] * pw1[i]), n) + G / pw2[i[1]]); one <- rep(1, n)
      a <- sum(Vi %*% e[i]) / sum(Vi); r <- e[i] - a
      rp[i] <- a + if (q2) drop(G %*% Vi %*% r) / pw2[i[1]] else 0
    }
    # (two levels: the Rust version of the loop below, src/rust/src/prof.rs, Dec 11, 2026)
    eb_rs <- !firc && !three && .use_rust()
    if (eb_rs) {
      u0 <- .units0(tops)
      rp <- .Call("wrap__rs_pql_eb2", as.numeric(e), as.numeric(b$Z2), as.integer(q2), as.numeric(w), as.numeric(pw1), as.numeric(pw2),
                  as.numeric(T2), as.numeric(s2), u0$ord, u0$ptr, PACKAGE = "hlmsteps")
      if (length(rp) != length(z)) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)")
    }
    if (!firc && !eb_rs) for (i in tops) {
      n <- length(i); Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]
      same <- if (three) outer(b$g2[i], b$g2[i], "==") else matrix(TRUE, n, n)
      G2 <- (Z2 %*% T2 %*% t(Z2)) * same / pw2[i]; G3 <- if (q3) Z3 %*% T3 %*% t(Z3) / pw3[i[1]] else 0
      V <- diag(s2 / (w[i] * pw1[i]), n) + G2 + G3
      Ve <- tryCatch(solve(V, e[i]), error = function(err) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)", call. = FALSE))
      part <- if (q2) G2 %*% Ve else 0
      # HLM2 (two levels) puts the transformed-model EB estimates u* = sqrt(w2) u into
      # the linear predictor, applied to the unweighted Z (as in its level-1 residual
      # file); found Nov 16, exact on HSB Bernoulli with level-2 and both weights.
      # HLM3 uses u itself (exact on its weighted runs).
      if (q2 && !three) part <- part * sqrt(pw2[i])
      if (q3) part <- part + G3 %*% Ve
      rp[i] <- part
    }
    # (with compat, the fixed level-3 intercepts are left out: a school whose outcome never
    # varies has one that drifts without limit, as in HLM3)
    ch <- max(abs(gnew - g)[if (compat_em && length(fc)) -fc else seq_along(g)]); g <- gnew; rand_part <- rp
    # (a variance growing without bound also counts: until Dec 4, 2026 such fits stopped in
    # the Newton steps' eigen() or, in the HLMSteps engine, reported NaN estimates as converged)
    if (!all(is.finite(c(T2, T3))) || max(abs(c(T2, T3, 0))) > 1e8) ch <- NaN
    if (!is.finite(ch)) stop("PQL estimation failed: the estimates diverged (try fewer random effects or a Bayesian fit)")
    if (it > 1 && ch < 1e-10 && (!compat_em || isTRUE(em$converged))) break
  }
  XMXi <- s2 * chol2inv(R)
  if (compat_em) { if (firc3) T3 <- em$T[-iE, -iE, drop = FALSE] else T2 <- em$T[-iE, -iE, drop = FALSE] }
  meat <- Reduce(`+`, lapply(f$tops, function(t) tcrossprod(t$XMy - t$XMX %*% g)))
  names(g) <- colnames(b$X)
  zn <- setdiff(colnames(b$Z2), colnames(b$Z2)[icol])
  dimnames(T2) <- list(zn, zn); dimnames(T3) <- list(colnames(b$Z3), colnames(b$Z3))
  V <- XMXi; Vr <- XMXi %*% meat %*% XMXi / s2^2; dimnames(V) <- dimnames(Vr) <- list(names(g), names(g))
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
    i <- tops[[k]]; n <- length(i); X <- b$X[i, , drop = FALSE]; Z2 <- b$Z2[i, setdiff(seq_len(ncol(b$Z2)), icol), drop = FALSE]; Z3 <- b$Z3[i, , drop = FALSE]
    same <- if (three) outer(b$g2[i], b$g2[i], "==") else matrix(TRUE, n, n)
    G <- (Z2 %*% T2 %*% t(Z2)) * same + (if (q3) Z3 %*% T3 %*% t(Z3) else 0)
    zTz <- diag(G)
    Gw <- (Z2 %*% T2 %*% t(Z2)) * same / pw2[i] + (if (q3) Z3 %*% T3 %*% t(Z3) / pw3[i[1]] else 0)
    eta <- drop(X %*% g)
    eta <- if (fam$link == "log") eta + off[i] + zTz / 2 else eta * (1 + c2 * zTz)^pa_exp + off[i]
    m <- fam$mu(eta, nt[i]); a <- fam$v(m, nt[i]); zz <- eta - off[i] + (b$y[i] - m) / a
    tay <- spec$settings[["taylor"]]
    if (!is.null(tay)) {   # HLM2's TAYLOR: (hlm2.exe 0x1400969a0): mean replaced by its Taylor average over u
      zz <- zz - (0.5 - m) * zTz
      if (tay == 4) zz <- zz - 0.25 * (1 - 12 * a) * (0.5 - m) * zTz^2
    }
    Vi <- solve(diag(s2 / (a * pw1[i]), n) + Gw)
    A <- A + t(X) %*% Vi %*% X; sv <- sv + t(X) %*% Vi %*% zz
    parts[[k]] <- list(X = X, Vi = Vi, z = zz, a = a * pw1[i], G = Gw)
  }
  s2pa <- NULL
  if (od && three) {
    # HLM3 re-estimates sigma^2 for the population-average working model (tau kept
    # from the unit-specific fit): ML over sigma^2 with beta profiled by GLS
    pa_fit <- function(sg) {
      A <- 0; sv <- 0; ld <- 0; zv <- list()
      for (k in seq_along(parts)) { pp <- parts[[k]]; V <- diag(sg / pp$a, length(pp$a)) + pp$G; Vi <- solve(V)
        A <- A + t(pp$X) %*% Vi %*% pp$X; sv <- sv + t(pp$X) %*% Vi %*% pp$z; ld <- ld + determinant(V)$modulus; parts[[k]]$Vi <- Vi }
      beta <- drop(solve(A, sv)); q <- sum(vapply(parts, function(pp) { r <- pp$z - pp$X %*% beta; drop(t(r) %*% solve(diag(sg / pp$a, length(pp$a)) + pp$G, r)) }, 0))
      list(dev = ld + q, A = A, sv = sv, parts = parts) }
    s2pa <- stats::optimize(function(sg) pa_fit(sg)$dev, c(s2 / 4, s2 * 4), tol = 1e-12)$minimum
    pf <- pa_fit(s2pa); A <- pf$A; sv <- pf$sv; parts <- pf$parts
  }
  pa <- tryCatch({
    Ai <- solve(A); beta <- drop(Ai %*% sv)
    M <- Reduce(`+`, lapply(parts, function(pp) { u <- t(pp$X) %*% pp$Vi %*% (pp$z - pp$X %*% beta); tcrossprod(u) }))
    pa <- list(gamma = stats::setNames(beta, names(g)), vcov = Ai, vcov_robust = Ai %*% M %*% Ai, sigma2 = s2pa)
    dimnames(pa$vcov) <- dimnames(pa$vcov_robust) <- list(names(g), names(g)); pa
  }, error = function(e) if (compat_em) NULL else stop(e))   # three-level FIRC with compat: replaced below
  if (!is.null(C)) {
    lab <- rownames(C); cm <- function(v) { v <- C %*% v %*% t(C); dimnames(v) <- list(lab, lab); v }
    g <- stats::setNames(drop(C %*% g), lab); V <- cm(V); Vr <- cm(Vr)
    pa <- list(gamma = stats::setNames(drop(C %*% pa$gamma), lab), vcov = cm(pa$vcov), vcov_robust = cm(pa$vcov_robust))
    b <- bfull
  }
  fit <- list(spec = spec, build = b, gamma = g, vcov = V, vcov_robust = Vr, sigma2 = if (od) s2 else NA, tau2 = T2,
              tau3 = T3, deviance = NA, n = length(b$y), J = J, K = if (three) max(b$g3) else NA,
              method = "PQL", converged = it < max_macro, family = spec$settings$family, settings = spec$settings,
              npar = NA, iterations = it, population_average = pa, constraint = C)
  fit$iter_info <- .iter_pql(it, micro)
  if (firc3) {
    # level-3 units whose outcome never varies (all 0, or all at the number of trials):
    # their fixed intercepts drift without limit, and HLM3 leaves them out of the chi-squares
    yk <- split(b$y, b$g3); nk <- split(if (length(nt) == 1) rep(nt, length(b$y)) else nt, b$g3)
    fit$firc_excluded3 <- which(vapply(seq_along(yk), function(k) all(yk[[k]] == 0) || (fam$link != "log" && all(yk[[k]] == nk[[k]])), TRUE))
  }
  # Population-average model of a FIRC run, as HLM2 computes it (found in hlm2.exe and
  # checked against HLM's output): the unit intercepts have no tau, so their "variance"
  # in the attenuation is the average over units of their posterior second moment,
  # alpha_j^2 + Var(alpha_j | y) (with the cross-moments with the random slopes); the
  # working variate z = eta + (y - mu)/v(mu), with eta = x'g * (1 + c^2 z'Tz)^(-q/2),
  # q = 1 + the number of random slopes, is then refit as a linear FIRC model (GLS with
  # each unit's own intercept, tau of the slopes and sigma^2 = 1 kept fixed).
  if (firc) fit$population_average <- tryCatch(if (compat_em) .pa_firc(b, g, off, nt, fam, rand_part, T2, icol, pw1, pw2, s2, names(g),
                                                              Tp_full = em$T, T2_fit = .schur(em$T, iE))
                                                 else .pa_firc(b, g, off, nt, fam, rand_part, T2, icol, pw1, pw2, s2, names(g)), error = function(e) NULL)
  # HLM's FIRC iterations: their full covariance matrix (unit intercept included), for
  # the residual files (prior = the slopes' covariance given the intercept; MDIST)
  if (firc && compat_em) fit$firc_T <- list(T = em$T, iE = iE)
  if (firc3 && compat_em) fit$firc_hlm <- list(T = em$T, iE = iE)
  if (firc3 && compat_em && length(fit$firc_excluded3)) {
    # a level-3 unit's intercept has drifted without limit, so T-tilde has too
    warning("the population-average model can't be estimated: ", length(fit$firc_excluded3),
            " level-3 unit(s) have an outcome that never varies (HLM3 stops here too: \"HLM3 cannot estimate the model\")", call. = FALSE)
    fit$population_average <- NULL
  } else if (firc3 && compat_em) {
    oth <- setdiff(seq_len(ncol(em$T)), iE); Tt <- em$T[c(iE, oth), c(iE, oth)]
    fit$population_average <- tryCatch(.pa_firc3(b, g, fc, off, nt, fam, T2, Tt, .schur(em$T, iE),
                                                 s2, names(g)[setdiff(seq_along(g), fc)]),
      error = function(e) { warning("the population-average model can't be estimated (HLM3 stops here too: \"HLM3 cannot estimate the model\")", call. = FALSE); NULL })
  }
  if (firc && !is.null(C)) fit$population_average <- NULL
  fit$df <- .fixed_df(fit)
  if (od && !firc) {
    # SEs of sigma^2 and tau: expected information of the final working model (HLM prints them)
    fw <- list(method = "ML", build = list(Z2 = b$Z2 * (sw / sqrt(pw2)), Z3 = b$Z3 * (sw / sqrt(pw3)), y = bb$y, X = bb$X, g2 = b$g2, g3 = b$g3),
               tau2 = T2, tau3 = T3, sigma2 = s2)
    fit$se_tau <- tryCatch(.se_varcomp(fw), error = function(e) NULL)
  }
  eta <- drop(b$X %*% g) + off + rand_part; mu <- fam$mu(eta, nt); w <- fam$v(mu, nt)
  if (!is.null(wts)) { fit$build <- b; fit$build$weights <- wts; fit$weights <- spec$settings$weights }
  pql_ols <- function(f2, zz, ww) {
    if (is.null(wts)) return(.pql_unit_ols(f2, zz, ww, s2))
    # as for a weighted linear run: data scaled by sqrt(w1), Z also by 1/sqrt(w2)
    s1 <- sqrt(pw1); f2$build$X <- b$X * s1; f2$build$Z2 <- b$Z2 * (s1 / sqrt(pw2)); f2$build$Z3 <- b$Z3 * (s1 / sqrt(pw3)); f2$build$weights <- wts
    .pql_unit_ols(f2, zz * s1, ww, s2)
  }
  if (firc) {
    # unit regressions include each unit's own intercept; its rows are then dropped
    f2 <- fit; T2f <- matrix(0, q2 + 1, q2 + 1, dimnames = list(colnames(b$Z2), colnames(b$Z2))); T2f[zn, zn] <- T2; f2$tau2 <- T2f
    u <- if (q2) tryCatch(pql_ols(f2, eta - off + (b$y - mu) / w, w), error = function(e) NULL)
    if (!is.null(u)) { for (k in c("reliability", "chisq", "chisq_df")) u[[k]] <- u[[k]][zn]
      for (k in c("beta", "fitted", "Vdiag")) u[[k]] <- u[[k]][, zn, drop = FALSE] }
    fit$unit_ols <- u
    fit$build$Z2 <- b$Z2[, zn, drop = FALSE]; fit$build$firc <- TRUE
  } else if (q2) fit$unit_ols <- tryCatch(pql_ols(fit, eta - off + (b$y - mu) / w, w), error = function(e) NULL)
  fit$random_part <- rand_part
  if (firc3) {
    # drop the fixed level-3 intercepts, as HLM3 does in its tables
    keep <- setdiff(seq_along(fit$gamma), fc); fit$firc_intercepts <- fit$gamma[fc]
    fit$gamma <- fit$gamma[keep]; fit$vcov <- fit$vcov[keep, keep, drop = FALSE]; fit$vcov_robust <- fit$vcov_robust[keep, keep, drop = FALSE]
    fit$df <- fit$df[keep]; fit$build$X <- b$X[, keep, drop = FALSE]; fit$build$st <- b$st[keep, , drop = FALSE]; fit$build$firc3 <- TRUE
    if (!is.null(pa) && !compat_em) { pg <- fit$population_average
      fit$population_average <- list(gamma = pg$gamma[keep], vcov = pg$vcov[keep, keep, drop = FALSE], vcov_robust = pg$vcov_robust[keep, keep, drop = FALSE], sigma2 = pg$sigma2) }
    fit$spec <- spec0; fit$settings <- spec0$settings
  }
  class(fit) <- "hlm_fit"
  fit
}

.glm_start <- function(b, fam, off, nt) {
  if (fam$link == "log") return(stats::glm.fit(b$X, b$y, offset = off, family = stats::poisson())$coefficients)
  stats::glm.fit(b$X, b$y / nt, weights = nt, offset = off, family = stats::binomial())$coefficients
}


.pa_firc <- function(b, g, off, nt, fam, rand_part, T2, icol, pw1, pw2, s2, nm, Tp_full = NULL, T2_fit = T2) {
  xg <- drop(b$X %*% g); eta <- xg + off + rand_part; mu <- fam$mu(eta, nt); w <- fam$v(mu, nt)
  e <- rand_part + (b$y - mu) / w; q2 <- nrow(T2); oth <- setdiff(seq_len(ncol(b$Z2)), icol)
  tops <- split(seq_along(b$y), b$g2); M <- 0
  for (i in tops) {
    n <- length(i); Zo <- b$Z2[i, oth, drop = FALSE]; one <- rep(1, n)
    G <- if (q2) Zo %*% T2 %*% t(Zo) / pw2[i[1]] else matrix(0, n, n)
    Vi <- solve(diag(s2 / (w[i] * pw1[i]), n) + G); s1 <- sum(Vi); v1 <- drop(Vi %*% one)
    a <- sum(v1 * e[i]) / s1
    m <- c(a); V <- matrix(1 / s1, 1, 1)
    if (q2) { TZ <- T2 %*% t(Zo) / pw2[i[1]]; u <- drop(TZ %*% Vi %*% (e[i] - a)); h <- drop(TZ %*% v1)
      m <- c(a, u); V <- rbind(cbind(1 / s1, -t(h) / s1), cbind(-h / s1, T2 - TZ %*% Vi %*% t(TZ) + tcrossprod(h) / s1)) }
    M <- M + tcrossprod(m) + V
  }
  M <- M / length(tops); Tp <- M; if (q2) Tp[-1, -1] <- T2
  if (!is.null(Tp_full)) Tp <- Tp_full
  Zf <- cbind(1, b$Z2[, oth, drop = FALSE]); zTz <- rowSums((Zf %*% Tp) * Zf)
  c2 <- (16 * sqrt(3) / (15 * pi))^2
  ep <- if (fam$link == "log") xg + off + zTz / 2 else xg * (1 + c2 * zTz)^(-(q2 + 1) / 2) + off
  m <- fam$mu(ep, nt); a <- fam$v(m, nt); z <- ep - off + (b$y - m) / a
  A <- 0; sv <- 0; parts <- vector("list", length(tops))
  for (k in seq_along(tops)) {
    i <- tops[[k]]; n <- length(i); X <- b$X[i, , drop = FALSE]; Zo <- b$Z2[i, oth, drop = FALSE]
    Vi <- solve(diag(s2 / (a[i] * pw1[i]), n) + (if (q2) Zo %*% T2_fit %*% t(Zo) / pw2[i[1]] else 0))
    v1 <- rowSums(Vi); P <- Vi - tcrossprod(v1) / sum(v1)
    A <- A + t(X) %*% P %*% X; sv <- sv + t(X) %*% P %*% z[i]; parts[[k]] <- list(X = X, P = P, z = z[i])
  }
  Ai <- solve(A); beta <- drop(Ai %*% sv)
  Mr <- Reduce(`+`, lapply(parts, function(pp) tcrossprod(t(pp$X) %*% pp$P %*% (pp$z - pp$X %*% beta))))
  out <- list(gamma = stats::setNames(beta, nm), vcov = Ai, vcov_robust = Ai %*% Mr %*% Ai)
  dimnames(out$vcov) <- dimnames(out$vcov_robust) <- list(nm, nm); out
}

# nlminb() with a guard: the PORT routines can loop without end once a trial point has
# non-finite parameters (seen with PQL on small binary data sets with a large variance,
# where the step after a failed evaluation became NaN). The guard stops the search at that
# point, or after 20 times eval.max evaluations, and returns the best point evaluated.
# When nothing goes wrong the result is nlminb's own.
# Newton steps on central-difference derivatives (step 1e-4 * max(|x|, 0.1)), damped where
# the Hessian isn't positive definite, each accepted if the objective doesn't rise by more
# than 1e-12 of itself; until a negligible step, no decrease, or a gradient below 1e-9 (as
# the HLMSteps engine's search ends, hlmcore::fit::minimize)
.newton_polish <- function(x, f, maxit = 30, skip_tiny = FALSE) {
  n <- length(x); fx <- f(x); it <- 0L
  for (k in seq_len(maxit)) {
    it <- it + 1L
    h <- 1e-4 * pmax(abs(x), 0.1); f0 <- fx
    g <- numeric(n); H <- matrix(0, n, n); fp <- fm <- numeric(n)
    for (i in seq_len(n)) {
      e <- replace(numeric(n), i, h[i]); fp[i] <- f(x + e); fm[i] <- f(x - e)
      g[i] <- (fp[i] - fm[i]) / (2 * h[i]); H[i, i] <- (fp[i] - 2 * f0 + fm[i]) / h[i]^2
    }
    if (n > 1) for (i in 1:(n - 1)) for (j in (i + 1):n) {
      v <- function(a, b) { y <- x; y[i] <- y[i] + a * h[i]; y[j] <- y[j] + b * h[j]; f(y) }
      H[i, j] <- H[j, i] <- (v(1, 1) - v(1, -1) - v(-1, 1) + v(-1, -1)) / (4 * h[i] * h[j])
    }
    R <- tryCatch(chol(H), error = function(e) NULL)
    if (is.null(R)) {
      lam <- abs(min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)) + 1e-6
      R <- tryCatch(chol(H + diag(lam, n)), error = function(e) NULL)
    }
    st <- if (is.null(R)) -g else -drop(backsolve(R, backsolve(R, g, transpose = TRUE)))
    # (skip_tiny: a step below 1e-8 of the parameters' scale, the finite differences' noise
    # floor, isn't taken, so a search started at its optimum stays there)
    if (skip_tiny && max(abs(st)) < 1e-8 * max(abs(x), 1)) break
    t <- 1; moved <- FALSE; conv <- FALSE
    for (l in 1:40) {
      xn <- x + t * st; fn <- f(xn)
      if (is.finite(fn) && fn <= fx + 1e-12 * max(abs(fx), 1)) {
        conv <- abs(fx - fn) < 1e-12 * max(abs(fx), 1) && max(abs(t * st)) < 1e-6 * max(abs(x), 1)
        x <- xn; fx <- fn; moved <- TRUE; break
      }
      t <- t / 2
    }
    if (!moved || conv || max(abs(g)) < 1e-9) break
  }
  list(par = x, value = fx, iterations = it)
}

.nlminb_guarded <- function(start, objective, control = list(), lower = -Inf, upper = Inf) {
  best <- list(par = start, value = Inf); n <- 0L; lim <- 20L * (if (is.null(control$eval.max)) 200L else control$eval.max)
  obj <- function(p) {
    n <<- n + 1L
    if (any(!is.finite(p)) || n > lim) stop(structure(class = c("nlminb_abort", "error", "condition"), list(message = "nlminb aborted", call = NULL)))
    v <- objective(p); if (is.finite(v) && v < best$value) best <<- list(par = p, value = v); v
  }
  tryCatch(stats::nlminb(start, obj, control = control, lower = lower, upper = upper),
           nlminb_abort = function(e) list(par = best$par, objective = best$value, convergence = 1L, iterations = NA_integer_,
                                           evaluations = c("function" = n, gradient = 0L), message = "stopped: non-finite trial point"))
}

# Population-average model of a three-level FIRC run with firc(compat = TRUE), by HLM2's
# rule for FIRC (above) applied to the level-3 intercepts: the attenuation uses T-tilde,
# the full level-3 covariance from HLM's FIRC iterations (intercept row and column = the
# schools' mean posterior second moments), plus the level-2 tau; the working variate is
# refit by GLS with each school's own intercept, the slopes' covariance being the
# conditional one HLM's iterations use. Exact against HLM3 (EG, Poisson; Nov 24, 2026).
# With firc(compat = TRUE) in two-level runs, .pa_firc gets the same T-tilde and the
# conditional covariance (exact against HLM2, HSB Bernoulli, FEMALE 0/1 and centered).
.pa_firc3 <- function(b, g, fc, off, nt, fam, T2, Tt, T3fit, s2, nm) {
  keep <- setdiff(seq_along(g), fc); xg0 <- drop(b$X[, keep, drop = FALSE] %*% g[keep])
  Zs <- b$Z3; Zf <- cbind(1, Zs)
  zTz <- (if (ncol(b$Z2)) rowSums((b$Z2 %*% T2) * b$Z2) else 0) + rowSums((Zf %*% Tt) * Zf)
  c2 <- (16 * sqrt(3) / (15 * pi))^2
  ep <- if (fam$link == "log") xg0 + off + zTz / 2 else xg0 * (1 + c2 * zTz)^(-ncol(b$Z2) / 2) + off
  m <- fam$mu(ep, nt); a <- fam$v(m, nt); z <- ep - off + (b$y - m) / a
  tops <- split(seq_along(b$y), b$g3); A <- 0; sv <- 0; parts <- vector("list", length(tops))
  for (k in seq_along(tops)) {
    i <- tops[[k]]; n <- length(i); X <- b$X[i, , drop = FALSE]; Z2 <- b$Z2[i, , drop = FALSE]; Z3 <- Zs[i, , drop = FALSE]
    same <- outer(b$g2[i], b$g2[i], "==")
    V <- diag(s2 / a[i], n) + (Z2 %*% T2 %*% t(Z2)) * same + (if (ncol(Z3)) Z3 %*% T3fit %*% t(Z3) else 0)
    Vi <- solve(V); A <- A + t(X) %*% Vi %*% X; sv <- sv + t(X) %*% Vi %*% z[i]; parts[[k]] <- list(X = X, Vi = Vi, z = z[i])
  }
  Ai <- solve(A); beta <- drop(Ai %*% sv)
  Mr <- Reduce(`+`, lapply(parts, function(pp) tcrossprod(t(pp$X) %*% pp$Vi %*% (pp$z - pp$X %*% beta))))
  Vr <- Ai %*% Mr %*% Ai
  out <- list(gamma = stats::setNames(beta[keep], nm), vcov = Ai[keep, keep, drop = FALSE], vcov_robust = Vr[keep, keep, drop = FALSE])
  dimnames(out$vcov) <- dimnames(out$vcov_robust) <- list(nm, nm); out
}
