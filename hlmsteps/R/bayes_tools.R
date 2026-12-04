# Tools for Bayesian fits: posterior summaries of each unit's random effects, model
# comparison by WAIC and Pareto-smoothed importance-sampling leave-one-out
# cross-validation (PSIS-LOO; Vehtari, Gelman & Gabry, 2017), posterior predictive
# checks and trace/density plots. They use the kept draws of the parameters and of
# the random effects (a thinned set; see bayesian(keep_u = )).

# paired draws: for each kept random-effects draw, the parameter draw of the same
# iteration
.bayes_pairs <- function(fit) {
  out <- list()
  for (ch in seq_along(fit$draws)) {
    U <- fit$u_draws[[ch]]; if (is.null(U) || !nrow(U)) next
    rows <- seq_len(nrow(U)) * fit$u_every
    out[[ch]] <- list(par = fit$draws[[ch]][rows, , drop = FALSE], u = U)
  }
  list(par = do.call(rbind, lapply(out, `[[`, "par")), u = do.call(rbind, lapply(out, `[[`, "u")))
}

# linear predictor for each paired draw (S x N)
.bayes_eta <- function(fit, pp) {
  d <- fit$design; p <- ncol(d$X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3); J <- d$J; K <- d$K
  E <- pp$par[, seq_len(p), drop = FALSE] %*% t(d$X)
  if (!is.null(d$Zall)) E <- E + t(as.matrix(d$Zall %*% t(pp$u)))   # HCM3 and HLMHCM: every classification
  if (q2) for (a in seq_len(q2)) E <- E + sweep(pp$u[, (a - 1) * J + d$g2, drop = FALSE], 2, d$Z2[, a], `*`)
  if (q3) for (a in seq_len(q3)) E <- E + sweep(pp$u[, q2 * J + (a - 1) * K + d$g3, drop = FALSE], 2, d$Z3[, a], `*`)
  if (!is.null(fit$offset)) E <- sweep(E, 2, fit$offset, `+`)
  E
}

.bayes_s2 <- function(fit, pp) if (fit$family == "normal") pp$par[, "sigma2"] else NULL

# pointwise log-likelihood matrix: conditional (each level-1 case, given the random
# effects) or marginal (each level-2 unit, random effects integrated out; linear
# two-level models)
.bayes_loglik <- function(fit, type = c("conditional", "marginal"), max_draws = 1000) {
  type <- match.arg(type); d <- fit$design; y <- d$y
  if (!is.null(fit$missing)) stop("WAIC and PSIS-LOO aren't available for fits with the missing data drawn in the sampler, as yet")
  if (!is.null(fit$hmlm)) return(.bayes_loglik_hmlm(fit, max_draws))   # unit-level only: the level-1 residuals are correlated
  if (type == "conditional") {
    pp <- .bayes_pairs(fit); if (is.null(pp$u)) stop("no random-effect draws were kept (bayesian(keep_u = ))")
    E <- .bayes_eta(fit, pp)
    LL <- switch(fit$family,
      normal = { s <- sqrt(.bayes_s2(fit, pp)); stats::dnorm(matrix(y, nrow(E), length(y), byrow = TRUE), E, s, log = TRUE) },
      bernoulli = { yy <- matrix(y, nrow(E), length(y), byrow = TRUE); yy * stats::plogis(E, log.p = TRUE) + (1 - yy) * stats::plogis(-E, log.p = TRUE) },
      binomial = { nt <- fit$trials; t(apply(E, 1, function(e) stats::dbinom(y, nt, stats::plogis(e), log = TRUE))) },
      poisson = t(apply(E, 1, function(e) stats::dpois(y, exp(e), log = TRUE))))
    return(LL)
  }
  if (!is.null(fit$lambda)) stop("the marginal (unit-level) log-likelihood isn't implemented for t-distributed random effects; use type = \"conditional\"")
  if (isTRUE(fit$crossed)) stop("the marginal (unit-level) log-likelihood isn't defined for cross-classified models: with crossed random effects the likelihood doesn't split into independent units; use type = \"conditional\"")
  if (fit$family != "normal" || ncol(d$Z3) > 0) {
    if (!.use_rust()) stop("the marginal (unit-level) log-likelihood of three-level and non-normal models needs the package's compiled core")
    return(.bayes_marginal_rs(fit, max_draws = if (ncol(d$Z3) > 0 && fit$family != "normal") min(max_draws, 400) else max_draws))
  }
  all <- do.call(rbind, fit$draws); S <- nrow(all); sel <- unique(round(seq(1, S, length.out = min(S, max_draws))))
  p <- ncol(d$X); q <- ncol(d$Z2); idx <- split(seq_along(y), d$g2)
  pre <- lapply(idx, function(i) { Z <- d$Z2[i, , drop = FALSE]; X <- d$X[i, , drop = FALSE]
    list(n = length(i), ZZ = crossprod(Z), ZX = crossprod(Z, X), XX = crossprod(X), Zy = crossprod(Z, y[i]), Xy = crossprod(X, y[i]), yy = sum(y[i]^2)) })
  tcols <- grep("^tau2\\[", colnames(all))
  t(vapply(sel, function(s) {
    g <- all[s, seq_len(p)]; s2 <- all[s, "sigma2"]; Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- all[s, tcols]; Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]
    Ti <- solve(Tm)
    vapply(pre, function(u) {
      M <- u$ZZ + s2 * Ti; Zr <- u$Zy - u$ZX %*% g; rr <- u$yy - 2 * sum(g * u$Xy) + drop(t(g) %*% u$XX %*% g)
      qf <- (rr - drop(t(Zr) %*% solve(M, Zr))) / s2
      ld <- u$n * log(s2) + as.numeric(determinant(M)$modulus) - as.numeric(determinant(s2 * Ti)$modulus)
      -0.5 * (u$n * log(2 * pi) + ld + qf) }, 1)
  }, numeric(length(pre))))
}

# Marginal (unit-level) log-likelihood with the Rust quadrature kernels (src/rust/src/agq_v2.rs):
# for each draw of (gamma, sigma^2, T), each highest-level unit's likelihood with all its random
# effects integrated out (level-2 units in two-level models, level-3 units in three-level ones),
# by adaptive Gauss-Hermite quadrature: 20, 8, 5, 3 points per dimension for q = 1-4 (two
# levels), and HLM3's rule as in run_model() (three levels). For linear models the integrand is
# Gaussian, so a single mode-centred node (two levels) or three (three levels) are exact. Returns a draws x units matrix.
.bayes_marginal_rs <- function(fit, max_draws = 1000) {
  d <- fit$design; y <- as.numeric(d$y); N <- length(y); p <- ncol(d$X); q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
  fam <- fit$family; normal <- fam == "normal"
  all <- do.call(rbind, fit$draws); S <- nrow(all); sel <- unique(round(seq(1, S, length.out = min(S, max_draws))))
  nt <- if (fam == "binomial") as.numeric(rep_len(fit$trials, N)) else rep(1, N)
  off <- if (is.null(fit$offset)) rep(0, N) else rep_len(fit$offset, N)
  famc <- if (normal) 3L else match(fam, c("bernoulli", "binomial", "poisson")) - 1L
  llc0 <- switch(fam, normal = 0, bernoulli = rep(0, N), binomial = lchoose(nt, y), poisson = -lgamma(y + 1))
  tmat <- function(row, pre, q) { cols <- grep(pre, colnames(all), fixed = TRUE); Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- all[row, cols]
    Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]; Tm }
  grid <- function(n, q) { g <- if (n == 1) list(x = 0, w = sqrt(pi)) else .gh(n)
    list(x = as.matrix(expand.grid(rep(list(g$x), q))), w = apply(as.matrix(expand.grid(rep(list(g$w), q))), 1, prod)) }
  # per draw: the case-level inputs of the kernel (normal: y/s2, 1/s2 and the constant)
  cases <- function(s, ix) {
    if (!normal) return(list(y = y[ix], nt = nt[ix], llc = llc0[ix]))
    s2 <- all[s, "sigma2"]; list(y = y[ix] / s2, nt = rep(1 / s2, length(ix)), llc = -y[ix]^2 / (2 * s2) - 0.5 * log(2 * pi * s2))
  }
  if (q3 == 0) {
    idx <- split(seq_len(N), d$g2); u <- .units0(idx); ix <- seq_len(N)
    gr <- grid(if (normal) 1 else c(20, 8, 5, 3, 3, 3)[min(q2, 6)], q2)
    out <- vapply(sel, function(s) {
      Tm <- tmat(s, "tau2[", q2); Ti <- solve(Tm); ldT <- as.numeric(determinant(Tm)$modulus)
      cs <- cases(s, ix); eta0 <- drop(d$X %*% all[s, seq_len(p)]) + off
      .Call("wrap__rs_agq2", eta0, cs$y, cs$nt, cs$llc, as.numeric(d$Z2), as.integer(q2), u$ord, u$ptr, as.numeric(Ti), ldT,
            as.numeric(gr$x), as.numeric(gr$w), famc, FALSE, .cores(), PACKAGE = "hlmsteps")
    }, numeric(length(idx)))
    return(t(out))
  }
  # three levels: sort by level-3 unit, then level-2 unit (as .run_agq3)
  o <- order(d$g3, d$g2); g2s <- match(d$g2[o], unique(d$g2[o])); g3s <- match(d$g3[o], unique(d$g3[o]))
  kid <- as.integer(c(0L, .grp(g2s)$ends)); sch <- as.integer(c(0L, .grp(g3s[!duplicated(g2s)])$ends))
  # the three-level kernel re-centres at the nodes' weighted mean and covariance, which needs
  # more than one node; three are exact for a Gaussian integrand
  n3 <- if (normal) 3 else c(20, 10, 6)[min(q3, 3)]
  gh3 <- grid(n3, q3); gh2 <- grid(if (normal) 3 else c(30, 8, 5)[min(q2, 3)], q2)
  Xo <- d$X[o, , drop = FALSE]; Z2o <- as.numeric(d$Z2[o, , drop = FALSE]); Z3o <- as.numeric(d$Z3[o, , drop = FALSE])
  out <- vapply(sel, function(s) {
    T2 <- tmat(s, "tau2[", q2); T3 <- tmat(s, "tau3[", q3)
    cs <- cases(s, o); eta0 <- drop(Xo %*% all[s, seq_len(p)]) + off[o]
    .Call("wrap__rs_agq3", eta0, cs$y, cs$nt, cs$llc, Z2o, Z3o, as.integer(q2), as.integer(q3), kid, sch,
          as.numeric(solve(T2)), as.numeric(determinant(T2)$modulus), as.numeric(solve(T3)), as.numeric(determinant(T3)$modulus),
          as.numeric(gh2$x), as.numeric(gh2$w), as.numeric(gh3$x), as.numeric(gh3$w), famc, .cores(), PACKAGE = "hlmsteps")
  }, numeric(max(g3s)))
  t(out)
}

.lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }

#' WAIC for a Bayesian fit
#'
#' The widely applicable information criterion (Watanabe, 2010), computed from the
#' kept draws.
#' @param fit a fit from [bayesian()].
#' @param type "conditional" (each level-1 case given the random effects: compares
#'   models for the same units) or "marginal" (each highest-level unit, a level-2
#'   unit in two-level models and a level-3 unit in three-level ones, with all its
#'   random effects integrated out: the better choice for comparing random-effects
#'   structures). Marginal values for three-level and non-normal models come from
#'   adaptive Gauss-Hermite quadrature at each draw (exact for linear models) and
#'   need the compiled core. HMLM fits ([level1_covariance()]) always use
#'   "marginal" values, in closed form (each person's, or each level-3 unit's,
#'   observed outcomes), so WAIC and PSIS-LOO can compare level-1 covariance
#'   structures. Cross-classified fits have conditional values only.
#' @return a list with elpd_waic, p_waic, waic (= -2 elpd_waic) and their SEs, and
#'   the pointwise values.
#' @export
waic <- function(fit, type = c("conditional", "marginal")) {
  stopifnot(inherits(fit, "hlm_bayes_fit")); type <- match.arg(type)
  if (!is.null(fit$hmlm)) type <- "marginal"   # HMLM fits: each person (or level-3 unit), random effects integrated out
  LL <- .bayes_loglik(fit, type)
  lppd <- apply(LL, 2, .lse) - log(nrow(LL)); pw <- apply(LL, 2, stats::var); e <- lppd - pw; n <- length(e)
  structure(list(type = type, elpd_waic = sum(e), p_waic = sum(pw), waic = -2 * sum(e), se_elpd = sqrt(n * stats::var(e)),
                 pointwise = e, n = n, draws = nrow(LL)), class = "hlm_ic")
}

# generalized Pareto fit by the method of Zhang & Stephens (2009), with the
# regularization of k described in Vehtari, Simpson, Gelman, Yao & Gabry (2024,
# JMLR 25(72), Appendix G); tail size min(0.2 S, 3 sqrt(S)) as in that paper
.gpdfit <- function(x) {
  x <- sort(x); N <- length(x); prior <- 3; M <- 30 + floor(sqrt(N)); jj <- seq_len(M)
  xstar <- x[floor(N / 4 + 0.5)]
  theta <- 1 / x[N] + (1 - sqrt(M / (jj - 0.5))) / prior / xstar
  lx <- vapply(theta, function(t) { a <- -t; k <- mean(log1p(a * x)); log(a / k) - k - 1 }, 1)
  lt <- N * lx; w <- exp(lt - .lse(lt)); th <- sum(theta * w)
  k <- mean(log1p(-th * x)); sigma <- -k / th
  k <- (k * N + 0.5 * 10) / (N + 10)
  list(k = k, sigma = sigma)
}

.psis <- function(lw) {
  S <- length(lw); lw <- lw - max(lw); M <- ceiling(min(0.2 * S, 3 * sqrt(S)))
  o <- order(lw); tail <- o[(S - M + 1):S]; cut <- lw[o[S - M]]
  x <- exp(lw[tail]) - exp(cut); k <- Inf
  if (M >= 5 && all(is.finite(x)) && stats::var(x) > 0) {
    f <- .gpdfit(x); k <- f$k
    if (is.finite(k)) {
      pq <- (seq_len(M) - 0.5) / M
      qv <- if (abs(k) < 1e-10) -f$sigma * log1p(-pq) else f$sigma * expm1(-k * log1p(-pq)) / k
      lw[tail] <- log(qv + exp(cut))
    }
  }
  lw[lw > 0] <- 0
  list(lw = lw, k = k)
}

#' Leave-one-out cross-validation by Pareto-smoothed importance sampling
#'
#' PSIS-LOO (Vehtari, Gelman & Gabry, 2017) from the kept draws: the expected log
#' predictive density for each case (or each level-2 unit) left out, without
#' refitting. Pareto k values above min(1 - 1/log10(S), 0.7), with S the number of
#' draws (0.7 once S > 2000), flag cases whose estimate is unreliable (Vehtari,
#' Simpson, Gelman, Yao & Gabry, 2024).
#' @inheritParams waic
#' @return a list with elpd_loo, p_loo, looic and their SEs, the pointwise values
#'   and the Pareto k diagnostics.
#' @export
psis_loo <- function(fit, type = c("conditional", "marginal")) {
  stopifnot(inherits(fit, "hlm_bayes_fit")); type <- match.arg(type)
  if (!is.null(fit$hmlm)) type <- "marginal"   # HMLM fits: each person (or level-3 unit), random effects integrated out
  LL <- .bayes_loglik(fit, type); S <- nrow(LL)
  r <- lapply(seq_len(ncol(LL)), function(i) { ps <- .psis(-LL[, i]); c(.lse(ps$lw + LL[, i]) - .lse(ps$lw), ps$k) })
  r <- do.call(rbind, r); e <- r[, 1]; k <- r[, 2]; n <- length(e)
  lppd <- sum(apply(LL, 2, .lse) - log(S))
  structure(list(type = type, elpd_loo = sum(e), p_loo = lppd - sum(e), looic = -2 * sum(e), se_elpd = sqrt(n * stats::var(e)),
                 pointwise = e, pareto_k = k, k_threshold = min(1 - 1 / log10(S), 0.7), n = n, draws = S), class = "hlm_ic")
}

#' @export
print.hlm_ic <- function(x, ...) {
  what <- if (!is.null(x$elpd_waic)) "WAIC" else "PSIS-LOO"
  cat(sprintf("%s (%s, %d %s, %d draws)\n", what, x$type, x$n, if (x$type == "marginal") "highest-level units" else "cases", x$draws))
  if (what == "WAIC") cat(sprintf("  elpd_waic %12.2f  (SE %.2f)\n  p_waic    %12.2f\n  waic      %12.2f\n", x$elpd_waic, x$se_elpd, x$p_waic, x$waic))
  else {
    cat(sprintf("  elpd_loo  %12.2f  (SE %.2f)\n  p_loo     %12.2f\n  looic     %12.2f\n", x$elpd_loo, x$se_elpd, x$p_loo, x$looic))
    kk <- x$pareto_k; kt <- if (is.null(x$k_threshold)) 0.7 else x$k_threshold
    cat(sprintf("  Pareto k: %d at or below %.2f (reliable), %d above it\n", sum(kk <= kt), kt, sum(kk > kt)))
  }
  invisible(x)
}

#' Compare Bayesian fits by expected predictive accuracy
#'
#' @param ... two or more results of [waic()] or [psis_loo()] (same type, same data),
#'   named or not.
#' @return a data frame: elpd of each model and its difference from the best, with
#'   the standard error of the difference (from the pointwise values).
#' @export
compare_bayes <- function(...) {
  ics <- list(...); nm <- names(ics); if (is.null(nm) || any(nm == "")) nm <- paste0("model", seq_along(ics))
  el <- vapply(ics, function(z) if (!is.null(z$elpd_waic)) z$elpd_waic else z$elpd_loo, 1)
  best <- which.max(el); pb <- ics[[best]]$pointwise
  out <- data.frame(model = nm, elpd = el, elpd_diff = el - el[best],
                    se_diff = vapply(ics, function(z) { if (length(z$pointwise) != length(pb)) return(NA_real_); dd <- z$pointwise - pb; sqrt(length(dd) * stats::var(dd)) }, 1),
                    row.names = NULL)
  out[order(-out$elpd), ]
}

#' Posterior summaries of each unit's random effects
#'
#' The Bayesian counterpart of HLM's residual files: for each level-2 (or level-3)
#' unit, the posterior mean, standard deviation and 95\% interval of each random
#' effect, from the kept draws (they reflect the uncertainty in all the
#' parameters, not only in the unit's own effects).
#' @param object a fit from [bayesian()].
#' @param level 2 or 3; for HCM3 fits "row", "col" or "clus", for HLMHCM fits "level2", "row" or "col".
#' @param ... unused.
#' @export
residuals.hlm_bayes_fit <- function(object, level = 2, ...) {
  if (!is.null(object$missing)) stop("residuals() isn't available for fits with the missing data drawn in the sampler, as yet")
  if (!is.null(object$xc)) return(.bayes_xc_resid(object, level))
  d <- object$design; b <- object$build; q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
  U <- do.call(rbind, object$u_draws); if (is.null(U)) stop("no random-effect draws were kept")
  cr <- isTRUE(object$crossed); idn <- if (cr) c("ROWID", "COLID") else c("L2ID", "L3ID")
  if (level == 2) { q <- q2; n <- d$J; off <- 0; lab <- colnames(d$Z2) }
  else { q <- q3; n <- d$K; off <- q2 * d$J; lab <- colnames(d$Z3) }
  if (q) { ids <- data.frame(.bayes_unit_ids(object, level)); names(ids) <- idn[level - 1] }
  if (!q) stop("no random effects at level ", level)
  for (a in seq_len(q)) {
    M <- U[, off + (a - 1) * n + seq_len(n), drop = FALSE]; nm <- toupper(gsub("[^A-Za-z0-9]", "", lab[a]))
    wt <- b$weights; if (!is.null(wt)) M <- sweep(M, 2, sqrt(if (level == 2) wt$w2 else wt$w3), "/")   # sampled on the weighted scale, sqrt(w) u
    ids[[paste0("EB", nm)]] <- colMeans(M); ids[[paste0("SD", nm)]] <- apply(M, 2, stats::sd)
    ids[[paste0("LO", nm)]] <- apply(M, 2, stats::quantile, 0.025); ids[[paste0("HI", nm)]] <- apply(M, 2, stats::quantile, 0.975)
  }
  ids
}

#' Draws from the posterior predictive distribution
#'
#' @param fit a fit from [bayesian()].
#' @param ndraws number of replicated data sets (at most the number of kept
#'   random-effect draws).
#' @param type "conditional" (new level-1 outcomes for the same units, given their
#'   random effects) or "new_units" (random effects drawn afresh from tau, as for
#'   new units of the same kind).
#' @return a matrix, one replicated outcome vector per row.
#' @export
posterior_predict <- function(fit, ndraws = 200, type = c("conditional", "new_units")) {
  type <- match.arg(type); if (!is.null(fit$hmlm)) stop("posterior_predict() isn't implemented for Bayesian HMLM fits, as yet")
  if (!is.null(fit$missing)) stop("posterior_predict() isn't available for fits with the missing data drawn in the sampler, as yet")
  pp <- .bayes_pairs(fit); S <- nrow(pp$par); sel <- unique(round(seq(1, S, length.out = min(S, ndraws))))
  pp <- list(par = pp$par[sel, , drop = FALSE], u = pp$u[sel, , drop = FALSE]); d <- fit$design
  if (type == "new_units") {
    if (!is.null(fit$xc)) stop("posterior_predict(type = \"new_units\") isn't implemented for HCM3 and HLMHCM fits, as yet")
    q2 <- ncol(d$Z2); q3 <- ncol(d$Z3)
    for (s in seq_along(sel)) {
      drawU <- function(prefix, q, n) { cols <- grep(prefix, colnames(pp$par), fixed = TRUE); Tm <- matrix(0, q, q); Tm[lower.tri(Tm, TRUE)] <- pp$par[s, cols]
        Tm[upper.tri(Tm)] <- t(Tm)[upper.tri(Tm)]; R <- chol(Tm + diag(1e-12, q)); U <- matrix(stats::rnorm(n * q), n) %*% R
        if (!is.null(fit$lambda)) { nu <- fit$settings$t_df; U <- U / sqrt(stats::rgamma(n, nu / 2, nu / 2)) }   # t random effects
        as.vector(U) }
      pf <- .tau_prefix(fit); pp$u[s, ] <- c(if (q2) drawU(pf[1], q2, d$J), if (q3) drawU(pf[2], q3, d$K))
    }
  }
  E <- .bayes_eta(fit, pp); n <- ncol(E)
  if (!is.null(fit$build$weights)) {   # the weighted model was sampled on the transformed scale (rows x sqrt(w1))
    s1 <- sqrt(fit$build$weights$w1)
    return(sweep(E + matrix(stats::rnorm(length(E)), nrow(E)) * sqrt(pp$par[, "sigma2"]), 2, s1, "/"))
  }
  switch(fit$family,
    normal = E + matrix(stats::rnorm(length(E)), nrow(E)) * sqrt(pp$par[, "sigma2"]),
    bernoulli = matrix(stats::rbinom(length(E), 1, stats::plogis(E)), nrow(E)),
    binomial = matrix(stats::rbinom(length(E), rep(fit$trials, each = nrow(E)), stats::plogis(E)), nrow(E)),
    poisson = matrix(stats::rpois(length(E), exp(E)), nrow(E)))
}

#' Posterior predictive checks
#'
#' Compares statistics of the observed outcome with their distribution over data
#' sets replicated from the posterior ([posterior_predict()]). A posterior
#' predictive p-value near 0 or 1 points to an aspect of the data the model
#' doesn't reproduce.
#' @param fit a fit from [bayesian()].
#' @param stats a named list of functions f(y, unit) returning one number; by
#'   default the mean, the SD, the SD of the level-2 units' means, the range of
#'   the units' means, and (for 0/1 outcomes) the proportion of units with all
#'   outcomes equal.
#' @param ndraws number of replicated data sets.
#' @param type passed to [posterior_predict()].
#' @param plot draw a histogram of each replicated statistic with the observed value.
#' @export
posterior_check <- function(fit, stats = NULL, ndraws = 200, type = c("conditional", "new_units"), plot = FALSE) {
  type <- match.arg(type); d <- fit$design; y <- d$y; g <- d$g2
  if (!is.null(fit$build$weights)) y <- y / sqrt(fit$build$weights$w1)   # the data's own scale (the fit's design is weighted)
  if (is.null(stats)) {
    stats <- list(mean = function(y, g) mean(y), sd = function(y, g) stats::sd(y),
                  sd_unit_means = function(y, g) stats::sd(tapply(y, g, mean)),
                  range_unit_means = function(y, g) diff(range(tapply(y, g, mean))))
    if (all(y %in% c(0, 1))) stats$prop_units_constant <- function(y, g) mean(tapply(y, g, function(z) length(unique(z)) == 1))
  }
  Yr <- posterior_predict(fit, ndraws, type)
  res <- lapply(names(stats), function(nm) { f <- stats[[nm]]; obs <- f(y, g); rep <- apply(Yr, 1, f, g = g)
    list(stat = nm, observed = obs, replicated = rep, ppp = mean(rep >= obs)) })
  tab <- data.frame(statistic = names(stats), observed = vapply(res, `[[`, 1, "observed"),
                    rep_mean = vapply(res, function(r) mean(r$replicated), 1),
                    rep_lower = vapply(res, function(r) stats::quantile(r$replicated, 0.025), 1),
                    rep_upper = vapply(res, function(r) stats::quantile(r$replicated, 0.975), 1),
                    ppp = vapply(res, `[[`, 1, "ppp"), row.names = NULL)
  if (plot) {
    op <- graphics::par(mfrow = c(1, length(res))); on.exit(graphics::par(op))
    for (r in res) { graphics::hist(r$replicated, main = r$stat, xlab = sprintf("ppp = %.2f", r$ppp), col = "grey85", border = "white",
                                     xlim = range(c(r$replicated, r$observed))); graphics::abline(v = r$observed, lwd = 2) }
  }
  structure(list(table = tab, details = res, type = type, ndraws = nrow(Yr)), class = "hlm_ppcheck")
}

#' @export
print.hlm_ppcheck <- function(x, ...) {
  cat(sprintf("Posterior predictive check (%s replication, %d data sets)\n\n", x$type, x$ndraws))
  t <- x$table; for (k in 2:6) t[[k]] <- signif(t[[k]], 4); print(t, row.names = FALSE)
  cat("\nppp = proportion of replicated statistics at or above the observed one.\n")
  invisible(x)
}

#' Trace and density plots of a Bayesian fit
#' @param x a fit from [bayesian()].
#' @param type "trace" or "density".
#' @param pars parameter names (default: all fixed effects and variance components).
#' @param ... passed to plot().
#' @export
plot.hlm_bayes_fit <- function(x, type = c("trace", "density"), pars = NULL, ...) {
  type <- match.arg(type); nm <- colnames(x$draws[[1]]); if (is.null(pars)) pars <- nm
  pars <- intersect(pars, nm); k <- length(pars); nc <- min(3, k)
  op <- graphics::par(mfrow = c(ceiling(k / nc), nc), mar = c(3, 3, 2, 1)); on.exit(graphics::par(op))
  cols <- grDevices::hcl.colors(length(x$draws), "Dark 3")
  for (p in pars) {
    if (type == "trace") {
      r <- range(vapply(x$draws, function(z) range(z[, p]), c(0, 0)))
      graphics::plot(NA, xlim = c(1, nrow(x$draws[[1]])), ylim = r, main = p, xlab = "", ylab = "", ...)
      for (ch in seq_along(x$draws)) graphics::lines(x$draws[[ch]][, p], col = cols[ch])
    } else {
      v <- unlist(lapply(x$draws, function(z) z[, p])); dd <- stats::density(v)
      graphics::plot(dd, main = p, xlab = "", ylab = "", ...); graphics::abline(v = mean(v), lty = 2)
    }
  }
  invisible(x)
}

#' Prior-sensitivity report for a Bayesian fit
#'
#' Refits the model under each of several priors and shows, parameter by parameter,
#' how the posterior means and 95% intervals change, next to the ML (or REML or
#' PQL) estimates. With few level-2 (or level-3) units the variance components
#' can depend noticeably on the prior, and this report shows by how much.
#' @param spec a model specification (as for [bayesian()]).
#' @param priors NULL (the built-in set: the default prior; flat priors on the
#'   variances, as in Seltzer (1993), when each level has one random effect; the
#'   inverse-Wishart prior scaled by the ML estimates; and the Huang-Wand prior) or a
#'   named list of [bayes_priors()] results.
#' @param ... passed to [bayesian()] (chains, iter, warmup, seed, engine, ...).
#' @return an object of class "hlm_prior_sensitivity": `table` (one row per
#'   parameter and prior: mean, SD, interval, R-hat, ESS), `shift` (for each
#'   parameter, the largest difference between the priors' posterior means divided
#'   by the default prior's posterior SD), the ML estimates and the fits.
#' @export
prior_sensitivity <- function(spec, priors = NULL, ...) {
  if (is.null(priors)) {
    d <- .bayes_design(spec); one <- ncol(d$Z2) <= 1 && ncol(d$Z3) <= 1
    priors <- if (one) list(default = bayes_priors(), uniform_variance = bayes_priors(sigma = "uniform_var", tau = "uniform_var"),
                            inverse_wishart = bayes_priors(tau = "invwishart"), huang_wand = bayes_priors(tau = "huangwand"))
              else list(`huang_wand (default)` = bayes_priors(), inverse_wishart = bayes_priors(tau = "invwishart"))
  }
  if (is.null(names(priors)) || any(names(priors) == "")) stop("priors must be a named list of bayes_priors() results")
  fits <- lapply(priors, function(pr) run_model(bayesian(spec, priors = pr, ...)))
  tab <- do.call(rbind, lapply(names(fits), function(nm) { s <- fits[[nm]]$summary
    data.frame(parameter = s$parameter, prior = nm, mean = s$mean, sd = s$sd, lower = s$lower, upper = s$upper, rhat = s$rhat, ess = s$ess) }))
  tab$parameter <- factor(tab$parameter, levels = unique(fits[[1]]$summary$parameter))
  tab <- tab[order(tab$parameter), ]; rownames(tab) <- NULL
  ml <- tryCatch(suppressWarnings(if (inherits(spec, "hlm_spec_crossed")) run_crossed(spec, "ML") else run_model(spec)), error = function(e) NULL)
  mle <- if (is.null(ml)) NULL else {
    v <- c(ml$gamma, if (fits[[1]]$family == "normal") c(sigma2 = ml$sigma2))
    lt <- function(Tm) if (is.null(Tm) || !length(Tm)) numeric(0) else as.matrix(Tm)[lower.tri(as.matrix(Tm), diag = TRUE)]
    if (!is.null(ml$tau_row)) { ml$tau2 <- ml$tau_row; ml$tau3 <- ml$tau_col }
    v <- c(v, lt(ml$tau2), lt(ml$tau3)); if (length(v) == nlevels(tab$parameter)) stats::setNames(v, levels(tab$parameter)) else NULL
  }
  ref <- fits[[1]]$summary
  shift <- vapply(levels(tab$parameter), function(p) { m <- tab$mean[tab$parameter == p]; (max(m) - min(m)) / ref$sd[ref$parameter == p] }, 1)
  structure(list(table = tab, shift = shift, ml = mle, ml_method = if (!is.null(ml)) .method_label(ml$spec$settings) else NULL, fits = fits),
            class = "hlm_prior_sensitivity")
}

#' @export
print.hlm_prior_sensitivity <- function(x, digits = 4, ...) {
  cat("Prior sensitivity: posterior mean (95% credible interval) under each prior\n")
  if (!is.null(x$ml)) cat("ML column:", x$ml_method, "estimates\n")
  cat("Shift: largest difference between the priors' posterior means, in posterior SDs (first prior)\n\n")
  pr <- unique(x$table$prior); w <- max(nchar(pr), 8)
  for (p in levels(x$table$parameter)) {
    t <- x$table[x$table$parameter == p, ]
    cat(sprintf("%s%s   shift %.2f%s\n", p, if (!is.null(x$ml)) sprintf("   ML %s", formatC(x$ml[[p]], digits = digits, format = "fg")) else "",
                x$shift[[p]], if (x$shift[[p]] > 0.5) "  <-- depends on the prior" else ""))
    f <- function(v) formatC(v, digits = digits, format = "fg", width = 10)
    for (i in seq_len(nrow(t))) cat(sprintf("  %-*s %s  (%s, %s)\n", w, t$prior[i], f(t$mean[i]), f(t$lower[i]), f(t$upper[i])))
  }
  if (any(x$table$rhat > 1.01, na.rm = TRUE)) cat("\nSome R-hat values exceed 1.01: run longer chains before reading small shifts.\n")
  invisible(x)
}
